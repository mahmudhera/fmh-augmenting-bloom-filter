#!/usr/bin/env python3
"""C7b: recall and a head-to-head baseline for short-contig recruitment, on the same contigs and one truth.

C7 measured how much assembled mass aif recruits and confirmed the calls by alignment, but it measured no
recall: a recruitment rate of 34.6% could mean GTDB covers 34.6% of that mass, or that it covers twice as much
and half was missed. It also quoted skani and Kraken2 numbers from earlier reports, measured on simulated
contigs, which is not a baseline on this data.

Design. Exhaustive megablast against all 199,923 GTDB representatives is not affordable (~745 Gbp), so the
subject side is bounded: a uniform random sample of NREF representatives. A contig is TRUTH-POSITIVE when some
universe genome carries a >= 95% identity segment covering >= COV_MIN of the contig - the same criterion the
callers are scored by, which is the C1 lesson. Recall is then the share of truth-positive contigs a tool
assigns, and because aif may satisfy it with ANY representative (not only a universe member), the top-128
candidate cap cannot manufacture a miss.

The universe is a random sample, so it over-represents well-covered taxa; recall measured here is recall on
contigs whose relatives are the kind GTDB already holds. That bound is stated, not hidden.

Stages (data in data/hgt/spire/bench/, results in results_hgt/recruit/):
  universe  sample NREF reps -> universe.fa -> makeblastdb
  queries   stratified contigs < 5 kb (habitat x length band) -> q.fa, qmeta.tsv
  blast     megablast q.fa vs universe, btop -> blast.tsv.gz
  truth     longest >= 95% segment covering >= COV_MIN of the contig -> truth.tsv.gz
  kraken    kraken2 with the GTDB database -> kraken.tsv.gz
  skani     skani search against the prebuilt GTDB skani database -> skani.tsv.gz
  score     recall and precision for aif / Kraken2 / skani on one truth

Usage: /usr/bin/python3 -I bench_real/hgt_recruit_bench.py <stage>
"""
import collections
import csv
import gzip
import json
import os
import random
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "bench_real"))
import hgt_truth_segments as TS  # noqa: E402

GD = os.path.join(ROOT, "data", "gtdb")
SD = os.path.join(ROOT, "data", "hgt", "spire")
RAW = os.path.join(SD, "raw")
REC = os.path.join(SD, "recruit", "rec")
BD = os.path.join(SD, "bench")
RES = os.path.join(ROOT, "results_hgt", "recruit")
CMP = os.path.join(ROOT, "data", "envs", "compare", "bin")
K2DB = os.path.join(GD, "kraken2_db")
SKDB = os.path.join(GD, "skani_db")
THREADS = 48

NREF = 15000             # universe size (of 199,923)
NQ = 10000               # contigs per (habitat x length band) cell
MAXLEN = 5000            # single-window contigs: the band the claim is about
ID_PCT = 95.0            # recruitment identity
COV_MIN = 0.50           # of the contig
PERC_FLOOR = 80          # megablast floor; 95 loses embedded cores (C1)
SEED = 20261201
LB = [(500, 1000), (1000, 2000), (2000, 5000)]
HABS = ["gut", "engineered", "host_other", "freshwater", "marine", "plant", "sediment", "soil"]


def lbin(n):
    for a, b in LB:
        if a <= n < b:
            return f"{a}-{b}"
    return "?"


def read_fa(p):
    op = gzip.open if p.endswith(".gz") else open
    cid, buf = None, []
    with op(p, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cid:
                    yield cid, "".join(buf)
                cid, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if cid:
        yield cid, "".join(buf)


def taxmap():
    """accession -> (genus, species)"""
    t = {}
    for f in ("bac120_taxonomy.tsv.gz", "ar53_taxonomy.tsv.gz"):
        p = os.path.join(GD, f)
        if not os.path.exists(p):
            continue
        with gzip.open(p, "rt") as fh:
            for line in fh:
                acc, tax = line.rstrip("\n").split("\t")
                if acc[2] == "_":
                    acc = acc[3:]
                g = s = ""
                for x in tax.split(";"):
                    if x.startswith("g__"):
                        g = x
                    elif x.startswith("s__"):
                        s = x
                t[acc] = (g, s)
    return t


# ---------------------------------------------------------------- universe

def universe():
    os.makedirs(BD, exist_ok=True)
    refs = [l.rstrip("\n").split("\t") for l in open(os.path.join(GD, "meta", "reps.list"))]
    rng = random.Random(SEED)
    rng.shuffle(refs)
    pick = refs[:NREF]
    with open(os.path.join(BD, "universe.list"), "w") as fo:
        for p, a in pick:
            fo.write(f"{a}\t{p}\n")
    fa = os.path.join(BD, "universe.fa")
    t0, nb = time.time(), 0
    with open(fa, "w") as fo:
        for i, (p, a) in enumerate(pick):
            if not os.path.exists(p):
                continue
            for cid, seq in read_fa(p):
                fo.write(f">{a}|{cid}\n{seq}\n")
                nb += len(seq)
            if (i + 1) % 2000 == 0:
                print(f"  {i + 1:,}/{len(pick):,} refs, {nb / 1e9:.1f} Gbp, {time.time() - t0:.0f} s",
                      flush=True)
    print(f"universe: {nb / 1e9:.2f} Gbp in {time.time() - t0:.0f} s", flush=True)
    subprocess.run([os.path.join(CMP, "makeblastdb"), "-in", fa, "-dbtype", "nucl",
                    "-out", os.path.join(BD, "universe"), "-title", "universe"], check=True)
    os.unlink(fa)
    print("makeblastdb done", flush=True)


# ---------------------------------------------------------------- queries

def queries():
    os.makedirs(BD, exist_ok=True)
    cells = collections.defaultdict(list)
    for f in sorted(os.listdir(REC)):
        if not f.endswith(".tsv.gz"):
            continue
        with gzip.open(os.path.join(REC, f), "rt") as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 11:
                    continue
                ln = int(p[2])
                if ln >= MAXLEN or ln < LB[0][0]:
                    continue
                cells[(p[1], lbin(ln))].append((p[0], ln, int(p[3]), int(p[5]), p[7], float(p[8])))
    rng = random.Random(SEED)
    picked = {}
    for c in sorted(cells):
        v = cells[c]
        rng.shuffle(v)
        for k, ln, b, rec_bp, bref, bani in v[:NQ]:
            picked[k] = (c[0], c[1], ln, b, rec_bp, bref, bani)
        print(f"  {c[0]:11s} {c[1]:10s} pool {len(v):9,d} -> {min(NQ, len(v)):,}", flush=True)
    need = collections.defaultdict(set)
    for k in picked:
        s, cid = k.split("|", 1)
        need[s].add(cid)
    with open(os.path.join(BD, "qmeta.tsv"), "w") as mo, open(os.path.join(BD, "q.fa"), "w") as fo:
        mo.write("contig\thabitat\tlbin\tlength\tbinned\trec_bp\tbest_ref\tbest_ani\n")
        n = 0
        for s in sorted(need):
            cids = need[s]
            for cid, seq in read_fa(os.path.join(RAW, s, "assembly.fa.gz")):
                if cid not in cids:
                    continue
                k = s + "|" + cid
                hab, lb, ln, b, rec_bp, bref, bani = picked[k]
                mo.write(f"{k}\t{hab}\t{lb}\t{ln}\t{b}\t{rec_bp}\t{bref}\t{bani:.6f}\n")
                fo.write(f">{k}\n{seq}\n")
                n += 1
    print(f"wrote {n:,} query contigs", flush=True)


# ---------------------------------------------------------------- blast

def blast():
    out = os.path.join(BD, "blast.tsv.gz")
    t0 = time.time()
    cmd = (f"{os.path.join(CMP, 'blastn')} -task megablast -query {os.path.join(BD, 'q.fa')} "
           f"-db {os.path.join(BD, 'universe')} -outfmt '6 qseqid sseqid pident length qlen btop' "
           f"-perc_identity {PERC_FLOOR} -max_target_seqs 5000 -num_threads {THREADS} "
           f"| gzip -1 > {out}.tmp")
    subprocess.run(cmd, shell=True, check=True)
    os.replace(out + ".tmp", out)
    print(f"blast done in {time.time() - t0:.0f} s", flush=True)


def truth():
    """longest >= ID_PCT segment per (contig, subject); contig is truth-positive when it covers >= COV_MIN"""
    t0 = time.time()
    best = {}
    n = 0
    with gzip.open(os.path.join(BD, "blast.tsv.gz"), "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            q, s, qlen, btop = f[0], f[1], int(f[4]), f[5]
            acc = s.split("|")[0]
            st, qb = TS.btop_columns(btop)
            L, bi, bj = TS.longest_segment(st, ID_PCT)
            if L <= 0:
                continue
            cov = sum(qb[bi:bj]) / qlen
            k = (q, acc)
            if k not in best or cov > best[k]:
                best[k] = cov
            n += 1
            if n % 2000000 == 0:
                print(f"  {n:,} hsps, {time.time() - t0:.0f} s", flush=True)
    pos = collections.defaultdict(set)
    for (q, acc), cov in best.items():
        if cov >= COV_MIN:
            pos[q].add(acc)
    out = os.path.join(BD, "truth.tsv.gz")
    with gzip.open(out, "wt", compresslevel=1) as fo:
        for q, accs in pos.items():
            fo.write(f"{q}\t{','.join(sorted(accs))}\n")
    print(f"truth: {len(pos):,} truth-positive contigs from {n:,} hsps in {time.time() - t0:.0f} s",
          flush=True)


# ---------------------------------------------------------------- baselines

def kraken():
    out = os.path.join(BD, "kraken.tsv")
    t0 = time.time()
    subprocess.run([os.path.join("/usr/bin", "kraken2"), "--db", K2DB, "--threads", str(THREADS),
                    "--use-names", "--output", out, "--report", os.path.join(BD, "kraken.report"),
                    os.path.join(BD, "q.fa")], check=True)
    subprocess.run(f"gzip -1 -f {out}", shell=True, check=True)
    print(f"kraken2 done in {time.time() - t0:.0f} s", flush=True)


def skani():
    sk = os.path.join(CMP, "skani")
    out = os.path.join(BD, "skani.tsv")
    t0 = time.time()
    subprocess.run([sk, "search", "-d", SKDB, "-q", os.path.join(BD, "q.fa"), "--qi",
                    "-t", str(THREADS), "-o", out, "--min-af", "15", "--short-header"], check=True)
    subprocess.run(f"gzip -1 -f {out}", shell=True, check=True)
    print(f"skani done in {time.time() - t0:.0f} s", flush=True)


# ---------------------------------------------------------------- score

def score():
    TX = taxmap()
    meta = {}
    for r in csv.DictReader(open(os.path.join(BD, "qmeta.tsv")), delimiter="\t"):
        meta[r["contig"]] = r
    pos = {}
    with gzip.open(os.path.join(BD, "truth.tsv.gz"), "rt") as fh:
        for line in fh:
            q, accs = line.rstrip("\n").split("\t")
            pos[q] = set(accs.split(","))
    print(f"queries {len(meta):,}   truth-positive {len(pos):,}", flush=True)

    def taxset(accs, i):
        return {TX.get(a, ("", ""))[i] for a in accs} - {""}

    calls = {"aif": {}, "kraken2": {}, "skani": {}}
    for k, r in meta.items():
        if int(r["rec_bp"]) > 0 and r["best_ref"]:
            calls["aif"][k] = r["best_ref"]
    kp = os.path.join(BD, "kraken.tsv.gz")
    if os.path.exists(kp):
        with gzip.open(kp, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 3 or f[0] != "C":
                    continue
                calls["kraken2"][f[1]] = f[2]
    sp = os.path.join(BD, "skani.tsv.gz")
    if os.path.exists(sp):
        bb = {}
        with gzip.open(sp, "rt") as fh:
            # columns: Ref_file Query_file ANI Align_fraction_ref Align_fraction_query Ref_name Query_name
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 7 or f[0].startswith("Ref"):
                    continue
                try:
                    ani = float(f[2])
                except ValueError:
                    continue
                q, ref = f[6], os.path.basename(f[0])
                acc = "_".join(ref.split("_")[:2])
                if ani >= ID_PCT and (q not in bb or ani > bb[q][1]):
                    bb[q] = (acc, ani)
        calls["skani"] = {q: v[0] for q, v in bb.items()}

    def called_tax(tool, c):
        """(genus, species) of a tool's call, so every tool is judged at the same rank"""
        if not c:
            return "", ""
        if tool == "kraken2":
            n = c.split(" (taxid")[0].strip()
            if n.startswith("s__"):
                return "g__" + n[3:].split()[0], n
            if n.startswith("g__"):
                return n, ""
            return "", ""           # classified above genus: no genus-level call
        return TX.get(c, ("", ""))

    agg = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    for k, r in meta.items():
        if k not in pos:
            # a contig with no universe match may still match a representative outside the universe,
            # so it is not a negative: it carries no information and is dropped.
            continue
        tg, ts = taxset(pos[k], 0), taxset(pos[k], 1)
        cells = [("ALL", "ALL"), (r["lbin"], "ALL"), ("ALL", r["habitat"])]
        for tool in calls:
            c = calls[tool].get(k)
            g, s = called_tax(tool, c)
            for cell in cells:
                a = agg[tool][cell]
                a["truth"] += 1
                if c:
                    a["tp_called"] += 1
                    if g and g in tg:
                        a["genus_ok"] += 1
                    if s and s in ts:
                        a["species_ok"] += 1
    print(f"\n=== recall on truth-positive contigs (all three tools, one truth, same criterion) ===")
    print("a contig is truth-positive when a universe genome carries a >= 95% segment over >= 50% of it;")
    print("contigs with no universe match are dropped, not counted as negatives.")
    print(f"{'cell':>14s} {'tool':>9s} {'truth':>8s} {'any call':>9s} {'genus ok':>9s} {'species ok':>11s}")
    order = [("ALL", "ALL")] + [(a[0], "ALL") for a in [(f"{x}-{y}",) for x, y in LB]] + \
            [("ALL", h) for h in HABS]
    for cell in order:
        for tool in ("aif", "kraken2", "skani"):
            a = agg[tool].get(cell)
            if not a or not a["truth"]:
                continue
            print(f"{cell[0] + '/' + cell[1]:>14s} {tool:>9s} {a['truth']:>8,d} "
                  f"{100 * a['tp_called'] / a['truth']:>8.1f}% {100 * a['genus_ok'] / a['truth']:>8.1f}% "
                  f"{100 * a['species_ok'] / a['truth']:>10.1f}%")
    json.dump({t: {f"{c[0]}|{c[1]}": dict(v) for c, v in d.items()} for t, d in agg.items()},
              open(os.path.join(RES, "bench.json"), "w"), indent=1)
    print(f"\nwrote {os.path.join(RES, 'bench.json')}")


if __name__ == "__main__":
    {"universe": universe, "queries": queries, "blast": blast, "truth": truth,
     "kraken": kraken, "skani": skani, "score": score}[sys.argv[1]]()
