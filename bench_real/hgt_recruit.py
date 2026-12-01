#!/usr/bin/env python3
"""C7: what binning throws away. Reference recruitment of short metagenomic contigs against all of GTDB.

Binners refuse short contigs by construction. Across the 133 SPIRE assemblies the 1-2 kb band holds 8.12 Gbp -
29% of all assembled bases - and not one of those contigs is binned; contigs of 0.5-1 kb carry another ~20%
of assembled bases that the atlas's own contig table excludes. This asks how much of that discarded mass has a
close relative in GTDB that a search index can find, and confirms the answer by alignment.

A contig window is RECRUITED when some GTDB representative matches it at >= ANI_SP with AF >= AF_MIN. A contig
is MULTI-GENUS when its recruited windows match representatives of two or more GTDB genera: shared or mobile
DNA, which can be assigned to a species only with that qualifier. Recruitment is counted in BASES (window
lengths), not contigs, so long contigs cannot inflate the mass.

Stages (data in data/hgt/spire/recruit/, results in results_hgt/recruit/):
  run       per sample: contigs >= MINLEN cut into W-byte windows -> aif db search -> reduce -> rec/<sample>.tsv.gz
  score     per-assembly accounting by habitat and length -> results_hgt/recruit/summary.json
  confirm   stratified sample of recruitments aligned to their claimed representative with minimap2
  cscore    confirmation rates per cell -> results_hgt/recruit/confirm.json

Usage: /usr/bin/python3 -I bench_real/hgt_recruit.py <stage>
"""
import collections
import csv
import gzip
import json
import os
import random
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GD = os.path.join(ROOT, "data", "gtdb")
SD = os.path.join(ROOT, "data", "hgt", "spire")
RAW = os.path.join(SD, "raw")
RD = os.path.join(SD, "recruit")
REC = os.path.join(RD, "rec")
RES = os.path.join(ROOT, "results_hgt", "recruit")
AIF = os.path.join(ROOT, "bin", "aif")
DB = os.path.join(GD, "aif", "gtdb_0.88.aifd")
REPS = os.path.join(GD, "reps", "gtdb_genomes_reps_r232", "database")
MM2 = os.path.join(ROOT, "data", "envs", "compare", "bin", "minimap2")
THREADS = 48

W = 5000                  # window length, as the atlas
MINLEN = 500              # shortest contig kept
CHUNK = 250e6             # bases per aif invocation
ANI_SP = 0.95             # species-level recruitment
ANI_GN = 0.90             # "some relative exists"
AF_MIN = 0.50             # at least half the window aligned
NHIT = 16                 # hits kept per window

ID_OK, COV_OK = 0.95, 0.50          # alignment confirmation thresholds
NCONF = 600                         # contigs sampled per (length band, habitat) cell
SEED = 20261201
CIG = re.compile(r"(\d+)([=XIDMSH])")
LB = [(500, 1000), (1000, 2000), (2000, 5000), (5000, 10000), (10000, 10 ** 12)]
HABS = ["gut", "engineered", "host_other", "freshwater", "marine", "plant", "sediment", "soil"]


def lbin(n):
    for a, b in LB:
        if a <= n < b:
            return f"{a}-{b}" if b < 10 ** 12 else f">={a}"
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


def samples():
    return list(csv.DictReader(open(os.path.join(SD, "samples.tsv")), delimiter="\t"))


def genus_map():
    """GTDB accession -> genus"""
    g = {}
    for f in ("bac120_taxonomy.tsv.gz", "ar53_taxonomy.tsv.gz"):
        p = os.path.join(GD, f)
        if not os.path.exists(p):
            continue
        with gzip.open(p, "rt") as fh:
            for line in fh:
                acc, tax = line.rstrip("\n").split("\t")
                if acc[2] == "_":
                    acc = acc[3:]
                for t in tax.split(";"):
                    if t.startswith("g__"):
                        g[acc] = t
                        break
    return g


def ref_path(acc):
    p, rest = acc.split("_", 1)
    d = rest.split(".")[0]
    return os.path.join(REPS, p, d[0:3], d[3:6], d[6:9], f"{acc}_genomic.fna.gz")


# ---------------------------------------------------------------- run

def reduce_stream(fh, GEN, out, meta, keys):
    """aif db search rows for one chunk -> one line per contig of the chunk, hit or not.

    A contig with no hit is still written, with rec_bp = 0: the unrecruited mass is the point of the
    measurement and must stay in the denominator.

    aif runs multi-threaded and does not promise input order, so rows are accumulated for the whole chunk and
    flushed at the end. Chunks break between contigs, so a contig's windows are never split across chunks and
    this is exact.
    """
    acc = collections.defaultdict(dict)       # contig -> {window start: [wl, ani, ref, af, genera, any90]}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 6 or f[0] == "contig":
            continue
        w = f[0].split("|")
        if len(w) != 4:
            continue
        try:
            ani, af = float(f[3]), float(f[4])
        except ValueError:
            continue
        if af < AF_MIN or ani < ANI_GN:
            continue
        k, st, wl = w[0] + "|" + w[1], int(w[2]), int(w[3])
        win = acc[k]
        e = win.get(st)
        if e is None:
            e = win[st] = [wl, 0.0, "", 0.0, set(), False]
        e[5] = True
        if ani >= ANI_SP:
            g = GEN.get(f[1])
            if g:
                e[4].add(g)
        if ani > e[1]:
            e[1], e[2], e[3] = ani, f[1], af
    for k in keys:
        win = acc.get(k, {})
        hab, ln, b = meta[k]
        nwin = rec_bp = gn_bp = 0
        best = (0.0, "", 0.0)
        gens = set()
        for st, (wl, bani, bref, baf, gs, any90) in win.items():
            nwin += 1
            if bani >= ANI_SP:
                rec_bp += wl
                gens |= gs
            if any90:
                gn_bp += wl
            if bani > best[0]:
                best = (bani, bref, baf)
        out.write(f"{k}\t{hab}\t{ln}\t{b}\t{nwin}\t{rec_bp}\t{gn_bp}\t"
                  f"{best[1]}\t{best[0]:.6f}\t{best[2]:.6f}\t{len(gens)}\n")


def run():
    os.makedirs(REC, exist_ok=True)
    os.makedirs(RD, exist_ok=True)
    GEN = genus_map()
    print(f"taxonomy: {len(GEN):,} accessions", flush=True)
    S = samples()
    t00 = time.time()
    for r in S:
        s, hab = r["sample_name"], r["habitat"]
        d = os.path.join(RAW, s)
        if not os.path.exists(os.path.join(d, "fetch.done")):
            continue
        outp = os.path.join(REC, s + ".tsv.gz")
        if os.path.exists(outp):
            continue
        t0 = time.time()
        binned = set()
        bd = os.path.join(d, "bins")
        if os.path.isdir(bd):
            for f in sorted(os.listdir(bd)):
                if f.endswith(".fa.gz"):
                    binned.update(cid for cid, _ in read_fa(os.path.join(bd, f)))
        meta, chunks, cur, nb = {}, [], [], 0
        for cid, seq in read_fa(os.path.join(d, "assembly.fa.gz")):
            if len(seq) < MINLEN:
                continue
            k = s + "|" + cid
            meta[k] = (hab, len(seq), int(cid in binned))
            cur.append((k, seq))
            nb += len(seq)
            if nb > CHUNK:
                chunks.append(cur)
                cur, nb = [], 0
        if cur:
            chunks.append(cur)
        tmp = outp + ".tmp"
        with gzip.open(tmp, "wt", compresslevel=1) as out:
            for ci, ch in enumerate(chunks):
                with tempfile.NamedTemporaryFile("w", suffix=".fa", dir=RD, delete=False) as q:
                    qp = q.name
                    for k, seq in ch:
                        for st in range(0, len(seq), W):
                            t = seq[st:st + W]
                            if len(t) < MINLEN:
                                continue
                            q.write(f">{k}|{st}|{len(t)}\n{t}\n")
                try:
                    p = subprocess.Popen([AIF, "db", "search", DB, qp, "-t", str(THREADS),
                                          "-n", str(NHIT), "--max-cand", "128"],
                                         stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
                    reduce_stream(p.stdout, GEN, out, meta, [k for k, _ in ch])
                    p.wait()
                    if p.returncode != 0:
                        raise RuntimeError(f"aif failed on {s} chunk {ci}")
                finally:
                    os.unlink(qp)
        os.replace(tmp, outp)
        with gzip.open(outp, "rt") as fh:
            nrow = sum(1 for _ in fh)
        print(f"{s:28s} {hab:11s} contigs {len(meta):7,d}  rows {nrow:7,d}  "
              f"{len(chunks)} chunk(s)  {time.time() - t0:5.0f} s", flush=True)
    print(f"run done in {time.time() - t00:.0f} s", flush=True)


# ---------------------------------------------------------------- score

def rows():
    for f in sorted(os.listdir(REC)):
        if not f.endswith(".tsv.gz"):
            continue
        with gzip.open(os.path.join(REC, f), "rt") as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 11:
                    continue
                yield (p[0], p[1], int(p[2]), int(p[3]), int(p[4]), int(p[5]),
                       int(p[6]), p[7], float(p[8]), float(p[9]), int(p[10]))


def score():
    os.makedirs(RES, exist_ok=True)
    seen = set()
    for f in sorted(os.listdir(REC)):
        seen.add(f[:-7])
    tot = collections.defaultdict(collections.Counter)
    for k, hab, ln, b, nwin, rec_bp, gn_bp, bref, bani, baf, ngen in rows():
        lb = lbin(ln)
        multi = ngen >= 2
        for cell in ((lb, b), ("ALL", b), (hab, b), (hab + "|" + lb, b)):
            c = tot[cell]
            c["n"] += 1
            c["bp"] += ln
            c["rec_bp"] += rec_bp
            c["gn_bp"] += gn_bp
            if rec_bp:
                c["n_rec"] += 1
                if multi:
                    c["n_multi"] += 1
                    c["multi_bp"] += rec_bp
    def line(name, c):
        if not c or not c["bp"]:
            return
        print(f"{name:>22s} {c['n']:>10,d} {c['bp'] / 1e6:>10.1f} "
              f"{100 * c['rec_bp'] / c['bp']:>9.1f}% {100 * c['gn_bp'] / c['bp']:>9.1f}% "
              f"{100 * c['multi_bp'] / max(c['rec_bp'], 1):>9.1f}%")
    hdr = (f"{'cell':>22s} {'contigs':>10s} {'Mbp':>10s} {'rec >=95%':>10s} "
           f"{'>=90%':>10s} {'multi-genus':>10s}")
    print(f"\n=== recruitment by contig length (binned=1 / unbinned=0) ===")
    print(hdr)
    for a, b_ in LB:
        lb = f"{a}-{b_}" if b_ < 10 ** 12 else f">={a}"
        for b in (0, 1):
            line(f"{lb} b={b}", tot.get((lb, b)))
    print(f"\n=== by habitat ===")
    print(hdr)
    for h in HABS:
        for b in (0, 1):
            line(f"{h} b={b}", tot.get((h, b)))
    print(f"\n=== all ===")
    print(hdr)
    for b in (0, 1):
        line(f"ALL b={b}", tot.get(("ALL", b)))
    a0, a1 = tot.get(("ALL", 0), collections.Counter()), tot.get(("ALL", 1), collections.Counter())
    tbp = a0["bp"] + a1["bp"]
    if tbp:
        print(f"\nassembled bases >= {MINLEN} bp: {tbp / 1e9:.2f} Gbp")
        print(f"  binned                        {100 * a1['bp'] / tbp:5.1f}%")
        print(f"  unbinned, recruited >= 95%    {100 * a0['rec_bp'] / tbp:5.1f}%")
        print(f"  binned + recruited unbinned   {100 * (a1['bp'] + a0['rec_bp']) / tbp:5.1f}%")
    json.dump({f"{k[0]}|{k[1]}": dict(v) for k, v in tot.items()},
              open(os.path.join(RES, "summary.json"), "w"), indent=1)
    print(f"\nwrote {os.path.join(RES, 'summary.json')}")


# ---------------------------------------------------------------- confirm

def align(job):
    ref, items = job
    rp = ref_path(ref)
    if not os.path.exists(rp):
        return []
    with tempfile.TemporaryDirectory() as td:
        q = os.path.join(td, "q.fa")
        with open(q, "w") as fo:
            for k, s in items:
                fo.write(f">{k}\n{s}\n")
        try:
            r = subprocess.run([MM2, "-x", "asm10", "-c", "--eqx", "-t", "1", rp, q],
                               capture_output=True, text=True, timeout=1800)
        except subprocess.TimeoutExpired:
            return []
    best = {}
    for line in r.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 12:
            continue
        qn, ql, qs, qe = f[0], int(f[1]), int(f[2]), int(f[3])
        cg = next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), None)
        if cg is None:
            continue
        m = mm = 0
        for n, op in CIG.findall(cg):
            n = int(n)
            if op == "=":
                m += n
            elif op in "XID":
                mm += n
            elif op == "M":
                m += n
        if m + mm == 0:
            continue
        if qn not in best or m > best[qn][0]:
            best[qn] = (m, m / (m + mm), (qe - qs) / ql)
    return [(k, v[1], v[2]) for k, v in best.items()]


def confirm():
    os.makedirs(RES, exist_ok=True)
    rng = random.Random(SEED)
    cells = collections.defaultdict(list)
    for k, hab, ln, b, nwin, rec_bp, gn_bp, bref, bani, baf, ngen in rows():
        if not rec_bp or ln >= 5000:          # single-window contigs: the discarded mass
            continue
        cells[(lbin(ln), hab, b)].append((k, bref, bani))
    picked = {}
    for cell, v in sorted(cells.items()):
        rng.shuffle(v)
        for k, bref, bani in v[:NCONF]:
            picked[k] = (cell, bref, bani)
    print(f"sampled {len(picked):,} recruitments over {len(cells):,} cells", flush=True)
    need = collections.defaultdict(set)
    for k in picked:
        s, cid = k.split("|", 1)
        need[s].add(cid)
    seqs = {}
    for s in sorted(need):
        cids = need[s]
        for cid, seq in read_fa(os.path.join(RAW, s, "assembly.fa.gz")):
            if cid in cids:
                seqs[s + "|" + cid] = seq
    print(f"read {len(seqs):,} contig sequences", flush=True)
    jobs = collections.defaultdict(list)
    for k, (cell, bref, bani) in picked.items():
        if k in seqs:
            jobs[bref].append((k, seqs[k]))
    print(f"aligning over {len(jobs):,} references", flush=True)
    res, t0, done = {}, time.time(), 0
    with ProcessPoolExecutor(max_workers=16) as ex:
        for out in ex.map(align, list(jobs.items()), chunksize=4):
            done += 1
            for k, ident, cov in out:
                res[k] = (ident, cov)
            if done % 5000 == 0:
                print(f"  {done:,}/{len(jobs):,} refs, {time.time() - t0:.0f} s", flush=True)
    agg = collections.defaultdict(collections.Counter)
    dif = collections.defaultdict(list)
    for k, (cell, bref, bani) in picked.items():
        if k not in seqs:
            continue
        for c in (cell, (cell[0], "ALL", cell[2]), ("ALL", "ALL", cell[2])):
            agg[c]["n"] += 1
            if k in res:
                agg[c]["aligned"] += 1
                if res[k][0] >= ID_OK and res[k][1] >= COV_OK:
                    agg[c]["conf"] += 1
        if k in res:
            dif[cell[0]].append(bani - res[k][0])
    print(f"\n=== confirmation (>= {ID_OK:.0%} identity over >= {COV_OK:.0%} of contig) ===")
    print(f"{'cell':>26s} {'sampled':>9s} {'aligned':>9s} {'confirmed':>10s} {'precision':>10s}")
    for c in sorted(agg, key=lambda x: (x[0], x[1], x[2])):
        v = agg[c]
        if v["n"] < 30:
            continue
        print(f"{c[0] + ' ' + c[1] + ' b=' + str(c[2]):>26s} {v['n']:>9,d} {v['aligned']:>9,d} "
              f"{v['conf']:>10,d} {100 * v['conf'] / v['n']:>9.1f}%")
    print(f"\n{'length':>12s} {'median aif - minimap2 ANI':>28s}")
    for a, b_ in LB:
        lb = f"{a}-{b_}" if b_ < 10 ** 12 else f">={a}"
        d = sorted(dif.get(lb, []))
        if d:
            print(f"{lb:>12s} {100 * d[len(d) // 2]:>25.2f} pp")
    json.dump({f"{c[0]}|{c[1]}|{c[2]}": dict(v) for c, v in agg.items()},
              open(os.path.join(RES, "confirm.json"), "w"), indent=1)
    print(f"\nwrote {os.path.join(RES, 'confirm.json')}")


if __name__ == "__main__":
    {"run": run, "score": score, "confirm": confirm}[sys.argv[1]]()
