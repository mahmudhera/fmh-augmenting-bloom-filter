#!/usr/bin/env python3
"""Do unbinned fragments recur across samples, and what are they? A pilot for fragment-guided coassembly.

The census of unbinned contigs (Schmidt et al., Nat Microbiol 2026; 92,187 SPIRE metagenomes) counts hidden
species from 130 marker genes, and Bin Chicken (Aroney et al., Nat Methods 2025) picks samples to coassemble from
shared marker-gene windows. The proposal examined here picks samples from recurring unbinned fragments OUTSIDE the
markers, giving more weight to matches that span most of both fragments. Before any coassembly, this pilot asks of
the 120 SPIRE assemblies already on disk (8 habitats x 15 samples; Phase 25 and C7):
  1. how much unbinned DNA that GTDB does not explain recurs in another sample of the same habitat;
  2. whether recurrence stays within a study or crosses studies;
  3. whether the organism behind a recurring fragment is binned in another sample (recoverable without pooling);
  4. what recurring fragments are - chromosomal DNA of organisms (coassembly targets) or mobile elements - and
     which of the two the proposed weighting (a match spanning most of BOTH fragments) selects;
  5. how often they carry ribosomal-protein genes, the bulk of the markers marker-guided pooling sees.

Classes per contig, from C7's rec/ tables: B binned (in any SPIRE bin); K recruited (>= 50% of its length in windows
with a GTDB representative at >= 95% ANI, AF >= 0.5); R relative (>= 50% at >= 90%); U unexplained (the rest).

Match geometry for a query fragment q against a fragment t of another sample (best block, identity >= ID_SP):
  mutual   the block covers >= COV of q AND >= COV of t   (the proposal's "spans most of both fragments")
  q_in_t   >= COV of q only (q lies inside a longer t)
  t_in_q   >= COV of t only
  overlap  neither (a dovetail at fragment ends, or a shared internal segment such as one gene)

Stages (work in data/hgt/spire/recur/, results in results_hgt/recur/):
  extract   per habitat: targets T.fa = every contig >= MINLEN of its samples; queries Q.fa = unexplained unbinned
            contigs >= MINLEN, plus a 1-in-4 sample of recruited and relative unbinned contigs for comparison
  align     minimap2 -x asm20 -c of Q against T; other-sample blocks >= 300 bp at >= 90% identity kept
  analyze   per-query recurrence, geometry, study structure, binned-elsewhere -> summary.json, queries.tsv.gz
  annotate  prodigal + DIAMOND (KEGG orthologs, as hgt_annotate.py) on fragments sampled per class -> content.json

Usage: /usr/bin/python3 -I bench_real/hgt_recur.py <stage>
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
import zlib
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SD = os.path.join(ROOT, "data", "hgt", "spire")
RAW = os.path.join(SD, "raw")
REC = os.path.join(SD, "recruit", "rec")
WD = os.path.join(SD, "recur")
RES = os.path.join(ROOT, "results_hgt", "recur")
MM2 = os.path.join(ROOT, "data", "envs", "compare", "bin", "minimap2")
THREADS = os.environ.get("THREADS", "16")

MINLEN = 1000             # shortest fragment considered (binners keep >= 1.5-2.5 kb; aligners need ~1 kb)
ID_SP = 0.95              # species-level identity of a block
ID_ST = 0.99              # strain-level identity of a block
COV = 0.80                # "spans most of" a fragment
MINALN = 500              # shortest block counted as a shared segment
KEEP_KR = 4               # 1 in KEEP_KR recruited / relative unbinned contigs kept as comparison queries
NANNOT = 3000             # fragments annotated per class
SEED = 20261207
HABS = ["gut", "host_other", "engineered", "marine", "freshwater", "soil", "sediment", "plant"]
MOBILE = {"transposase", "integrase/recombinase", "conjugation / T4SS", "phage"}


def samples():
    return list(csv.DictReader(open(os.path.join(SD, "samples.tsv")), delimiter="\t"))


def read_fa(path):
    name, buf = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].split(None, 1)[0], []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def classes(s):
    """contig -> class letter (B/K/R/U) from C7's per-sample recruitment table"""
    out = {}
    with gzip.open(os.path.join(REC, s + ".tsv.gz"), "rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            ln, b, rec, gn = int(p[2]), int(p[3]), int(p[5]), int(p[6])
            out[p[0].split("|", 1)[1]] = "B" if b else ("K" if rec >= 0.5 * ln else ("R" if gn >= 0.5 * ln else "U"))
    return out


def depths(s):
    """contig -> mean read depth in its own sample (MetaBAT 2 depth table; SPIRE ships it uncompressed as .gz)"""
    p = os.path.join(RAW, s, "depths.tsv.gz")
    out = {}
    if not os.path.exists(p):
        return out
    with open(p, "rb") as fb:
        gz = fb.read(2) == b"\x1f\x8b"
    with (gzip.open(p, "rt") if gz else open(p)) as fh:
        next(fh, None)
        for line in fh:
            f = line.split("\t", 3)
            if len(f) >= 3:
                out[f[0]] = float(f[2])
    return out


def end_overlap(seq, maxo=300, seed=20):
    """longest exact suffix-prefix overlap in [seed, maxo] bp - a circular contig's signature"""
    if len(seq) < 2 * maxo:
        return 0
    tail, head = seq[-maxo:], seq[:seed]
    best, i = 0, tail.find(head)
    while i >= 0:
        o = maxo - i
        if o > best and tail[i:] == seq[:o]:
            best = o
        i = tail.find(head, i + 1)
    return best


# ---------------------------------------------------------------- extract

def extract_one(job):
    hab, si, s = job
    cls, dep = classes(s), depths(s)
    tp = os.path.join(WD, hab, f"T.{si}.fa")
    qp = os.path.join(WD, hab, f"Q.{si}.fa")
    meta = []
    n = collections.Counter()
    with open(tp + ".tmp", "w") as ft, open(qp + ".tmp", "w") as fq:
        for cid, seq in read_fa(os.path.join(RAW, s, "assembly.fa.gz")):
            if len(seq) < MINLEN:
                continue
            c = cls.get(cid, "U")
            name = f"s{si}|{cid}|{c}"
            ft.write(f">{name}\n{seq}\n")
            n["T" + c] += len(seq)
            keep = c == "U" or (c in "KR" and zlib.crc32(cid.encode()) % KEEP_KR == 0)
            if keep:
                fq.write(f">{name}\n{seq}\n")
                n["Q" + c] += len(seq)
            meta.append((name, len(seq), dep.get(cid, -1.0), end_overlap(seq) if keep else -1))
    os.replace(tp + ".tmp", tp)
    os.replace(qp + ".tmp", qp)
    return hab, si, s, meta, n


def extract():
    S = samples()
    jobs = []
    for hab in HABS:
        os.makedirs(os.path.join(WD, hab), exist_ok=True)
        if os.path.exists(os.path.join(WD, hab, "meta.tsv.gz")):
            continue
        for si, r in enumerate(S):
            if r["habitat"] == hab:
                jobs.append((hab, si, r["sample_name"]))
    t0 = time.time()
    got = collections.defaultdict(list)
    with ProcessPoolExecutor(4) as ex:                  # HDD: few readers
        for hab, si, s, meta, n in ex.map(extract_one, jobs):
            got[hab].append((si, meta))
            print(f"{hab:10s} {s:36s} T {sum(v for k, v in n.items() if k[0] == 'T') / 1e6:7.1f} Mbp  "
                  f"Q U {n['QU'] / 1e6:6.1f}  K {n['QK'] / 1e6:5.1f}  R {n['QR'] / 1e6:5.1f}  "
                  f"{time.time() - t0:5.0f} s", flush=True)
    for hab, lst in got.items():
        d = os.path.join(WD, hab)
        for kind in "TQ":
            with open(os.path.join(d, kind + ".fa.tmp"), "w") as fo:
                for si, _ in sorted(lst):
                    p = os.path.join(d, f"{kind}.{si}.fa")
                    with open(p) as fi:
                        while True:
                            b = fi.read(1 << 24)
                            if not b:
                                break
                            fo.write(b)
                    os.unlink(p)
            os.replace(os.path.join(d, kind + ".fa.tmp"), os.path.join(d, kind + ".fa"))
        with gzip.open(os.path.join(d, "meta.tsv.gz.tmp"), "wt") as fo:
            fo.write("name\tlength\tdepth\tend_overlap\n")
            for si, meta in sorted(lst):
                for name, ln, dp, eo in meta:
                    fo.write(f"{name}\t{ln}\t{dp:.3f}\t{eo}\n")
        os.replace(os.path.join(d, "meta.tsv.gz.tmp"), os.path.join(d, "meta.tsv.gz"))
    print(f"extract done in {time.time() - t0:.0f} s", flush=True)


# ---------------------------------------------------------------- align

def align():
    for hab in HABS:
        d = os.path.join(WD, hab)
        out = os.path.join(d, "hits.paf.gz")
        if os.path.exists(out):
            continue
        t0 = time.time()
        cmd = [MM2, "-x", "asm20", "-c", "--secondary=yes", "-N", "200", "-p", "0.2", "-I", "24g",
               "-t", THREADS, os.path.join(d, "T.fa"), os.path.join(d, "Q.fa")]
        nin = nout = 0
        with open(os.path.join(d, "minimap2.log"), "w") as log, gzip.open(out + ".tmp", "wt", compresslevel=1) as fo:
            p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log, text=True, bufsize=1 << 20)
            for line in p.stdout:
                nin += 1
                f = line.split("\t", 12)
                if f[0].split("|", 1)[0] == f[5].split("|", 1)[0]:
                    continue                                  # same sample: repeats, not recurrence
                nm, al = int(f[9]), int(f[10])
                if al < 300 or nm < 0.90 * al:
                    continue
                fo.write("\t".join(f[:12]) + "\n")
                nout += 1
            p.wait()
            if p.returncode != 0:
                raise RuntimeError(f"minimap2 failed on {hab}")
        os.replace(out + ".tmp", out)
        print(f"{hab:10s} blocks {nin:12,d} -> kept {nout:12,d}  {time.time() - t0:6.0f} s", flush=True)


# ---------------------------------------------------------------- analyze

def geometry(qs, qe, ql, ts, te, tl):
    qc, tc = (qe - qs) / ql, (te - ts) / tl
    if qc >= COV and tc >= COV:
        return "mutual"
    if qc >= COV:
        return "q_in_t"
    if tc >= COV:
        return "t_in_q"
    return "overlap"


def lband(n):
    return "1-2k" if n < 2000 else ("2-5k" if n < 5000 else ">=5k")


def analyze():
    os.makedirs(RES, exist_ok=True)
    S = samples()
    study = {si: r["study"] for si, r in enumerate(S)}
    summ = {"params": {"MINLEN": MINLEN, "ID_SP": ID_SP, "ID_ST": ID_ST, "COV": COV, "MINALN": MINALN,
                       "KEEP_KR": KEEP_KR}, "habitats": {}}
    allq = gzip.open(os.path.join(RES, "queries.tsv.gz.tmp"), "wt")
    allq.write("habitat\tname\tclass\tlength\tdepth\tend_overlap\tn_any\tn_frag\tn_mutual\tn_frag_st\t"
               "n_frag_xstudy\tbinned_elsewhere\tbest_geom\tbest_id\tpartner_samples\n")
    pair_bp = collections.Counter()          # (hab, sa, sb) -> unexplained bp of sa recurring (frag) in sb
    for hab in HABS:
        d = os.path.join(WD, hab)
        meta = {}
        with gzip.open(os.path.join(d, "meta.tsv.gz"), "rt") as fh:
            next(fh)
            for line in fh:
                n, ln, dp, eo = line.rstrip("\n").split("\t")
                meta[n] = (int(ln), float(dp), int(eo))
        # best block per (query, target)
        best = {}
        with gzip.open(os.path.join(d, "hits.paf.gz"), "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                q, t = f[0], f[5]
                nm, al = int(f[9]), int(f[10])
                k = (q, t)
                if k not in best or nm > best[k][0]:
                    best[k] = (nm, al, int(f[1]), int(f[2]), int(f[3]), int(f[6]), int(f[7]), int(f[8]))
        perq = collections.defaultdict(list)
        for (q, t), v in best.items():
            perq[q].append((t, v))
        del best
        acc = collections.defaultdict(lambda: collections.Counter())
        for q, (ln, dp, eo) in meta.items():
            c = q.rsplit("|", 1)[1]
            if eo < 0:                                     # target-only contig (not a query)
                continue
            si = int(q.split("|", 1)[0][1:])
            anyS, fragS, mutS, stS, xsS, binned_else = set(), set(), set(), set(), set(), False
            bgeom, bid, rank = "none", 0.0, -1
            order = {"mutual": 3, "q_in_t": 2, "t_in_q": 1, "overlap": 0}
            for t, (nm, al, ql, qs, qe, tl, ts, te) in perq.get(q, ()):
                ident = nm / al
                if ident < ID_SP or al < MINALN:
                    continue
                ti = int(t.split("|", 1)[0][1:])
                g = geometry(qs, qe, ql, ts, te, tl)
                anyS.add(ti)
                if g in ("mutual", "q_in_t"):
                    fragS.add(ti)
                    if ident >= ID_ST:
                        stS.add(ti)
                    if study[ti] != study[si]:
                        xsS.add(ti)
                    if t.rsplit("|", 1)[1] == "B":
                        binned_else = True
                if g == "mutual":
                    mutS.add(ti)
                if order[g] > rank or (order[g] == rank and ident > bid):
                    bgeom, bid, rank = g, ident, order[g]
            allq.write(f"{hab}\t{q}\t{c}\t{ln}\t{dp:.2f}\t{eo}\t{len(anyS)}\t{len(fragS)}\t{len(mutS)}\t{len(stS)}\t"
                       f"{len(xsS)}\t{int(binned_else)}\t{bgeom}\t{bid:.4f}\t{','.join(map(str, sorted(fragS)))}\n")
            for key in (c, c + "|" + lband(ln)):
                A = acc[key]
                A["n"] += 1
                A["bp"] += ln
                A["bp_any"] += ln * bool(anyS)
                A["bp_frag"] += ln * bool(fragS)
                A["bp_mutual"] += ln * bool(mutS)
                A["bp_frag_strain"] += ln * bool(stS)
                A["bp_frag_xstudy"] += ln * bool(xsS)
                A["bp_frag_samestudy_only"] += ln * (bool(fragS) and not xsS)
                A["bp_frag_binned_elsewhere"] += ln * (bool(fragS) and binned_else)
                A["bp_frag_never_binned"] += ln * (bool(fragS) and not binned_else)
                A["bp_frag_ge3"] += ln * (len(fragS) >= 2)          # in >= 3 samples counting its own
                A["n_circ"] += eo >= 50
                A["n_frag"] += bool(fragS)
                A["n_frag_circ"] += bool(fragS) and eo >= 50
                A["n_mutual"] += bool(mutS)
                A["n_mutual_circ"] += bool(mutS) and eo >= 50
                A["geom_" + bgeom] += 1
            if c == "U" and not binned_else:
                for ti in fragS:
                    pair_bp[(hab, si, ti)] += ln
        H = {}
        for key, A in acc.items():
            bp = A["bp"] or 1
            H[key] = {"fragments": A["n"], "Mbp": round(A["bp"] / 1e6, 2),
                      **{k: round(A[k] / bp, 4) for k in ("bp_any", "bp_frag", "bp_mutual", "bp_frag_strain",
                                                          "bp_frag_xstudy", "bp_frag_samestudy_only",
                                                          "bp_frag_binned_elsewhere", "bp_frag_never_binned",
                                                          "bp_frag_ge3")},
                      "circular_share": round(A["n_circ"] / max(A["n"], 1), 4),
                      "circular_share_frag": round(A["n_frag_circ"] / max(A["n_frag"], 1), 4),
                      "circular_share_mutual": round(A["n_mutual_circ"] / max(A["n_mutual"], 1), 4),
                      "best_geometry": {g: A["geom_" + g] for g in ("mutual", "q_in_t", "t_in_q", "overlap", "none")}}
        summ["habitats"][hab] = H
        u = H.get("U", {})
        print(f"{hab:10s} U {u.get('Mbp', 0):8.1f} Mbp  recur any {100 * u.get('bp_any', 0):5.1f}%  "
              f"frag {100 * u.get('bp_frag', 0):5.1f}%  mutual {100 * u.get('bp_mutual', 0):5.1f}%  "
              f"x-study {100 * u.get('bp_frag_xstudy', 0):5.1f}%  binned-elsewhere "
              f"{100 * u.get('bp_frag_binned_elsewhere', 0):5.1f}%  circ(mutual) "
              f"{100 * u.get('circular_share_mutual', 0):5.1f}%", flush=True)
    allq.close()
    os.replace(os.path.join(RES, "queries.tsv.gz.tmp"), os.path.join(RES, "queries.tsv.gz"))
    # sample pairs: never-binned unexplained DNA one sample shares (as whole fragments) with another
    pairs = []
    for (hab, a, b), bp in pair_bp.items():
        pairs.append({"habitat": hab, "sample": S[a]["sample_name"], "partner": S[b]["sample_name"],
                      "same_study": S[a]["study"] == S[b]["study"], "study": S[a]["study"],
                      "partner_study": S[b]["study"], "unexplained_never_binned_Mbp": round(bp / 1e6, 3)})
    pairs.sort(key=lambda r: -r["unexplained_never_binned_Mbp"])
    summ["pairs_top"] = pairs[:40]
    tot = sum(r["unexplained_never_binned_Mbp"] for r in pairs) or 1
    summ["pairs_same_study_share"] = round(sum(r["unexplained_never_binned_Mbp"] for r in pairs
                                               if r["same_study"]) / tot, 4)
    npair = collections.Counter()
    for hab in HABS:
        idx = [si for si, r in enumerate(S) if r["habitat"] == hab]
        for a in idx:
            for b in idx:
                if a != b:
                    npair["all"] += 1
                    npair["same"] += S[a]["study"] == S[b]["study"]
    summ["ordered_pairs_same_study_share"] = round(npair["same"] / npair["all"], 4)
    summ["pairs_ge_1Mbp"] = sum(r["unexplained_never_binned_Mbp"] >= 1 for r in pairs)
    summ["pairs_ge_100kbp"] = sum(r["unexplained_never_binned_Mbp"] >= 0.1 for r in pairs)
    json.dump(summ, open(os.path.join(RES, "summary.json"), "w"), indent=1)
    print(f"pairs sharing >= 1 Mbp of never-binned unexplained DNA: {summ['pairs_ge_1Mbp']}; >= 100 kbp: "
          f"{summ['pairs_ge_100kbp']}; same-study share of that DNA {100 * summ['pairs_same_study_share']:.1f}% "
          f"(same-study share of ordered pairs {100 * summ['ordered_pairs_same_study_share']:.1f}%)")


# ---------------------------------------------------------------- annotate

def annotate():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import multiprocessing
    from hgt_annotate import CLASS_RULES, DIAMOND, KODB, classify, kegg, prodigal
    rng = random.Random(SEED)
    wd = os.path.join(WD, "annot")
    os.makedirs(wd, exist_ok=True)
    # classes of unexplained unbinned fragments, by their best cross-sample match
    groups = collections.defaultdict(list)
    for r in csv.DictReader(gzip.open(os.path.join(RES, "queries.tsv.gz"), "rt"), delimiter="\t"):
        c = r["class"]
        if c == "U":
            if int(r["n_mutual"]):
                g = "U mutual"
            elif int(r["n_frag"]):
                g = "U contained"
            elif int(r["n_any"]):
                g = "U partial"
            else:
                g = "U no match"
        elif c == "K":
            g = "K recurring" if int(r["n_frag"]) else "K no match"
        else:
            continue
        groups[g].append((r["habitat"], r["name"], int(r["length"])))
    pick = {}
    for g, lst in groups.items():
        rng.shuffle(lst)
        for hab, name, ln in lst[:NANNOT]:
            pick[(hab, name)] = g
    nch = 24
    fas = [os.path.join(wd, f"c{c:02d}.fa") for c in range(nch)]
    if not all(os.path.exists(f) for f in fas):
        outs = [open(f + ".tmp", "w") for f in fas]
        for hab in HABS:
            want = {name: g for (h, name), g in pick.items() if h == hab}
            name, buf = None, []

            def flush():
                if name in want:
                    o = outs[zlib.crc32(name.encode()) % nch]
                    o.write(f">{want[name].replace(' ', '_')}|{hab}|{name}\n{''.join(buf)}\n")
            with open(os.path.join(WD, hab, "Q.fa")) as fh:
                for line in fh:
                    if line[0] == ">":
                        if name:
                            flush()
                        name, buf = line[1:].strip(), []
                    else:
                        buf.append(line.strip())
            if name:
                flush()
            print(f"{hab} extracted", flush=True)
        for o in outs:
            o.close()
        for f in fas:
            os.replace(f + ".tmp", f)
    with multiprocessing.get_context("fork").Pool(int(THREADS)) as pool:
        faas = pool.map(prodigal, fas)
    allp = os.path.join(wd, "proteins.faa")
    if not os.path.exists(allp):
        with open(allp + ".tmp", "w") as fo:
            for f in faas:
                fo.write(open(f).read())
        os.replace(allp + ".tmp", allp)
    hits = os.path.join(wd, "ko.tsv")
    if not os.path.exists(hits):
        subprocess.run([DIAMOND, "blastp", "--db", KODB, "-q", allp, "-o", hits + ".tmp", "--max-target-seqs", "1",
                        "--evalue", "1e-10", "--id", "30", "--query-cover", "50", "-p", THREADS, "--outfmt", "6",
                        "qseqid", "sseqid", "pident", "length", "qlen", "evalue"], check=True, capture_output=True)
        os.replace(hits + ".tmp", hits)
    ko = {}
    for line in open(hits):
        q, s_ = line.split("\t")[:2]
        if q not in ko and "~" in s_:
            ko[q] = s_.split("~")[1]
    names, brite = kegg()
    genes = collections.defaultdict(collections.Counter)
    frag = collections.defaultdict(lambda: collections.defaultdict(set))   # group -> class -> fragments
    nfrag = collections.Counter()
    for (hab, name), g in pick.items():
        nfrag[g] += 1
    flen, coding = {}, collections.Counter()        # coding density: eukaryotic / non-coding DNA scores low
    for f in fas:
        nm = None
        for line in open(f):
            if line[0] == ">":
                nm = line[1:].strip()
            else:
                flen[nm] = flen.get(nm, 0) + len(line.strip())
    for line in open(allp):
        if line[0] != ">":
            continue
        gid = line[1:].split()[0]
        fr = gid.rsplit("_", 1)[0]
        h = line.split(" # ")
        if len(h) >= 3:
            coding[fr] += int(h[2]) - int(h[1]) + 1
        g = fr.split("|", 1)[0].replace("_", " ")
        c = classify(ko.get(gid), names, brite)
        genes[g][c] += 1
        frag[g][c].add(fr)
        if c in MOBILE:
            frag[g]["any mobile"].add(fr)
    cls = [c for c, _, _ in CLASS_RULES] + ["other KEGG ortholog", "no KEGG ortholog"]
    dens = collections.defaultdict(list)
    for nm, ln in flen.items():
        dens[nm.split("|", 1)[0].replace("_", " ")].append(min(1.0, coding[nm] / ln))
    out = {}
    for g in sorted(genes):
        C, n = genes[g], sum(genes[g].values())
        dl = sorted(dens[g])
        out[g] = {"fragments": nfrag[g], "genes": n,
                  "coding_density_median": round(dl[len(dl) // 2], 3) if dl else None,
                  "fragments_coding_below_0.6": round(sum(x < 0.6 for x in dl) / max(len(dl), 1), 4),
                  "mobile_genes": round(sum(C[c] for c in MOBILE) / n, 4),
                  "phage_genes": round(C["phage"] / n, 4),
                  "transposase_genes": round(C["transposase"] / n, 4),
                  "ribosome_genes": round(C["ribosome / translation"] / n, 4),
                  "no_KO_genes": round(C["no KEGG ortholog"] / n, 4),
                  "fragments_with_mobile": round(len(frag[g]["any mobile"]) / max(nfrag[g], 1), 4),
                  "fragments_with_ribosome": round(len(frag[g]["ribosome / translation"]) / max(nfrag[g], 1), 4),
                  "classes": {c: C[c] for c in cls}}
        print(f"{g:14s} fragments {nfrag[g]:5d} genes {n:6d}  mobile {100 * out[g]['mobile_genes']:5.2f}%  "
              f"phage {100 * out[g]['phage_genes']:5.2f}%  ribosome {100 * out[g]['ribosome_genes']:5.2f}%  "
              f"no KO {100 * out[g]['no_KO_genes']:5.1f}%  coding<0.6 "
              f"{100 * out[g]['fragments_coding_below_0.6']:5.1f}%  frag w/ mobile "
              f"{100 * out[g]['fragments_with_mobile']:5.1f}%  w/ ribosomal {100 * out[g]['fragments_with_ribosome']:5.1f}%")
    json.dump(out, open(os.path.join(RES, "content.json"), "w"), indent=1)


# ---------------------------------------------------------------- what the top sample pairs share

def pairs():
    """The never-binned unexplained DNA that the 12 best-linked sample pairs share as whole fragments: is it one
    organism (consistent depth, prokaryotic coding density) or a mixture (host DNA, elements, many organisms)?"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from hgt_annotate import prodigal
    S = samples()
    idx = {r["sample_name"]: si for si, r in enumerate(S)}
    summ = json.load(open(os.path.join(RES, "summary.json")))
    top = summ["pairs_top"][:12]
    want = {}                                  # (hab, query name) -> pair index
    for r in csv.DictReader(gzip.open(os.path.join(RES, "queries.tsv.gz"), "rt"), delimiter="\t"):
        if r["class"] != "U" or r["binned_elsewhere"] == "1" or not r["partner_samples"]:
            continue
        si = int(r["name"].split("|", 1)[0][1:])
        part = set(int(x) for x in r["partner_samples"].split(","))
        for pi, p in enumerate(top):
            if p["habitat"] == r["habitat"] and idx[p["sample"]] == si and idx[p["partner"]] in part:
                want[(r["habitat"], r["name"])] = (pi, int(r["length"]), float(r["depth"]))
    wd = os.path.join(WD, "pairs")
    os.makedirs(wd, exist_ok=True)
    fa = os.path.join(wd, "shared.fa")
    gc = {}
    with open(fa, "w") as fo:
        def emit(hab, name, buf):
            if name and (hab, name) in want:
                seq = "".join(buf)
                gc[(hab, name)] = (seq.count("G") + seq.count("C")) / max(len(seq), 1)
                fo.write(f">p{want[(hab, name)][0]}|{hab}|{name}\n{seq}\n")
        for hab in sorted({h for h, _ in want}):
            name, buf = None, []
            with open(os.path.join(WD, hab, "Q.fa")) as fh:
                for line in fh:
                    if line[0] == ">":
                        emit(hab, name, buf)
                        name, buf = line[1:].strip(), []
                    else:
                        buf.append(line.strip())
            emit(hab, name, buf)
    faa = prodigal(fa)
    coding = collections.Counter()
    for line in open(faa):
        if line[0] == ">":
            h = line.split(" # ")
            fr = h[0][1:].rsplit("_", 1)[0]
            coding[fr] += int(h[2]) - int(h[1]) + 1
    out = []
    for pi, p in enumerate(top):
        rows = [(k, v) for k, v in want.items() if v[0] == pi]
        if not rows:
            continue
        L = sorted(v[1] for _, v in rows)
        D = sorted(v[2] for _, v in rows if v[2] >= 0)
        G = sorted(gc[k] for k, _ in rows)
        cd = sorted(min(1.0, coding[f"p{pi}|{k[0]}|{k[1]}"] / v[1]) for k, v in rows)
        q = lambda a, f: a[min(len(a) - 1, int(f * len(a)))] if a else None
        out.append({**p, "fragments": len(rows), "Mbp": round(sum(L) / 1e6, 3), "length_median": q(L, 0.5),
                    "length_max": L[-1], "depth_q25_q50_q75": [q(D, .25), q(D, .5), q(D, .75)],
                    "gc_q10_q50_q90": [round(q(G, .1), 3), round(q(G, .5), 3), round(q(G, .9), 3)],
                    "coding_median": round(q(cd, .5), 3),
                    "fragments_coding_below_0.6": round(sum(x < 0.6 for x in cd) / len(cd), 3)})
        o = out[-1]
        print(f"{p['habitat']:10s} {p['study'][:28]:28s} -> {p['partner_study'][:28]:28s} {o['Mbp']:6.2f} Mbp "
              f"{o['fragments']:5d} frags  len50 {o['length_median']:6d} max {o['length_max']:7d}  depth "
              f"{o['depth_q25_q50_q75']}  GC {o['gc_q10_q50_q90']}  coding50 {o['coding_median']}  "
              f"<0.6 {100 * o['fragments_coding_below_0.6']:.0f}%")
    json.dump(out, open(os.path.join(RES, "pairs.json"), "w"), indent=1)


# ---------------------------------------------------------------- aif against minimap2 on one habitat

def aifcmp():
    """Can aif find the recurring fragments? One habitat (HAB, default gut): each sample's contigs >= MINLEN are one
    database reference; queries as for minimap2. A (query, other sample) pair recurs as a fragment for minimap2 when
    a block at >= ID_SP covers >= COV of the query (geometry mutual or q_in_t), for aif when ANI >= ID_SP and
    AF >= COV. Scored on the U queries; minimap2 is the truth."""
    hab = os.environ.get("HAB", "gut")
    AIF = os.path.join(ROOT, "bin", "aif")
    d = os.path.join(WD, hab)
    ad = os.path.join(d, "aif")
    os.makedirs(ad, exist_ok=True)
    os.makedirs(RES, exist_ok=True)
    lst = os.path.join(ad, "refs.txt")
    if not os.path.exists(lst):
        outs = {}
        with open(os.path.join(d, "T.fa")) as fh:
            o = None
            for line in fh:
                if line[0] == ">":
                    s = line[1:].split("|", 1)[0]
                    if s not in outs:
                        outs[s] = open(os.path.join(ad, s + ".fa"), "w")
                    o = outs[s]
                o.write(line)
        for o in outs.values():
            o.close()
        with open(lst + ".tmp", "w") as fo:
            for s in sorted(outs, key=lambda x: int(x[1:])):
                fo.write(f"{os.path.join(ad, s + '.fa')}\t{s}\n")
        os.replace(lst + ".tmp", lst)
    db = os.path.join(ad, "T.aifd")
    tm = {}
    if not os.path.exists(db):
        t0 = time.time()
        subprocess.run([AIF, "db", "build", "-o", db, "--list", lst, "-t", THREADS], check=True,
                       stdout=subprocess.DEVNULL, stderr=open(os.path.join(ad, "build.log"), "w"))
        tm["build_s"] = round(time.time() - t0, 1)
    nref = sum(1 for _ in open(lst))
    out = os.path.join(ad, "search.tsv.gz")
    if not os.path.exists(out):
        t0 = time.time()
        with gzip.open(out + ".tmp", "wt", compresslevel=1) as fo:
            p = subprocess.Popen([AIF, "db", "search", db, os.path.join(d, "Q.fa"), "-t", THREADS, "-n", str(nref),
                                  "--max-cand", str(nref)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20,
                                 stderr=open(os.path.join(ad, "search.log"), "w"))
            for line in p.stdout:
                fo.write(line)
            p.wait()
            if p.returncode != 0:
                raise RuntimeError("aif search failed")
        os.replace(out + ".tmp", out)
        tm["search_s"] = round(time.time() - t0, 1)
    # truth: minimap2 fragment-level recurrence per (query, sample)
    truth = set()
    with gzip.open(os.path.join(d, "hits.paf.gz"), "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if not f[0].endswith("|U"):
                continue
            nm, al = int(f[9]), int(f[10])
            if al < MINALN or nm < ID_SP * al:
                continue
            if (int(f[3]) - int(f[2])) / int(f[1]) >= COV:
                truth.add((f[0], f[5].split("|", 1)[0]))
    call = set()
    hdr = None
    with gzip.open(out, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if hdr is None and f[0] == "contig":
                hdr = {k: i for i, k in enumerate(f)}
                continue
            if hdr is None or not f[0].endswith("|U"):
                continue
            ref = f[hdr["reference"]]
            if ref == f[0].split("|", 1)[0]:
                continue
            try:
                ani, af = float(f[hdr["ani"]]), float(f[hdr["af"]])
            except ValueError:
                continue
            if ani >= ID_SP and af >= COV:
                call.add((f[0], ref))
    tp = len(truth & call)
    res = {"habitat": hab, "references": nref, **tm, "truth_pairs": len(truth), "aif_pairs": len(call),
           "recall": round(tp / max(len(truth), 1), 4), "precision": round(tp / max(len(call), 1), 4)}
    prev = {}
    pj = os.path.join(RES, "aifcmp.json")
    if os.path.exists(pj):
        prev = json.load(open(pj))
    prev[hab] = {**prev.get(hab, {}), **res}
    json.dump(prev, open(pj, "w"), indent=1)
    print(json.dumps(prev[hab]))


if __name__ == "__main__":
    {"extract": extract, "align": align, "analyze": analyze, "annotate": annotate, "aifcmp": aifcmp,
     "pairs": pairs}[sys.argv[1]]()
