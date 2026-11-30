#!/usr/bin/env python3
"""Screen with aif, confirm by alignment: alignment-grade calls at a fraction of an aligner's cost.

aif alone trades recall for cost: on the BLAST validation set it calls 52% of the cross-genus windows at 94%
precision, where LexicMap finds 71% at 98% but takes 150-200 times as long (Section 3). The two are not
alternatives. aif's SEARCH proposes the right partner far more often than its calls keep: with 512 candidates per
window its raw output contains 95.6% of BLAST's cross-genus windows, and it is the sketch's ANI estimate, not the
search, that discards them. So aif can serve as a screen and an aligner confirm what it proposes.

Stage 1 (screen): aif db search, every candidate with ANI >= SCREEN_ANI and >= 500 aligned bases is a CANDIDATE
  (window, genome) pair. Lowering the threshold raises recall and the number of pairs to confirm.
Stage 2 (confirm): the candidates are grouped by partner genome and each group is aligned with minimap2 (asm5,
  base-level, every secondary alignment) against that one genome. A call is an alignment of >= 500 bases at
  >= 99% identity, the criterion of Smillie et al. and of Table 1.

Only the genomes aif proposes are ever aligned - here 10-20% of GTDB for 60 query genomes - so the cost scales
with the queries, not with the database. Scored against the same BLAST truth as Table 1.

Stages (data in data/hgt/twostage/, results in results_hgt/twostage.json):
  screen [N]   aif db search with N candidates (default 512) -> raw_nN.tsv
  confirm ANI  align the candidates at >= ANI with minimap2  -> conf_ANI.tsv, conf_ANI.time
  score        recall and precision of every stage against BLAST -> results_hgt/twostage.json

Usage: /usr/bin/python3 -I bench_real/hgt_twostage.py screen 512; ... confirm 0.95; ... score
"""
import collections
import csv
import gzip
import json
import multiprocessing
import os
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
HD = os.path.join(ROOT, "data", "hgt")
TD = os.path.join(HD, "twostage")
VD = os.path.join(HD, "validate_complete")
WIN = os.path.join(VD, "blast_sub_windows.fa")
AIF = os.path.join(ROOT, "bin", "aif")
DB = os.path.join(ROOT, "data", "gtdb", "aif", "gtdb_0.88.aifd")
MM2 = os.path.join(ROOT, "data", "envs", "compare", "bin", "minimap2")
ANI_MIN, BP_MIN = 0.99, 500
NPROC = 40


def genomes():
    return {r["accession"]: r for r in csv.DictReader(open(os.path.join(HD, "genomes.tsv")), delimiter="\t")}


def screen(n=512):
    os.makedirs(TD, exist_ok=True)
    out = os.path.join(TD, f"raw_n{n}.tsv")
    if os.path.exists(out):
        return out
    cmd = (f"/usr/bin/time -f '%e %M' -o {out}.time {AIF} db search {DB} {WIN} -t 48 -n {n} --max-cand {n} "
           f"| awk -F'\\t' 'NR>1 && $10==\"ok\" {{print $1\"\\t\"$2\"\\t\"$4\"\\t\"$5}}' > {out}.tmp")
    subprocess.run(cmd, shell=True, check=True)
    os.replace(out + ".tmp", out)
    print("screen", open(out + ".time").read().strip(), flush=True)
    return out


def windows():
    seq, name = {}, None
    for line in open(WIN):
        if line[0] == ">":
            name = line[1:].strip()
            seq[name] = []
        else:
            seq[name].append(line.strip())
    return {k: "".join(v) for k, v in seq.items()}


def confirm_one(job):
    """align one partner genome's candidate windows against it; returns calls as (window, genome) with aligned bp"""
    ref, path, recs = job
    td = tempfile.mkdtemp(dir=os.path.join(TD, "tmp"))
    try:
        q = os.path.join(td, "q.fa")
        with open(q, "w") as fo:
            for h, s in recs:
                fo.write(f">{h}\n{s}\n")
        r = os.path.join(td, "r.fa")
        with gzip.open(path, "rb") as fi, open(r, "wb") as fo:
            shutil.copyfileobj(fi, fo)
        p = subprocess.run([MM2, "-x", "asm5", "-c", "-N", "50", "-p", "0.0", "--secondary=yes", "-t", "1", r, q],
                           capture_output=True, text=True, check=True)
        cov = collections.defaultdict(list)
        best = collections.defaultdict(int)      # longest SINGLE alignment: minimap2 splits divergent regions into
        for line in p.stdout.splitlines():       # identical pieces, which a union of pieces cannot tell from one HSP
            f = line.split("\t")
            if len(f) < 12:
                continue
            m, blen = int(f[9]), int(f[10])
            if blen and m / blen >= ANI_MIN:
                cov[f[0]].append((int(f[2]), int(f[3])))
                best[f[0]] = max(best[f[0]], m)
        out = []
        for w, iv in cov.items():
            iv.sort()
            tot, cs, ce = 0, -1, -1
            for a, b in iv:
                if a > ce:
                    tot += max(0, ce - cs)
                    cs, ce = a, b
                else:
                    ce = max(ce, b)
            tot += max(0, ce - cs)
            if tot >= BP_MIN:
                out.append((w, ref, tot, best[w]))
        return out
    except subprocess.CalledProcessError:
        return []
    finally:
        shutil.rmtree(td, ignore_errors=True)


def confirm(thr):
    os.makedirs(os.path.join(TD, "tmp"), exist_ok=True)
    G = genomes()
    W = windows()
    by = collections.defaultdict(list)
    for line in open(os.path.join(TD, "raw_n512.tsv")):
        w, ref, ani, af = line.rstrip("\n").split("\t")
        if w.split("|")[0] == ref or ref not in G:
            continue
        if float(ani) >= thr and float(af) * int(w.split("|")[3]) >= BP_MIN:
            by[ref].append(w)
    jobs = [(ref, G[ref]["path"], [(w, W[w]) for w in ws if w in W]) for ref, ws in by.items()]
    print(f"confirm: {sum(len(j[2]) for j in jobs):,} candidate pairs over {len(jobs):,} genomes", flush=True)
    out = os.path.join(TD, f"conf_{thr}.tsv")
    t0 = time.time()
    n = 0
    with open(out + ".tmp", "w") as fo, multiprocessing.get_context("fork").Pool(NPROC) as pool:
        for i, res in enumerate(pool.imap_unordered(confirm_one, jobs, chunksize=8)):
            for w, ref, bp, sb in res:
                fo.write(f"{w}\t{ref}\t{bp}\t{sb}\n")
                n += 1
            if (i + 1) % 2000 == 0:
                print(f"  {i + 1:,}/{len(jobs):,} genomes, {time.time() - t0:.0f} s", flush=True)
    os.replace(out + ".tmp", out)
    el = time.time() - t0
    json.dump({"threshold": thr, "pairs": sum(len(j[2]) for j in jobs), "genomes": len(jobs), "calls": n,
               "confirm_s": el, "procs": NPROC}, open(os.path.join(TD, f"conf_{thr}.time"), "w"))
    print(f"confirm done: {n:,} calls in {el:.0f} s on {NPROC} processes", flush=True)


def truth_set(G):
    U = {l[1:].split("|")[0] for l in open(os.path.join(VD, "U.fa")) if l[0] == ">"}
    T = set()
    bd = os.path.join(VD, "blast")
    for f in os.listdir(bd):
        if not f.endswith(".tsv"):
            continue
        for line in open(os.path.join(bd, f)):
            q, sid, pi, le, qs, qe = line.rstrip("\n").split("\t")
            q = q.replace("__", "|")
            t = sid.split("__")[0]
            if t != q.split("|")[0] and float(pi) >= 99.0 and int(le) >= BP_MIN:
                T.add((q.rsplit("|", 1)[0], t))
    return T, U


def score():
    from hgt_analyze import lca_class
    G = genomes()
    for g in G.values():
        g["tax"] = [x[3:] for x in g["taxonomy"].split(";")]
    T, U = truth_set(G)

    def xg(S):
        return {k for k in S if lca_class(G[k[0].split("|")[0]]["tax"], G[k[1]]["tax"]) >= 1}

    def sc(S, label, secs):
        S = {k for k in S if k[1] in U}
        b = S & T
        return {"stage": label, "calls": len(S), "both": len(b), "recall": len(b) / len(T),
                "precision": len(b) / max(1, len(S)), "recall_cross_genus": len(xg(b)) / len(xg(T)),
                "precision_cross_genus": len(xg(b)) / max(1, len(xg(S))), "seconds": secs}
    out = {"truth": len(T), "truth_cross_genus": len(xg(T)), "stages": []}
    screen_s = next(float(t) for t in open(os.path.join(TD, "raw_n512.tsv.time")).read().split()
                    if t.replace(".", "", 1).isdigit())
    # aif alone, as the atlas calls it
    A = set()
    for line in open(os.path.join(TD, "raw_n512.tsv")):
        w, ref, ani, af = line.rstrip("\n").split("\t")
        if w.split("|")[0] != ref and float(ani) >= ANI_MIN and float(af) * int(w.split("|")[3]) >= BP_MIN:
            A.add((w.rsplit("|", 1)[0], ref))
    out["stages"].append(sc(A, "aif alone (512 candidates, ANI >= 99%)", screen_s))
    for f in sorted(os.listdir(TD)):
        if f.startswith("conf_") and f.endswith(".tsv"):
            thr = f[5:-4]
            tm = json.load(open(os.path.join(TD, f"conf_{thr}.time")))
            rows = []
            for line in open(os.path.join(TD, f)):
                g = line.rstrip("\n").split("\t")
                rows.append((g[0].rsplit("|", 1)[0], g[1], int(g[2]), int(g[3]) if len(g) > 3 else 0))
            for lab, sel in (("", lambda u, b: u >= BP_MIN),
                             (", single block >= 1 kb", lambda u, b: b >= 1000),
                             (", single block >= 2 kb", lambda u, b: b >= 2000)):
                if lab and not any(r_[3] for r_ in rows):
                    continue
                C = {(w, ref) for w, ref, u, b in rows if sel(u, b)}
                r = sc(C, f"aif screen at ANI >= {float(thr) * 100:.0f}% + minimap2 confirm{lab}",
                       screen_s + tm["confirm_s"])
                r.update({k: tm[k] for k in ("pairs", "genomes", "confirm_s")})
                out["stages"].append(r)
    lb = os.path.join(ROOT, "results_hgt", "lexicmap_bench.json")
    if os.path.exists(lb):
        L = json.load(open(lb))
        a = L["accuracy"]["lexicmap_ssd_n128"]["windows"]
        out["stages"].append({"stage": "LexicMap (top 128 genomes, whole GTDB)", "calls": a["calls"],
                              "recall": a["recall"], "precision": a["precision"],
                              "recall_cross_genus": a["recall_cross_genus"],
                              "precision_cross_genus": a["precision_cross_genus"],
                              "seconds": L["runs"]["lexicmap_ssd_n128"]["s"]})
    json.dump(out, open(os.path.join(ROOT, "results_hgt", "twostage.json"), "w"), indent=1)
    print(f"BLAST truth: {out['truth']} windows, {out['truth_cross_genus']} cross-genus\n")
    print(f"{'stage':52s} {'calls':>8s} {'xg recall':>10s} {'xg prec':>8s} {'seconds':>9s}")
    for s in out["stages"]:
        print(f"{s['stage']:52s} {s['calls']:8,} {100 * s['recall_cross_genus']:9.1f}% "
              f"{100 * s['precision_cross_genus']:7.1f}% {s['seconds']:9.0f}")


def main():
    a = sys.argv[1]
    if a == "screen":
        screen(int(sys.argv[2]) if len(sys.argv) > 2 else 512)
    elif a == "confirm":
        confirm(float(sys.argv[2]))
    elif a == "score":
        score()


if __name__ == "__main__":
    main()
