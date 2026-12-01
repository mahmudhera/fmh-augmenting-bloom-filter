#!/usr/bin/env python3
"""Confirm pilot recruitments by alignment: does a short contig recruited to a GTDB species really align to it?

aif's identity estimate is the project's known weak link (it over-estimates ANI below 90%, and the HGT work
showed the search is far better than the calls). So a recruitment rate of 43-50% on 0.5-2 kb contigs means
nothing until the claims are aligned. For a stratified sample of recruited contigs, fetch the claimed GTDB
representative and align the contig to it with minimap2; a recruitment is CONFIRMED when the best alignment
has >= 95% identity over >= 50% of the contig.

Usage: /usr/bin/python3 -I bench_real/hgt_recruit_confirm.py
"""
import collections
import csv
import gzip
import os
import random
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SD = os.path.join(ROOT, "data", "hgt", "spire")
RAW = os.path.join(SD, "raw")
PD = os.path.join(SD, "pilot")
REPS = os.path.join(ROOT, "data", "gtdb", "reps", "gtdb_genomes_reps_r232", "database")
MM2 = os.path.join(ROOT, "data", "envs", "compare", "bin", "minimap2")

ANI_SP, AF_MIN = 0.95, 0.50
ID_OK, COV_OK = 0.95, 0.50
NSAMP = [((500, 1000), 400), ((1000, 2000), 400), ((2000, 5000), 200)]
SEED = 20261201
CIG = re.compile(r"(\d+)([=XIDMSH])")


def ref_path(acc):
    p, rest = acc.split("_", 1)
    d = rest.split(".")[0]
    return os.path.join(REPS, p, d[0:3], d[3:6], d[6:9], f"{acc}_genomic.fna.gz")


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


def best_hits():
    """contig -> (ref, aif_ani) for single-window contigs recruited at >= 95% ANI"""
    best = {}
    with gzip.open(os.path.join(PD, "hits.tsv.gz"), "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6 or f[0] == "contig":
                continue
            w = f[0].split("|")
            if len(w) != 4 or w[2] != "0":
                continue
            try:
                ani, af = float(f[3]), float(f[4])
            except ValueError:
                continue
            if af < AF_MIN or ani < ANI_SP:
                continue
            k = w[0] + "|" + w[1]
            if k not in best or ani > best[k][1]:
                best[k] = (f[1], ani)
    return best


def align(job):
    ref, items = job            # items: [(key, seq)]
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
                               capture_output=True, text=True, timeout=900)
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
        cols = m + mm
        if cols == 0:
            continue
        ident, cov = m / cols, (qe - qs) / ql
        sc = m
        if qn not in best or sc > best[qn][0]:
            best[qn] = (sc, ident, cov)
    return [(k, v[1], v[2]) for k, v in best.items()]


def main():
    meta = {}
    for r in csv.DictReader(open(os.path.join(PD, "contigs.tsv")), delimiter="\t"):
        meta[r["sample"] + "|" + r["contig"]] = (r["habitat"], int(r["length"]), int(r["binned"]))
    best = best_hits()
    print(f"recruited single-window contigs: {len(best):,}", flush=True)
    rng = random.Random(SEED)
    picked = {}
    for (lo, hi), n in NSAMP:
        pool = [k for k in best if lo <= meta.get(k, (0, 0, 0))[1] < hi]
        rng.shuffle(pool)
        for k in pool[:n]:
            picked[k] = (lo, hi)
        print(f"  {lo}-{hi}: pool {len(pool):,} -> sampled {min(n, len(pool))}", flush=True)
    need = collections.defaultdict(set)
    for k in picked:
        need[k.split("|")[0]].add(k.split("|", 1)[1])
    seqs = {}
    for s, cids in need.items():
        for cid, seq in read_fa(os.path.join(RAW, s, "assembly.fa.gz")):
            if cid in cids:
                seqs[s + "|" + cid] = seq
        print(f"  read {s}: {sum(1 for k in seqs if k.startswith(s + '|')):,} contigs", flush=True)
    jobs = collections.defaultdict(list)
    for k in picked:
        if k in seqs:
            jobs[best[k][0]].append((k, seqs[k]))
    print(f"aligning {sum(len(v) for v in jobs.values()):,} contigs over {len(jobs):,} references", flush=True)
    res = {}
    with ProcessPoolExecutor(max_workers=8) as ex:
        for out in ex.map(align, list(jobs.items()), chunksize=4):
            for k, ident, cov in out:
                res[k] = (ident, cov)
    agg = collections.defaultdict(collections.Counter)
    dif = collections.defaultdict(list)
    for k, (lo, hi) in picked.items():
        if k not in seqs:
            continue
        lb = f"{lo}-{hi}"
        agg[lb]["n"] += 1
        if k in res:
            ident, cov = res[k]
            agg[lb]["aligned"] += 1
            if ident >= ID_OK and cov >= COV_OK:
                agg[lb]["conf"] += 1
            dif[lb].append(best[k][1] - ident)
    print(f"\n=== alignment confirmation of recruitments (>= {ID_OK:.0%} id over >= {COV_OK:.0%} of contig) ===")
    print(f"{'length':>12s} {'sampled':>8s} {'aligned':>8s} {'confirmed':>10s} {'precision':>10s} {'med aif-mm2 ANI':>16s}")
    tn = tc = 0
    for (lo, hi), _ in NSAMP:
        lb = f"{lo}-{hi}"
        c = agg.get(lb)
        if not c or not c["n"]:
            continue
        d = sorted(dif[lb])
        med = d[len(d) // 2] if d else float("nan")
        print(f"{lb:>12s} {c['n']:>8,d} {c['aligned']:>8,d} {c['conf']:>10,d} "
              f"{100 * c['conf'] / c['n']:>9.1f}% {100 * med:>15.2f} pp")
        tn += c["n"]
        tc += c["conf"]
    if tn:
        print(f"{'ALL':>12s} {tn:>8,d} {'':>8s} {tc:>10,d} {100 * tc / tn:>9.1f}%")


if __name__ == "__main__":
    main()
