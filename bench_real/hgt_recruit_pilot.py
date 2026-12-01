#!/usr/bin/env python3
"""Pilot: how much of a real metagenome assembly can be recruited to a GTDB reference, by contig length?

Binning discards short contigs by construction (MetaBAT2 min length 1.5-2.5 kb). In the 133 SPIRE assemblies
already on disk, the 1-2 kb band holds 8.12 Gbp - 29% of all assembled bases - and NONE of it is binned.
This pilot asks, on a few samples, what share of that discarded mass has a close GTDB relative that a search
index can find, split by contig length and by whether binning kept the contig.

Stages:
  prep    pick samples, emit contigs >= MINLEN as 5 kb windows -> pilot/q.fa, pilot/contigs.tsv
  search  aif db search -> pilot/hits.tsv.gz
  score   recruitment rate by length band x binned -> results_hgt/recruit_pilot.json

Usage: /usr/bin/python3 -I bench_real/hgt_recruit_pilot.py <stage>
"""
import collections
import csv
import gzip
import json
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SD = os.path.join(ROOT, "data", "hgt", "spire")
RAW = os.path.join(SD, "raw")
PD = os.path.join(SD, "pilot")
AIF = os.path.join(ROOT, "bin", "aif")
DB = os.path.join(ROOT, "data", "gtdb", "aif", "gtdb_0.88.aifd")
THREADS = 48

W = 5000            # window length, as the atlas
MINLEN = 500        # shortest contig kept (SPIRE assemblies go down to ~200 bp)
NSAMP = 1           # samples per habitat
HABS = ["gut", "soil", "marine", "engineered"]
ANI_SP = 0.95       # species-level recruitment
ANI_GN = 0.90       # a more distant relative
AF_MIN = 0.50       # at least half the window aligned
LB = [(500, 1000), (1000, 2000), (2000, 5000), (5000, 10000), (10000, 10 ** 12)]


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


def prep():
    os.makedirs(PD, exist_ok=True)
    S = samples()
    pick = []
    for h in HABS:
        got = 0
        for r in S:
            if r["habitat"] != h:
                continue
            if not os.path.exists(os.path.join(RAW, r["sample_name"], "fetch.done")):
                continue
            pick.append(r)
            got += 1
            if got >= NSAMP:
                break
    fo = open(os.path.join(PD, "q.fa"), "w")
    tab = open(os.path.join(PD, "contigs.tsv"), "w")
    tab.write("sample\thabitat\tcontig\tlength\tbinned\n")
    tot = collections.Counter()
    for r in pick:
        s, hab = r["sample_name"], r["habitat"]
        d = os.path.join(RAW, s)
        binned = set()
        bd = os.path.join(d, "bins")
        if os.path.isdir(bd):
            for f in sorted(os.listdir(bd)):
                if f.endswith(".fa.gz"):
                    binned.update(cid for cid, _ in read_fa(os.path.join(bd, f)))
        n = 0
        for cid, seq in read_fa(os.path.join(d, "assembly.fa.gz")):
            if len(seq) < MINLEN:
                continue
            b = int(cid in binned)
            tab.write(f"{s}\t{hab}\t{cid}\t{len(seq)}\t{b}\n")
            tot[(hab, b)] += len(seq)
            n += 1
            for st in range(0, len(seq), W):
                t = seq[st:st + W]
                if len(t) < MINLEN:
                    continue
                fo.write(f">{s}|{cid}|{st}|{len(t)}\n{t}\n")
        print(f"{s:28s} {hab:11s} contigs {n:7d}  binned {len(binned):6d}", flush=True)
    fo.close()
    tab.close()
    for h in HABS:
        print(f"{h:12s} binned {tot[(h, 1)] / 1e6:8.1f} Mbp   unbinned {tot[(h, 0)] / 1e6:8.1f} Mbp", flush=True)


def search():
    q = os.path.join(PD, "q.fa")
    out = os.path.join(PD, "hits.tsv.gz")
    t0 = time.time()
    subprocess.run(f"{AIF} db search {DB} {q} -t {THREADS} -n 8 --max-cand 128 | gzip -1 > {out}.tmp",
                   shell=True, check=True)
    os.replace(out + ".tmp", out)
    print(f"search done in {time.time() - t0:.0f} s", flush=True)


def score():
    meta = {}
    for r in csv.DictReader(open(os.path.join(PD, "contigs.tsv")), delimiter="\t"):
        meta[r["sample"] + "|" + r["contig"]] = (r["habitat"], int(r["length"]), int(r["binned"]))
    # best ANI seen for any window of a contig, among windows with enough aligned mass
    best = collections.defaultdict(float)
    with gzip.open(os.path.join(PD, "hits.tsv.gz"), "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6 or f[0].startswith("#"):
                continue
            try:
                ani, af = float(f[3]), float(f[4])
            except ValueError:
                continue
            w = f[0].split("|")
            if len(w) != 4:
                continue
            if af < AF_MIN:
                continue
            k = w[0] + "|" + w[1]
            if ani > best[k]:
                best[k] = ani
    agg = collections.defaultdict(lambda: collections.Counter())
    for k, (hab, ln, b) in meta.items():
        a = best.get(k, 0.0)
        cell = (lbin(ln), b)
        agg[cell]["n"] += 1
        agg[cell]["bp"] += ln
        if a >= ANI_SP:
            agg[cell]["n_sp"] += 1
            agg[cell]["bp_sp"] += ln
        if a >= ANI_GN:
            agg[cell]["n_gn"] += 1
            agg[cell]["bp_gn"] += ln
        hc = (hab, b)
        agg[hc]["n"] += 1
        agg[hc]["bp"] += ln
        if a >= ANI_SP:
            agg[hc]["n_sp"] += 1
            agg[hc]["bp_sp"] += ln
        if a >= ANI_GN:
            agg[hc]["n_gn"] += 1
            agg[hc]["bp_gn"] += ln
    print(f"\n=== recruitment to GTDB, by contig length (AF >= {AF_MIN}) ===")
    print(f"{'length':>10s} {'binned':>7s} {'contigs':>9s} {'Mbp':>9s} "
          f"{'>=95% ANI':>10s} {'bp rec.':>9s} {'>=90% ANI':>10s}")
    for a, b_ in LB:
        lb = f"{a}-{b_}" if b_ < 10 ** 12 else f">={a}"
        for b in (1, 0):
            c = agg.get((lb, b))
            if not c:
                continue
            print(f"{lb:>10s} {b:>7d} {c['n']:>9,d} {c['bp'] / 1e6:>9.1f} "
                  f"{100 * c['n_sp'] / c['n']:>9.1f}% {100 * c['bp_sp'] / c['bp']:>8.1f}% "
                  f"{100 * c['n_gn'] / c['n']:>9.1f}%")
    print(f"\n=== by habitat ===")
    print(f"{'habitat':>12s} {'binned':>7s} {'contigs':>9s} {'Mbp':>9s} {'>=95% ANI':>10s} {'bp rec.':>9s}")
    for h in HABS:
        for b in (1, 0):
            c = agg.get((h, b))
            if not c:
                continue
            print(f"{h:>12s} {b:>7d} {c['n']:>9,d} {c['bp'] / 1e6:>9.1f} "
                  f"{100 * c['n_sp'] / c['n']:>9.1f}% {100 * c['bp_sp'] / c['bp']:>8.1f}%")
    os.makedirs(os.path.join(ROOT, "results_hgt"), exist_ok=True)
    out = {f"{k[0]}|{k[1]}": dict(v) for k, v in agg.items()}
    json.dump(out, open(os.path.join(ROOT, "results_hgt", "recruit_pilot.json"), "w"), indent=1)
    print("\nwrote results_hgt/recruit_pilot.json")


if __name__ == "__main__":
    {"prep": prep, "search": search, "score": score}[sys.argv[1]]()
