#!/usr/bin/env python3
"""Screen-threshold sweep from a single full-candidate confirm run.

confirm 0.0 aligned every candidate aif returned, so the result for any screen threshold t is just the
subset whose candidate ANI >= t - no re-running. Scored against the BLAST truth two ways:

  truth as published  - a single megablast HSP >= 500 bp at >= 99% over the whole 5 kb window
  truth, adjudicated  - plus the calls whose own >= 99% block BLAST confirms when handed the block alone
                        (megablast extends a high-identity core into diverged flanks and reports one long
                        HSP below 99%, or below the 95% reporting floor, so the core is never emitted)
"""
import collections
import json
import os
import sys

ROOT = "/usr1/mrahmanh/fmh-and-bloom-filter"
sys.path.insert(0, os.path.join(ROOT, "bench_real"))
from hgt_analyze import lca_class                              # noqa: E402
from hgt_twostage import genomes, truth_set, TD, BP_MIN        # noqa: E402

G = genomes()
for g in G.values():
    g["tax"] = [x[3:] for x in g["taxonomy"].split(";")]
T, U = truth_set(G)
xg = lambda S: {k for k in S if lca_class(G[k[0].split("|")[0]]["tax"], G[k[1]]["tax"]) >= 1}
XT = xg(T)

# candidate ANI per (window, partner)
ani = {}
for line in open(os.path.join(TD, "raw_n512.tsv")):
    w, ref, a, af = line.rstrip("\n").split("\t")
    if w.split("|")[0] == ref:
        continue
    if float(af) * int(w.split("|")[3]) >= BP_MIN:
        k = (w.rsplit("|", 1)[0], ref)
        ani[k] = max(ani.get(k, 0.0), float(a))

conf = {}
for line in open(os.path.join(TD, "conf_0.0.tsv")):
    g = line.rstrip("\n").split("\t")
    k = (g[0].rsplit("|", 1)[0], g[1])
    u, b = int(g[2]), int(g[3]) if len(g) > 3 else 0
    if k not in conf or b > conf[k][1]:
        conf[k] = (u, b)
tm = json.load(open(os.path.join(TD, "conf_0.0.time")))

# genomes needing alignment at each threshold -> interpolated cost from the two measured runs
gper = collections.defaultdict(set)
for (w, ref), a in ani.items():
    gper[ref].add(a)
gmax = {ref: max(v) for ref, v in gper.items()}
t95 = json.load(open(os.path.join(TD, "conf_0.95.time")))
screen_s = next(float(t) for t in open(os.path.join(TD, "raw_n512.tsv.time")).read().split()
                if t.replace(".", "", 1).isdigit())

ADJ = set()
for line in open(os.path.join(ROOT, "results_hgt", "twostage_adjudicate.tsv")).readlines()[1:]:
    f = line.rstrip("\n").split("\t")
    if f[8] == "BLAST confirms the block":
        ADJ.add((f[0], f[1]))
XTA = XT | xg(ADJ)


def sc(S, truth):
    S = {k for k in S if k[1] in U}
    xs, xb = xg(S), xg(S) & truth
    return len(S), len(xb) / len(truth), len(xb) / max(1, len(xs))


print(f"BLAST truth: {len(T)} windows, {len(XT)} cross-genus "
      f"(+{len(xg(ADJ) - XT)} adjudicated = {len(XTA)})\n")
print(f"{'screen ANI':>10s} {'genomes':>8s} {'calls':>7s} | {'recall':>7s} {'prec':>7s} |"
      f" {'recall':>7s} {'prec':>7s} | {'seconds':>8s}")
print(f"{'':10s} {'':8s} {'':7s} | {'  -- truth as published --':>15s} |"
      f" {' -- adjudicated --':>15s} |")
out = []
for t in (0.99, 0.97, 0.95, 0.93, 0.90, 0.88, 0.0):
    S = {k for k, (u, b) in conf.items() if b >= 500 and ani.get(k, 0.0) >= t}
    ng = sum(1 for ref, a in gmax.items() if a >= t)
    secs = screen_s + tm["confirm_s"] * ng / tm["genomes"]
    c, r1, p1 = sc(S, XT)
    _, r2, p2 = sc(S, XTA)
    print(f"{t:10.2f} {ng:8,} {c:7,} | {100 * r1:6.1f}% {100 * p1:6.1f}% |"
          f" {100 * r2:6.1f}% {100 * p2:6.1f}% | {secs:8.0f}")
    out.append(dict(screen_ani=t, genomes=ng, calls=c, recall_cross_genus=r1, precision_cross_genus=p1,
                    recall_adjudicated=r2, precision_adjudicated=p2, seconds=secs))
print(f"\nLexicMap (top 128 genomes, whole GTDB):  626 calls, 70.9% recall, 98.2% precision, 4,436 s")
json.dump({"truth_cross_genus": len(XT), "truth_cross_genus_adjudicated": len(XTA),
           "confirm_all": tm, "sweep": out},
          open(os.path.join(ROOT, "results_hgt", "twostage_sweep.json"), "w"), indent=1)
print("wrote results_hgt/twostage_sweep.json")
