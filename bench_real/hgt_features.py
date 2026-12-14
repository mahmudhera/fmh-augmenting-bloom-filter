#!/usr/bin/env python3
"""Pair-level feature analysis for the BacDive extension of the HGT atlas (branch bacdive-habitats).

The atlas measures one exposure: "same habitat". Mantel-Haenszel 2x2 is the one-exposure special case of a
conditional logistic regression on pairs, stratified by the rank of the pair's lowest common taxon. BacDive
supplies further strain attributes, so the same estimator extends to them, and to a joint model in which each
coefficient is an adjusted log odds ratio.

The pair universe is never materialised. Every exposure here is a *match indicator derived from a categorical
attribute*, so pairs collapse into a contingency table over (stratum x attribute-combination of A x
attribute-combination of B). Totals come from counting genomes per (taxon-at-rank, combination) and taking outer
products, exactly:

    U_r[a,b] = pairs whose two genomes share a taxon at rank r, one of combination a and one of combination b
    P[d]     = U_r - U_{r+1}        pairs whose LOWEST common taxon is at rank r (d = 5 - r)

Exchanging pairs are read from the atlas pair table directly, since there are only tens of thousands of them.
Everything downstream - marginal odds ratios, the joint fit, the bootstrap - reads that table, so the cost does
not grow with the number of genomes squared.

Confidence intervals come from a bootstrap over GENOMES, as in hgt_ecology.py: pairs share genomes, so
pair-level intervals would be several times too narrow.

Stages:
  table     build the genome x attribute table           results_hgt/bacdive/attrs.tsv
  marginal  one odds ratio per feature                    results_hgt/bacdive/marginal.json
  joint     adjusted odds ratios, one model               results_hgt/bacdive/joint.json

Usage: /usr/bin/python3 -I bench_real/hgt_features.py <stage> [--boot N]
"""
import collections
import csv
import gzip
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HD = os.path.join(ROOT, "data", "hgt")
RES = os.path.join(ROOT, "results_hgt", "bacdive")
TAG = "all_flankcontig_reciprocal"
SET = "all"
HABS = ["gut", "host_other", "food", "engineered", "marine", "plant", "extreme", "subsurface", "freshwater",
        "soil", "sediment"]
DIST = ["same genus", "same family", "same order", "same class", "same phylum", "same domain",
        "different domain"]
NBOOT = 200
SEED = 20261214

# feature -> (column in attrs.tsv, allowed values). "" always means missing.
FEATURES = {
    "habitat": ("habitat", HABS),
    "oxygen": ("oxygen", ["aerobe", "anaerobe", "facultative", "microaerophile"]),
    "temp_class": ("temp_class", ["psychro", "meso", "thermo", "hyperthermo"]),
    "gram": ("gram", ["positive", "negative", "variable"]),
    "motility": ("motility", ["yes", "no"]),
    "spore": ("spore", ["yes", "no"]),
    "biosafety": ("biosafety", ["1", "2", "3"]),
    "gc_bin": ("gc_bin", ["<35", "35-40", "40-45", "45-50", "50-55", "55-60", "60-65", ">=65"]),
}


def gc_bin(x):
    try:
        g = float(x)
    except Exception:
        return ""
    for lo, name in ((35, "<35"), (40, "35-40"), (45, "40-45"), (50, "45-50"), (55, "50-55"), (60, "55-60"),
                     (65, "60-65")):
        if g < lo:
            return name
    return ">=65"


# ------------------------------------------------------------------ table

def table():
    """One row per atlas isolate representative: taxonomy, habitat (union labels), BacDive attributes."""
    t0 = time.time()
    members = {l.split("\t")[0] for l in open(os.path.join(HD, SET, "contigs.tsv"))}
    gpath = os.path.join(HD, "genomes_union.tsv")
    if not os.path.exists(gpath):
        sys.exit(f"missing {gpath}: run hgt_bacdive.py labels first")
    G = {r["accession"]: r for r in csv.DictReader(open(gpath), delimiter="\t")}
    Gn = {r["accession"]: r for r in csv.DictReader(open(os.path.join(HD, "genomes.tsv")), delimiter="\t")}

    bd = {}
    with open(os.path.join(RES, "link.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            bd[r["accession"]] = r

    gc = {}
    for f in ("bac120_metadata.tsv.gz", "ar53_metadata.tsv.gz"):
        with gzip.open(os.path.join(ROOT, "data", "gtdb", f), "rt") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for r in rd:
                if r.get("gtdb_representative") in ("t", "True", "TRUE"):
                    a = r["accession"][3:] if r["accession"][:3] in ("GB_", "RS_") else r["accession"]
                    gc[a] = r.get("gc_percentage", "")

    cols = ["accession", "taxonomy", "habitat", "habitat_ncbi", "linked", "key", "oxygen", "temp_class",
            "gram", "motility", "spore", "biosafety", "gc", "gc_bin"]
    n = 0
    os.makedirs(RES, exist_ok=True)
    with open(os.path.join(RES, "attrs.tsv"), "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for a in sorted(members):
            g = G.get(a)
            if g is None or g["category"] != "isolate":
                continue
            b = bd.get(a, {})
            row = {
                "accession": a, "taxonomy": g["taxonomy"], "habitat": g["habitat"],
                "habitat_ncbi": Gn.get(a, {}).get("habitat", ""),
                "linked": "1" if a in bd else "0", "key": b.get("key", ""),
                "oxygen": b.get("oxygen", ""), "temp_class": b.get("temp_class", ""),
                "gram": b.get("gram", ""), "motility": b.get("motility", ""),
                "spore": b.get("spore", ""), "biosafety": b.get("biosafety", ""),
                "gc": gc.get(a, ""), "gc_bin": gc_bin(gc.get(a, "")),
            }
            fo.write("\t".join(str(row[c]) for c in cols) + "\n")
            n += 1
    print(f"table: {n:,} isolate representatives -> {os.path.join(RES, 'attrs.tsv')} "
          f"in {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ core

def load(features, require_habitat=True):
    """Rows restricted to complete cases over `features`. Returns (accs, tax codes, combo codes, levels)."""
    rows = [r for r in csv.DictReader(open(os.path.join(RES, "attrs.tsv")), delimiter="\t")]
    keep = []
    for r in rows:
        if require_habitat and r["habitat"] not in HABS:
            continue
        ok = True
        for f in features:
            col, vals = FEATURES[f]
            if r[col] not in vals:
                ok = False
                break
        if ok:
            keep.append(r)
    accs = [r["accession"] for r in keep]
    tax = [[x[3:] for x in r["taxonomy"].split(";")] for r in keep]
    n = len(keep)
    T = np.zeros((6, n), dtype=np.int64)
    for rank in range(6):
        ids = {}
        T[rank] = [ids.setdefault(tuple(t[:rank + 1]), len(ids)) for t in tax]
    # compact code per attribute combination
    levels, codes = {}, []
    for r in keep:
        key = tuple(r[FEATURES[f][0]] for f in features)
        codes.append(levels.setdefault(key, len(levels)))
    return accs, T, np.array(codes, dtype=np.int64), levels, keep


def unordered(F, sq):
    """Ordered within-group outer product F, and per-combination sums of w^2, -> unordered pairs, no self pairs.

    Same convention as the bootstrap in hgt_ecology.py: sum_{i != j} w_i w_j / 2 = ((sum w)^2 - sum w^2) / 2.
    """
    U = F.copy().astype(np.float64)
    d = np.diag_indices_from(U)
    U[d] = (U[d] - sq) / 2.0
    return U


def contingency(T, codes, K, weights=None):
    """P[d][a,b]: unordered pairs whose lowest common taxon is at distance d, by combination pair."""
    n = len(codes)
    w = np.ones(n) if weights is None else weights.astype(np.float64)
    nk = np.bincount(codes, weights=w, minlength=K)
    sq = np.bincount(codes, weights=w * w, minlength=K)
    Us = []
    for rank in range(6):
        F = np.zeros((K, K), dtype=np.float64)
        order = np.argsort(T[rank], kind="stable")
        tsorted = T[rank][order]
        bounds = np.flatnonzero(np.r_[True, tsorted[1:] != tsorted[:-1], True])
        for s, e in zip(bounds[:-1], bounds[1:]):
            idx = order[s:e]
            c = np.bincount(codes[idx], weights=w[idx], minlength=K)
            nz = np.flatnonzero(c)
            if len(nz):
                F[np.ix_(nz, nz)] += np.outer(c[nz], c[nz])
        Us.append(unordered(F, sq))
    Uall = unordered(np.outer(nk, nk), sq)
    P = [None] * 7
    P[0] = Us[5]
    for d in range(1, 6):
        P[d] = Us[5 - d] - Us[6 - d]
    P[6] = Uall - Us[0]
    return P


def exchanging_pairs(accs, T):
    """The atlas's exchanging pairs restricted to the universe, as (i, j, distance)."""
    idx = {a: i for i, a in enumerate(accs)}
    seen = set()
    path = os.path.join(ROOT, "results_hgt", TAG, "pairs.tsv.gz")
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            i, j = idx.get(r["query"]), idx.get(r["partner"])
            if i is None or j is None or i == j:
                continue
            seen.add((min(i, j), max(i, j)))
    out = []
    for i, j in seen:
        d = 6
        for rank in range(5, -1, -1):
            if T[rank][i] == T[rank][j]:
                d = 5 - rank
                break
        out.append((i, j, d))
    return out


def exch_matrix(ex, codes, K, weights=None):
    """E[d][a,b] from the exchanging-pair list; a bootstrap pair contributes w_i * w_j."""
    E = [np.zeros((K, K), dtype=np.float64) for _ in range(7)]
    if not ex:
        return E
    I = np.array([e[0] for e in ex]); J = np.array([e[1] for e in ex]); D = np.array([e[2] for e in ex])
    w = np.ones(len(codes)) if weights is None else weights.astype(np.float64)
    val = w[I] * w[J]
    A = codes[I]; B = codes[J]
    lo = np.minimum(A, B); hi = np.maximum(A, B)
    for d in range(7):
        m = D == d
        if m.any():
            np.add.at(E[d], (lo[m], hi[m]), val[m])
    return E


def collapse(P, E, same_mask):
    """Aggregate the (a,b) cells into a 2x2 per stratum: exposure = same_mask[a,b]. Upper triangle only."""
    up = np.triu(np.ones_like(same_mask, dtype=bool))
    sm = same_mask & up
    dm = (~same_mask) & up
    out = []
    for d in range(7):
        pe = float(P[d][sm].sum())
        ee = float(E[d][sm].sum())
        pu = float(P[d][dm].sum())
        eu = float(E[d][dm].sum())
        out.append((ee, pe - ee, eu, pu - eu))
    return out


def mh(tabs, lo=1, hi=7):
    """Mantel-Haenszel odds ratio over strata [lo, hi)."""
    num = den = 0.0
    for d in range(lo, hi):
        a, b, c, dd = tabs[d]
        n = a + b + c + dd
        if n <= 0:
            continue
        num += a * dd / n
        den += b * c / n
    return num / den if den > 0 else float("nan")


def same_matrix(levels, features, which):
    """Boolean K x K: do combinations a and b agree on feature `which`?"""
    K = len(levels)
    pos = features.index(which)
    vals = [None] * K
    for key, k in levels.items():
        vals[k] = key[pos]
    M = np.zeros((K, K), dtype=bool)
    for a in range(K):
        for b in range(K):
            M[a, b] = vals[a] == vals[b]
    return M


def ci(vals, lo=2.5, hi=97.5):
    v = np.array([x for x in vals if x == x and np.isfinite(x)])
    if len(v) < 10:
        return [None, None]
    return [float(np.percentile(v, lo)), float(np.percentile(v, hi))]


# ------------------------------------------------------------------ marginal

def marginal(nboot=NBOOT):
    """One Mantel-Haenszel odds ratio per feature: same value vs different, at fixed taxonomic distance."""
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    out = {}
    for feat in FEATURES:
        accs, T, codes, levels, rows = load([feat], require_habitat=False)
        K = len(levels)
        if len(accs) < 200:
            out[feat] = {"genomes": len(accs), "skipped": "fewer than 200 genomes"}
            print(f"  {feat:11s} skipped ({len(accs)} genomes)", flush=True)
            continue
        ex = exchanging_pairs(accs, T)
        sm = same_matrix(levels, [feat], feat)
        P = contingency(T, codes, K)
        E = exch_matrix(ex, codes, K)
        tabs = collapse(P, E, sm)
        res = {
            "genomes": len(accs),
            "exchanging_pairs": len(ex),
            "levels": {str(k[0]): int((codes == v).sum()) for k, v in sorted(levels.items(), key=lambda x: x[1])},
            "mh_cross_genus": mh(tabs, 1, 7),
            "mh_cross_family": mh(tabs, 2, 7),
            "mh_same_genus": mh(tabs, 0, 1),
            "strata": {},
        }
        for d in range(7):
            a, b, c, dd = tabs[d]
            rs = a / (a + b) if a + b else float("nan")
            rd = c / (c + dd) if c + dd else float("nan")
            res["strata"][DIST[d]] = {"same_pairs": a + b, "same_exchanging": a,
                                      "diff_pairs": c + dd, "diff_exchanging": c,
                                      "rate_same": rs, "rate_diff": rd,
                                      "ratio": (rs / rd) if rd and rd == rd and rd > 0 else float("nan")}
        bo = collections.defaultdict(list)
        n = len(accs)
        for _ in range(nboot):
            w = np.bincount(rng.integers(0, n, n), minlength=n).astype(np.float64)
            tb = collapse(contingency(T, codes, K, w), exch_matrix(ex, codes, K, w), sm)
            bo["cross_genus"].append(mh(tb, 1, 7))
            bo["cross_family"].append(mh(tb, 2, 7))
            for d in range(7):
                a, b, c, dd = tb[d]
                rs = a / (a + b) if a + b else float("nan")
                rd = c / (c + dd) if c + dd else float("nan")
                bo[f"r{d}"].append((rs / rd) if rd and rd == rd and rd > 0 else float("nan"))
        res["mh_ci"] = {k: ci(bo[k]) for k in ("cross_genus", "cross_family")}
        for d in range(7):
            res["strata"][DIST[d]]["ratio_ci"] = ci(bo[f"r{d}"])
        out[feat] = res
        print(f"  {feat:11s} n={len(accs):6,d}  K={K:3d}  MH cross-genus "
              f"{res['mh_cross_genus']:.2f} {res['mh_ci']['cross_genus']}", flush=True)
    json.dump(out, open(os.path.join(RES, "marginal.json"), "w"), indent=1, default=float)
    print(f"marginal: {time.time() - t0:.0f} s -> {os.path.join(RES, 'marginal.json')}", flush=True)


# ------------------------------------------------------------------ joint

def irls(X, y, n, iters=40, ridge=1e-6):
    """Binomial logistic regression on aggregated cells: y successes out of n trials."""
    beta = np.zeros(X.shape[1])
    for _ in range(iters):
        eta = X @ beta
        eta = np.clip(eta, -30, 30)
        p = 1.0 / (1.0 + np.exp(-eta))
        W = n * p * (1 - p)
        W = np.maximum(W, 1e-12)
        z = eta + (y - n * p) / W
        A = X.T @ (X * W[:, None]) + ridge * np.eye(X.shape[1])
        b = X.T @ (W * z)
        try:
            new = np.linalg.solve(A, b)
        except np.linalg.LinAlgError:
            return beta, False
        if np.max(np.abs(new - beta)) < 1e-8:
            return new, True
        beta = new
    return beta, True


def design(P, E, levels, features, cat_feats, gc_feat=None):
    """Cell-level design matrix: stratum dummies (d = 1..6) + one match indicator per categorical feature."""
    K = len(levels)
    vals = [None] * K
    for key, k in levels.items():
        vals[k] = key
    masks = {f: same_matrix(levels, features, f) for f in cat_feats}
    gcd = None
    if gc_feat:
        order = {v: i for i, v in enumerate(FEATURES[gc_feat][1])}
        pos = features.index(gc_feat)
        gi = np.array([order.get(vals[k][pos], 0) for k in range(K)], dtype=np.float64)
        gcd = np.abs(gi[:, None] - gi[None, :])
    up = np.triu(np.ones((K, K), dtype=bool))
    rows, ys, ns = [], [], []
    for d in range(1, 7):
        m = up & (P[d] > 0)
        if not m.any():
            continue
        ii, jj = np.nonzero(m)
        nn = P[d][ii, jj]
        yy = E[d][ii, jj]
        blk = [np.zeros((len(ii), 6)) for _ in range(1)][0]
        blk[:, d - 1] = 1.0
        cols = [blk] + [masks[f][ii, jj].astype(np.float64)[:, None] for f in cat_feats]
        if gcd is not None:
            cols.append(gcd[ii, jj][:, None])
        rows.append(np.hstack(cols))
        ys.append(yy)
        ns.append(nn)
    X = np.vstack(rows)
    return X, np.concatenate(ys), np.concatenate(ns)


def joint(nboot=60, feats=None, gc=True):
    """Adjusted odds ratios: every feature in one conditional model, stratum fixed effects."""
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    cat = feats or ["habitat", "oxygen", "temp_class", "gram"]
    allf = cat + (["gc_bin"] if gc else [])
    accs, T, codes, levels, rows = load(allf, require_habitat=True)
    K = len(levels)
    print(f"joint: {len(accs):,} complete-case genomes, {K} observed attribute combinations", flush=True)
    if len(accs) < 500:
        json.dump({"skipped": "fewer than 500 complete cases", "genomes": len(accs)},
                  open(os.path.join(RES, "joint.json"), "w"), indent=1)
        return
    ex = exchanging_pairs(accs, T)
    P = contingency(T, codes, K)
    E = exch_matrix(ex, codes, K)
    X, y, n = design(P, E, levels, allf, cat, "gc_bin" if gc else None)
    beta, ok = irls(X, y, n)
    names = [f"stratum:{DIST[d]}" for d in range(1, 7)] + [f"same:{f}" for f in cat] + (["abs_gc_bin_diff"] if gc else [])
    print(f"  cells {X.shape[0]:,}  params {X.shape[1]}  converged={ok}  exchanging pairs {len(ex):,}", flush=True)

    bb = []
    nn = len(accs)
    for b in range(nboot):
        w = np.bincount(rng.integers(0, nn, nn), minlength=nn).astype(np.float64)
        Pb = contingency(T, codes, K, w)
        Eb = exch_matrix(ex, codes, K, w)
        Xb, yb, nb = design(Pb, Eb, levels, allf, cat, "gc_bin" if gc else None)
        bt, okb = irls(Xb, yb, nb)
        if okb:
            bb.append(bt)
        if (b + 1) % 10 == 0:
            print(f"  bootstrap {b + 1}/{nboot}  {time.time() - t0:.0f} s", flush=True)
    bb = np.array(bb) if bb else np.zeros((0, len(beta)))

    out = {"genomes": len(accs), "combinations": K, "cells": int(X.shape[0]),
           "exchanging_pairs": len(ex), "features": allf, "converged": bool(ok),
           "bootstrap_replicates": int(len(bb)), "terms": {}}
    for i, nm in enumerate(names):
        col = bb[:, i] if len(bb) else np.array([])
        out["terms"][nm] = {"log_odds": float(beta[i]), "odds_ratio": float(np.exp(beta[i])),
                            "ci": [float(np.exp(x)) if x is not None else None for x in ci(col)]
                            if len(col) else [None, None]}
    json.dump(out, open(os.path.join(RES, "joint.json"), "w"), indent=1, default=float)
    for nm in names:
        if nm.startswith("stratum:"):
            continue
        t = out["terms"][nm]
        print(f"  {nm:22s} OR {t['odds_ratio']:6.3f}  CI {t['ci']}", flush=True)
    print(f"joint: {time.time() - t0:.0f} s -> {os.path.join(RES, 'joint.json')}", flush=True)


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "table"
    nb = int(sys.argv[sys.argv.index("--boot") + 1]) if "--boot" in sys.argv else None
    if stage == "table":
        table()
    elif stage == "marginal":
        marginal(nb or NBOOT)
    elif stage == "joint":
        joint(nb or 60)
    else:
        sys.exit(f"unknown stage {stage}")
