#!/usr/bin/env python3
"""What moves WHERE: the gene content of cross-genus shared blocks, by habitat of the exchanging pair.

The atlas says recent exchange is concentrated in host-associated and engineered habitats (Section 7.6). This asks
whether the DNA that moves there is also *different* DNA - the classes selection would favour in those habitats
(metal resistance, antimicrobial resistance, mobile elements) - against exchange between genomes of natural habitats.

No new sequence analysis. It re-reads the annotation `bench_real/hgt_annotate.py` already produced for TAG
(data/hgt/annot_TAG/proteins.faa and ko.tsv, 1.5 M genes on shared blocks and 1.5 M on background windows of the
same genomes) and re-keys it by habitat. The region ids are rebuilt by the same interval union as hgt_annotate.py
and must reproduce its region and gene counts exactly; the script asserts this against results_hgt/TAG/annotation.json.

Design
------
Unit: a predicted gene. Exposure: the gene sits on a cross-genus shared region (R) rather than on a random 5 kb
background window of the same genome (B). Outcome: its functional class, by the class rules of hgt_annotate.py,
unchanged - the same classification on both sides of every comparison (the C1 discipline).

A region is assigned to habitat h ("within-h exchange") when the genome carrying it has habitat h AND at least one
of its cross-genus partners on that region also has habitat h. Regions whose partners are all from other habitats
are counted separately (`cross-habitat`), never folded into h.

Statistics
----------
1. Per habitat, per class: a Mantel-Haenszel odds ratio with EACH GENOME ITS OWN STRATUM (class vs not) x (R vs B).
   Within a genome the background is that genome's own gene repertoire, so lineage, genome size and gene content
   are matched by construction. Confidence intervals by bootstrap over genomes (genes on one region are not
   independent); the MH numerator and denominator are sums over genome strata, so a bootstrap is a reweighting.

2. The habitat contrast (human-associated+engineered vs natural), lineage-matched, as a ratio of two MH odds
   ratios computed the same way on both sides:
       MH_R = MH over lineage strata of (class vs not) x (group A vs group B) among SHARED genes
       MH_B = the same among BACKGROUND genes
       interaction = MH_R / MH_B
   MH_B is the composition control made explicit: it is how much more of that class group A's genomes carry
   anywhere. The interaction is the excess on shared DNA only. Strata are GTDB families (genus as a sensitivity);
   a family contributes only if it holds genomes of both groups, so the contrast is within lineages that occur in
   both. P-value by permuting the group label among genomes within family strata.

Controls: pathogen/clinical exclusion (the lineages and sources of hgt_sampling.py), isolates and MAGs separately,
and the cross-habitat regions reported apart.

Groups are fixed in advance from the published habitat result (impact_plan.md step 1), not chosen here.

Usage: /usr/bin/python3 -I bench_real/hgt_gene_habitat.py TAG    (TAG e.g. all_flankcontig_reciprocal)
"""
import collections
import csv
import gzip
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hgt_annotate import CLASS_RULES, DORDER, classify, kegg  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HD = os.path.join(ROOT, "data", "hgt")

HABS = ["gut", "host_other", "food", "engineered", "marine", "plant", "extreme", "subsurface", "freshwater", "soil",
        "sediment"]
HUMAN = ["gut", "host_other", "food", "engineered"]          # host-associated and human-made
NATURAL = ["marine", "plant", "freshwater", "soil", "sediment"]  # the habitats step 1 found depleted
# "extreme" and "subsurface" are in neither group: they were not part of the published contrast.

# pathogen / clinical exclusion, verbatim from bench_real/hgt_sampling.py
PATH_ORDERS = {"o__Enterobacterales"}
PATH_FAMILIES = {"f__Moraxellaceae", "f__Pseudomonadaceae", "f__Staphylococcaceae", "f__Enterococcaceae",
                 "f__Streptococcaceae", "f__Campylobacteraceae", "f__Helicobacteraceae", "f__Neisseriaceae",
                 "f__Pasteurellaceae", "f__Mycobacteriaceae", "f__Peptostreptococcaceae", "f__Vibrionaceae",
                 "f__Listeriaceae"}
CLINICAL = re.compile(r"\b(blood|urine|sputum|wound|clinical|patient|hospital|abscess|bronch|trache|cerebrospinal|csf|"
                      r"pus|catheter|bacter[ae]mia|sepsis|septic|infection|pneumonia|swab|biopsy|aspirate|peritoneal|"
                      r"pleural|bile|clinic)\b", re.I)

CLASSES = [c for c, _, _ in CLASS_RULES] + ["other KEGG ortholog", "no KEGG ortholog"]
CIDX = {c: i for i, c in enumerate(CLASSES)}
NC = len(CLASSES)
MOBILE = ["transposase", "integrase/recombinase", "conjugation / T4SS", "phage"]
NBOOT, NPERM, SEED = 400, 1000, 20261202


# ----------------------------------------------------------------- inputs

def genomes():
    G = {}
    for r in csv.DictReader(open(os.path.join(HD, "genomes.tsv")), delimiter="\t"):
        t = r["taxonomy"].split(";")
        G[r["accession"]] = {"habitat": r["habitat"], "category": r["category"], "tax": t,
                             "pathogen": (t[3] in PATH_ORDERS or t[4] in PATH_FAMILIES
                                          or bool(CLINICAL.search(r["isolation_source"] or "")))}
    return G


def regions(tag, G):
    """region id -> (habitat of the carrying genome, set of partner habitats), by hgt_annotate.py's interval union."""
    iv = collections.defaultdict(list)
    path = os.path.join(ROOT, "results_hgt", tag, "blocks.tsv.gz")
    for b in csv.DictReader(gzip.open(path, "rt"), delimiter="\t"):
        if b["distance"] == "same genus":
            continue
        iv[(b["query"], int(b["contig"]))].append((int(b["start"]), int(b["end"]), DORDER.index(b["distance"]),
                                                   float(b["max_ani"]), G[b["partner"]]["habitat"]))
    out = {}
    for (acc, ci), lst in sorted(iv.items()):
        lst.sort()
        cur = hs = None
        for s, e, d, a, ph in lst:
            if cur and s <= cur[1]:
                cur[1] = max(cur[1], e)
                cur[2] = max(cur[2], d)
                cur[3] = max(cur[3], a)
                hs.add(ph)
            else:
                if cur:
                    out[f"R|{acc}|{ci}|{cur[0]}|{cur[1]}|{cur[2]}|{cur[3]:.4f}"] = (G[acc]["habitat"], hs)
                cur, hs = [s, e, d, a], {ph}
        out[f"R|{acc}|{ci}|{cur[0]}|{cur[1]}|{cur[2]}|{cur[3]:.4f}"] = (G[acc]["habitat"], hs)
    return out


def gene_classes(tag):
    """gene id -> class, from the DIAMOND hits and protein headers already on disk."""
    wd = os.path.join(HD, "annot_" + tag)
    ko = {}
    for l in open(os.path.join(wd, "ko.tsv")):
        q, s = l.split("\t", 2)[:2]
        if q not in ko and "~" in s:
            ko[q] = s.split("~")[1]
    names, brite = kegg()
    cache = {None: CIDX["no KEGG ortholog"]}
    for f in open(os.path.join(wd, "proteins.faa")):
        if f[0] != ">":
            continue
        gid = f[1:].split(None, 1)[0]
        k = ko.get(gid)
        ci = cache.get(k)
        if ci is None:
            ci = cache[k] = CIDX[classify(k, names, brite)]
        yield gid, ci


# ----------------------------------------------------------------- counting

def tabulate(tag, G, REG):
    """per genome x class gene counts: within-habitat shared, cross-habitat shared, background."""
    acc_idx, accs = {}, []

    def gi(a):
        i = acc_idx.get(a)
        if i is None:
            i = acc_idx[a] = len(accs)
            accs.append(a)
        return i
    rows = {"within": collections.Counter(), "cross": collections.Counter(), "bg": collections.Counter()}
    nR = nB = 0
    for gid, ci in gene_classes(tag):
        reg = gid.rsplit("_", 1)[0]
        acc = reg.split("|", 2)[1]
        if reg[0] == "B":
            nB += 1
            rows["bg"][(gi(acc), ci)] += 1
        else:
            nR += 1
            qh, ph = REG[reg]
            rows["within" if qh in ph else "cross"][(gi(acc), ci)] += 1
    n = len(accs)
    A = {}
    for k, cnt in rows.items():
        M = np.zeros((n, NC), dtype=np.int64)
        for (g, c), v in cnt.items():
            M[g, c] = v
        A[k] = M
    return accs, A, nR, nB


# ----------------------------------------------------------------- Mantel-Haenszel

def mh_terms(X, Y):
    """per-stratum MH numerator/denominator for (class vs not) x (X vs Y), arrays (n_strata, NC)."""
    xt, yt = X.sum(1, keepdims=True), Y.sum(1, keepdims=True)
    a, b, c, d = X, xt - X, Y, yt - Y
    tot = (xt + yt).astype(float)
    tot[tot == 0] = np.inf
    return a * d / tot, b * c / tot


def mh_or(num, den, w=None):
    if w is None:
        s_n, s_d = num.sum(0), den.sum(0)
    else:
        s_n, s_d = w @ num, w @ den
    return np.where(s_d > 0, s_n / np.maximum(s_d, 1e-12), np.nan)


def boot_ci(num, den, rng, nboot=NBOOT):
    n = num.shape[0]
    out = np.empty((nboot, NC))
    for b in range(nboot):
        w = np.bincount(rng.integers(0, n, n), minlength=n).astype(float)
        out[b] = mh_or(num, den, w)
    lo, hi = np.nanpercentile(out, [2.5, 97.5], axis=0)
    return lo, hi


class Strata:
    """genomes sorted by lineage stratum, so a weighted stratum sum is one np.add.reduceat."""

    def __init__(self, strat, mats):
        self.order = np.argsort(strat, kind="stable")
        s = strat[self.order]
        self.starts = np.concatenate(([0], np.flatnonzero(np.diff(s)) + 1))
        self.mats = {k: v[self.order].astype(float) for k, v in mats.items()}

    def sums(self, kind, w):
        return np.add.reduceat(self.mats[kind] * w[self.order][:, None], self.starts, axis=0)


def group_mh(S, kind, wa, wb):
    """MH over lineage strata of (class vs not) x (group A vs group B) on one gene set."""
    X, Y = S.sums(kind, wa), S.sums(kind, wb)
    keep = (X.sum(1) > 0) & (Y.sum(1) > 0)      # families holding genomes of both groups, with genes on both sides
    num, den = mh_terms(X[keep], Y[keep])
    return mh_or(num, den), int(keep.sum())


# ----------------------------------------------------------------- analysis

def per_habitat(A, hab, rng, kind="within"):
    res = {}
    for h in HABS:
        sel = hab == h
        if sel.sum() < 20:
            continue
        R, B = A[kind][sel], A["bg"][sel]
        keep = R.sum(1) > 0                      # genomes contributing shared genes of this kind
        R, B = R[keep], B[keep]
        if len(R) < 20:
            continue
        num, den = mh_terms(R, B)
        orr = mh_or(num, den)
        lo, hi = boot_ci(num, den, rng)
        rs, bs = R.sum(0), B.sum(0)
        res[h] = {"genomes": int(len(R)), "genes_shared": int(rs.sum()), "genes_background": int(bs.sum()),
                  "classes": {c: {"shared": int(rs[i]), "shared_share": float(rs[i] / max(rs.sum(), 1)),
                                  "background": int(bs[i]), "background_share": float(bs[i] / max(bs.sum(), 1)),
                                  "mh_or": float(orr[i]), "ci": [float(lo[i]), float(hi[i])]}
                              for i, c in enumerate(CLASSES)}}
    return res


def contrast(A, hab, strat, rng, label, rank_name, ga=None, gb=None):
    """lineage-matched ratio of odds ratios: enrichment in group A over enrichment in group B."""
    ga, gb = ga or HUMAN, gb or NATURAL
    hasR = A["within"].sum(1) > 0
    inA = np.isin(hab, ga) & hasR
    inB = np.isin(hab, gb) & hasR
    S = Strata(strat, A)
    n = len(hab)
    wa0, wb0 = inA.astype(float), inB.astype(float)

    def inter(wa, wb):
        return group_mh(S, "within", wa, wb)[0] / group_mh(S, "bg", wa, wb)[0]
    orR, nsR = group_mh(S, "within", wa0, wb0)
    orB, nsB = group_mh(S, "bg", wa0, wb0)
    obs_inter = orR / orB
    # bootstrap over genomes: resampling with replacement is a reweighting of the stratum sums
    idxA, idxB = np.where(inA)[0], np.where(inB)[0]
    bootv = np.empty((NBOOT, NC))
    for b in range(NBOOT):
        wa = np.bincount(idxA[rng.integers(0, len(idxA), len(idxA))], minlength=n).astype(float)
        wb = np.bincount(idxB[rng.integers(0, len(idxB), len(idxB))], minlength=n).astype(float)
        bootv[b] = inter(wa, wb)
    lo, hi = np.nanpercentile(bootv, [2.5, 97.5], axis=0)
    # permutation of the group label among genomes of the same lineage stratum
    both = np.where(inA | inB)[0]
    glab = inA[both]
    sid = strat[both]
    order = np.argsort(sid, kind="stable")
    blocks = [bl for bl in np.split(order, np.flatnonzero(np.diff(sid[order])) + 1) if len(bl) > 1]
    obs = np.abs(np.log(obs_inter))
    pm = np.zeros(NC)
    for _ in range(NPERM):
        g = glab.copy()
        for bl in blocks:
            g[bl] = rng.permutation(g[bl])
        wa = np.zeros(n)
        wb = np.zeros(n)
        wa[both[g]] = 1.0
        wb[both[~g]] = 1.0
        v = inter(wa, wb)
        pm += np.abs(np.log(v)) >= obs - 1e-12
    p = (pm + 1) / (NPERM + 1)
    return {"stratum": rank_name, "label": label, "group_a": list(ga), "group_b": list(gb),
            "strata_shared": nsR, "strata_background": nsB,
            "genomes_human": int(inA.sum()), "genomes_natural": int(inB.sum()),
            "genes_human": int(A["within"][inA].sum()), "genes_natural": int(A["within"][inB].sum()),
            "classes": {c: {"or_shared": float(orR[i]), "or_background": float(orB[i]),
                            "interaction": float(obs_inter[i]), "ci": [float(lo[i]), float(hi[i])],
                            "p_perm": float(p[i])}
                        for i, c in enumerate(CLASSES)}}


def fdr(groups):
    """Benjamini-Hochberg over a family of class dicts; writes q_bh beside each p_perm.

    The permutation p-value cannot fall below 1/(NPERM+1), so q values at that floor are upper bounds.
    """
    cells = [d for g in groups for d in g.values()]
    order = sorted(range(len(cells)), key=lambda i: cells[i]["p_perm"])
    m, prev = len(cells), 1.0
    for rank in range(m - 1, -1, -1):
        i = order[rank]
        prev = min(prev, cells[i]["p_perm"] * m / (rank + 1), 1.0)
        cells[i]["q_bh"] = prev


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else "all_flankcontig_reciprocal"
    res_dir = os.path.join(ROOT, "results_hgt", tag)
    G = genomes()
    REG = regions(tag, G)
    ann = json.load(open(os.path.join(res_dir, "annotation.json")))
    assert len(REG) == ann["regions"], (len(REG), ann["regions"])
    cache = os.path.join(HD, "annot_" + tag, "gene_habitat_counts.npz")
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=False)
        accs = [str(a) for a in z["accs"]]
        A = {k: z[k] for k in ("within", "cross", "bg")}
        nR, nB = int(A["within"].sum() + A["cross"].sum()), int(A["bg"].sum())
    else:
        accs, A, nR, nB = tabulate(tag, G, REG)
        np.savez(cache, accs=np.array(accs), **A)
    assert nR == ann["genes_shared"] and nB == ann["genes_background"], (nR, nB)
    print(f"reproduced hgt_annotate.py: {len(REG):,} regions, {nR:,} shared and {nB:,} background genes")

    hab = np.array([G[a]["habitat"] for a in accs])
    cat = np.array([G[a]["category"] for a in accs])
    pat = np.array([G[a]["pathogen"] for a in accs])
    fam = np.array([";".join(G[a]["tax"][:5]) for a in accs])
    gen = np.array([";".join(G[a]["tax"][:6]) for a in accs])
    fid = np.unique(fam, return_inverse=True)[1]
    gid = np.unique(gen, return_inverse=True)[1]
    rng = np.random.default_rng(SEED)

    out = {"tag": tag, "classes": CLASSES, "human_group": HUMAN, "natural_group": NATURAL,
           "regions": len(REG), "genes_shared": nR, "genes_background": nB,
           "genomes": len(accs), "n_boot": NBOOT, "n_perm": NPERM, "seed": SEED,
           "region_habitat": {h: {"within": int(sum(1 for v in REG.values() if v[0] == h and h in v[1])),
                                  "cross": int(sum(1 for v in REG.values() if v[0] == h and h not in v[1]))}
                              for h in HABS}}
    out["per_habitat"] = per_habitat(A, hab, rng)
    out["per_habitat_crosshabitat"] = per_habitat(A, hab, rng, kind="cross")
    out["contrast"] = {"family": contrast(A, hab, fid, rng, "all genomes", "GTDB family"),
                       "genus": contrast(A, hab, gid, rng, "all genomes", "GTDB genus")}
    # each habitat against every other labelled habitat, same scoring on both sides
    out["contrast_per_habitat"] = {}
    for h in HABS:
        if h not in out["per_habitat"]:
            continue
        other = [x for x in HABS if x != h]
        c = contrast(A, hab, fid, rng, f"{h} vs other habitats", "GTDB family", ga=[h], gb=other)
        if c["strata_shared"] >= 5:
            out["contrast_per_habitat"][h] = c
    for name, keep in (("no_pathogens", ~pat), ("isolates", cat == "isolate"), ("mags", cat != "isolate")):
        sub = {k: v[keep] for k, v in A.items()}
        out["contrast"][name] = contrast(sub, hab[keep], np.unique(fam[keep], return_inverse=True)[1], rng,
                                         name, "GTDB family")
        out["per_habitat_" + name] = per_habitat(sub, hab[keep], rng)
    fdr([out["contrast"]["family"]["classes"]])                                    # 13 classes
    fdr([c["classes"] for c in out["contrast_per_habitat"].values()])              # habitats x classes
    json.dump(out, open(os.path.join(res_dir, "gene_habitat.json"), "w"), indent=1)

    show = MOBILE + ["antimicrobial resistance", "metal resistance", "defense (RM, CRISPR, TA)",
                     "ribosome / translation", "no KEGG ortholog"]
    print(f"\nMH odds ratio, shared vs background, genome strata (within-habitat exchange)\n")
    print(f"{'habitat':<12}{'genomes':>8}{'genes':>10}  " + "".join(f"{c[:15]:>17}" for c in show))
    for h in HABS:
        if h not in out["per_habitat"]:
            continue
        r = out["per_habitat"][h]
        print(f"{h:<12}{r['genomes']:>8,}{r['genes_shared']:>10,}  "
              + "".join(f"{r['classes'][c]['mh_or']:>17.2f}" for c in show))
    print(f"\nHUMAN vs NATURAL, lineage-matched (GTDB family): OR on shared / OR on background\n")
    print(f"{'class':<28}{'shared':>9}{'backgr.':>9}{'interact':>10}{'95% CI':>20}{'p(perm)':>10}{'q(BH)':>9}")
    for c in CLASSES:
        d = out["contrast"]["family"]["classes"][c]
        ci = f"{d['ci'][0]:.2f}-{d['ci'][1]:.2f}"
        print(f"{c:<28}{d['or_shared']:>9.2f}{d['or_background']:>9.2f}{d['interaction']:>10.2f}"
              f"{ci:>20}{d['p_perm']:>10.4f}{d['q_bh']:>9.3f}")
    print(f"\nEach habitat against every other, lineage-matched (GTDB family): interaction [95% CI] q(BH)\n")
    for c in show:
        print(f"\n  {c}")
        for h, d in out["contrast_per_habitat"].items():
            x = d["classes"][c]
            print(f"    {h:<12}{d['strata_shared']:>5} fam  {x['interaction']:>6.2f}  "
                  f"[{x['ci'][0]:.2f}-{x['ci'][1]:.2f}]  q {x['q_bh']:.3f}")


if __name__ == "__main__":
    main()
