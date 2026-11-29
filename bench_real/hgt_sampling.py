#!/usr/bin/env python3
"""Is the habitat effect a sampling artifact? Lineage-matched strata and the exclusion of pathogens.

hgt_ecology.py compares same- and different-habitat pairs at the same RANK of lowest common taxon (same order, same
class, ...). Two objections remain:
  lineage   pairs "within one order" in the gut may be closer relatives, or come from lineages that exchange a lot
            whatever their habitat (Enterobacterales), than pairs within one order in soil. Here a stratum is the
            lowest common taxon ITSELF (o__Enterobacterales, c__Bacilli, ...), so habitats are compared within the same
            lineages; expected counts come from each lineage's own exchange rate.
  selection pathogens and clinical isolates are sequenced because they carry resistance and mobile elements, and many
            engineered-system and host isolates are such strains. EXCLUDE drops the lineages of the priority pathogens
            (order Enterobacterales; families Moraxellaceae, Pseudomonadaceae, Staphylococcaceae, Enterococcaceae,
            Streptococcaceae, Campylobacteraceae, Helicobacteraceae, Neisseriaceae, Pasteurellaceae, Mycobacteriaceae,
            Peptostreptococcaceae, Vibrionaceae, Listeriaceae) and every isolate with a clinical isolation source.
Variants: tier (complete genomes: results_hgt/complete_complete; all isolates: the full atlas with its contamination
controls) x strata (rank | lineage) x pathogens (kept | excluded). Rank strata with pathogens kept reproduce
hgt_ecology.py. A bootstrap over genomes (200 draws) gives intervals.

Usage: /usr/bin/python3 -I bench_real/hgt_sampling.py      -> results_hgt/sampling_controls.json
"""
import collections
import csv
import gzip
import json
import os
import random
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HD = os.path.join(ROOT, "data", "hgt")
RES = os.path.join(ROOT, "results_hgt")
HABS = ["gut", "host_other", "food", "engineered", "marine", "plant", "extreme", "subsurface", "freshwater", "soil",
        "sediment"]
DIST = ["same genus", "same family", "same order", "same class", "same phylum", "same domain", "different domain"]
TIERS = {"complete": "complete_complete", "isolates": "all_flankcontig_reciprocal"}
PATH_ORDERS = {"o__Enterobacterales"}
PATH_FAMILIES = {"f__Moraxellaceae", "f__Pseudomonadaceae", "f__Staphylococcaceae", "f__Enterococcaceae",
                 "f__Streptococcaceae", "f__Campylobacteraceae", "f__Helicobacteraceae", "f__Neisseriaceae",
                 "f__Pasteurellaceae", "f__Mycobacteriaceae", "f__Peptostreptococcaceae", "f__Vibrionaceae",
                 "f__Listeriaceae"}
CLINICAL = re.compile(r"\b(blood|urine|sputum|wound|clinical|patient|hospital|abscess|bronch|trache|cerebrospinal|csf|"
                      r"pus|catheter|bacter[ae]mia|sepsis|septic|infection|pneumonia|swab|biopsy|aspirate|peritoneal|"
                      r"pleural|bile|clinic)\b", re.I)
SHOW = ["gut|gut", "engineered|engineered", "food|engineered", "host_other|host_other", "gut|host_other", "food|food",
        "marine|marine", "soil|soil", "plant|plant", "freshwater|freshwater", "sediment|sediment"]


def universe(G, tier, exclude):
    def ok(g):
        if g["category"] != "isolate" or g["habitat"] not in HABS:
            return False
        if tier == "complete" and g["assembly_level"] not in ("Complete Genome", "Chromosome"):
            return False
        if exclude:
            t = g["taxonomy"].split(";")
            if t[3] in PATH_ORDERS or t[4] in PATH_FAMILIES or CLINICAL.search(g["isolation_source"] or ""):
                return False
        return True
    members = None
    if tier == "complete":
        members = {l.split("\t")[0] for l in open(os.path.join(HD, "complete", "contigs.tsv"))}
    return sorted(a for a, g in G.items() if ok(g) and (members is None or a in members))


def analyse(G, tier, strata, exclude, boots=200):
    U = universe(G, tier, exclude)
    n = len(U)
    idx = {a: i for i, a in enumerate(U)}
    tax = [G[a]["taxonomy"].split(";") for a in U]
    hab = [G[a]["habitat"] for a in U]
    ex = set()
    for r in csv.DictReader(gzip.open(os.path.join(RES, TIERS[tier], "pairs.tsv.gz"), "rt"), delimiter="\t"):
        i, j = idx.get(r["query"]), idx.get(r["partner"])
        if i is not None and j is not None and i != j:
            ex.add((min(i, j), max(i, j)))

    def lca_rank(i, j):
        for r in range(5, -1, -1):
            if tax[i][r] == tax[j][r]:
                return r
        return -1
    # stratum of a pair: (rank r, key); rank strata use key = r, lineage strata the taxon prefix
    def skey(r, i):
        if r < 0:
            return (-1, "root")
        return (r, r if strata == "rank" else tuple(tax[i][:r + 1]))
    exl = []
    for i, j in ex:
        r = lca_rank(i, j)
        exl.append((i, j, r, skey(r, i), tuple(sorted((hab[i], hab[j])))))

    def tables(w):
        """weighted pairs per stratum: all, same habitat, and per habitat pair; exchanging pairs likewise"""
        S1, S2 = collections.Counter(), collections.Counter()      # (r, prefix[, habitat]) -> sum w, sum w^2
        for i in range(n):
            x = w[i]
            if not x:
                continue
            for r in range(-1, 6):
                p = tuple(tax[i][:r + 1])
                for k in ((r, p), (r, p, hab[i])):
                    S1[k] += x
                    S2[k] += x * x

        def within(k):
            return (S1[k] ** 2 - S2[k]) / 2

        def between(k1, k2):
            return S1[k1] * S1[k2]
        # pairs with lowest common taxon exactly p at rank r = pairs within p minus pairs within its children
        tot, same, hp = collections.Counter(), collections.Counter(), collections.Counter()
        children = collections.defaultdict(list)
        for k in S1:
            if len(k) == 2 and k[0] >= 0:
                children[(k[0] - 1, k[1][:-1])].append(k)
        for k in [k for k in S1 if len(k) == 2]:
            r, p = k
            kids = children.get(k, []) if r < 5 else []
            st = (r, r if strata == "rank" else p) if r >= 0 else (-1, "root")
            tot[st] += within(k) - sum(within(c) for c in kids)
            for a_i, h1 in enumerate(HABS):
                if S1.get((r, p, h1), 0) == 0:
                    continue
                for h2 in HABS[a_i:]:
                    if h1 == h2:
                        v = within((r, p, h1)) - sum(within((c[0], c[1], h1)) for c in kids)
                        same[st] += v
                    else:
                        if S1.get((r, p, h2), 0) == 0:
                            continue
                        v = between((r, p, h1), (r, p, h2)) - sum(between((c[0], c[1], h1), (c[0], c[1], h2))
                                                                   for c in kids)
                    hp[(st, h1, h2)] += v
        num, nsame, nhp = collections.Counter(), collections.Counter(), collections.Counter()
        for i, j, r, st, hh in exl:
            x = w[i] * w[j]
            if not x:
                continue
            num[st] += x
            nsame[st] += x * (hh[0] == hh[1])
            nhp[(st, hh[0], hh[1])] += x
        return tot, same, hp, num, nsame, nhp

    def summary(T, rmax_mh=4, rmax_hab=2):
        """MH odds ratio (same vs different habitat) over strata with lowest common rank <= rmax_mh (4: between
        genera); habitat-pair observed/expected over strata with rank <= rmax_hab (2: between orders)"""
        tot, same, hp, num, nsame, nhp = T
        nume = deno = 0.0
        for st in tot:
            if st[0] > rmax_mh:
                continue
            a = nsame[st]
            b = same[st] - a
            c = num[st] - nsame[st]
            d = (tot[st] - same[st]) - c
            N = a + b + c + d
            if N > 0:
                nume += a * d / N
                deno += b * c / N
        mh = nume / deno if deno else float("nan")
        rate = {st: num[st] / tot[st] for st in tot if tot[st] > 0 and st[0] <= rmax_hab}
        obs, exp = collections.Counter(), collections.Counter()
        for (st, h1, h2), v in hp.items():
            if st in rate:
                key = f"{h1}|{h2}" if HABS.index(h1) <= HABS.index(h2) else f"{h2}|{h1}"
                exp[key] += v * rate[st]
        for (st, h1, h2), v in nhp.items():
            if st[0] <= rmax_hab:
                a_, b_ = sorted((h1, h2), key=HABS.index)
                obs[f"{a_}|{b_}"] += v
        hab_ratio = {k: {"observed": obs[k], "expected": exp[k], "ratio": obs[k] / exp[k] if exp[k] else None}
                     for k in exp}
        return mh, hab_ratio
    T = tables([1] * n)
    mh, hr = summary(T)
    rng = random.Random(20261129)
    bm, bh = [], collections.defaultdict(list)
    for _ in range(boots):
        w = [0] * n
        for _ in range(n):
            w[rng.randrange(n)] += 1
        m_, h_ = summary(tables(w))
        bm.append(m_)
        for k in SHOW:
            r_ = h_.get(k, {}).get("ratio")
            if r_ is not None:
                bh[k].append(r_)

    def ci(v):
        v = sorted(x for x in v if x == x)
        return [v[int(0.025 * len(v))], v[int(0.975 * len(v)) - 1]] if v else None
    return {"genomes": n, "habitats": dict(collections.Counter(hab)), "exchanging_pairs": len(ex),
            "strata": len([s for s in T[0] if s[0] <= 4]), "mh_cross_genus": mh, "mh_ci": ci(bm),
            "habitat_pairs_cross_order": {k: {**hr[k], "ci": ci(bh.get(k, []))} for k in SHOW if k in hr},
            "habitat_pairs_cross_order_all": hr}


def main():
    G = {r["accession"]: r for r in csv.DictReader(open(os.path.join(HD, "genomes.tsv")), delimiter="\t")}
    out = {}
    for tier in ("complete", "isolates"):
        for strata in ("rank", "lineage"):
            for exclude in (False, True):
                key = f"{tier}|{strata}|{'no pathogens' if exclude else 'all'}"
                r = analyse(G, tier, strata, exclude)
                out[key] = r
                h = r["habitat_pairs_cross_order"]
                print(f"{key:36s} genomes {r['genomes']:6d} pairs {r['exchanging_pairs']:6d} strata {r['strata']:5d} "
                      f"MH {r['mh_cross_genus']:.2f} {[round(x, 2) for x in r['mh_ci']]}", flush=True)
                print("    " + "  ".join(f"{k} {v['ratio']:.2f}" for k, v in h.items() if v["ratio"] is not None),
                      flush=True)
                json.dump(out, open(os.path.join(RES, "sampling_controls.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
