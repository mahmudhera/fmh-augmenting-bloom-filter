#!/usr/bin/env python3
"""Is the habitat effect a recall artifact? The complete-genome ecology recomputed from alignment.

aif finds 76% of BLAST's exchanging genome pairs between genera (report Section 3). If it found same-habitat pairs
more easily than other pairs, part of the habitat effect could come from recall. Here minimap2 2.31 aligns the 5 kb
windows of the 4,014 habitat-labelled complete genomes of the ecology analysis to the same genomes, with the options
of the validation run (asm5, base-level, every secondary alignment: -N 5000 -p 0). A genome pair exchanges by
alignment when
  strict  a single alignment of >= 1 kb at >= 99% identity joins them, or
  union   >= 1 kb of one window is covered by its alignments at >= 99% (minimap2 splits alignments at divergent
          stretches and reports identical pieces, which this counts; Section 3).
The ecology analysis (hgt_ecology.py) is rerun on these pairs, and aif's recall is given by stratum (lowest common
taxon) and habitat relation (same / different habitat).

Stages (data in data/hgt/recall_hab/, results in results_hgt/):
  prepare   universe (as hgt_ecology.py: complete isolates of the complete set with a habitat), genomes, windows
  map       minimap2 -> mm2.paf.gz (standard PAF columns)
  pairs     -> results_hgt/complete_complete_mm2/pairs.tsv.gz (strict), results_hgt/complete_complete_mm2u/ (union)
  compare   recall of aif's pairs by stratum and habitat relation; ecology on both  -> results_hgt/recall_habitat.json

Usage: /usr/bin/python3 -I bench_real/hgt_recall_habitat.py <stage>
"""
import collections
import csv
import gzip
import json
import multiprocessing
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HD = os.path.join(ROOT, "data", "hgt")
RD = os.path.join(HD, "recall_hab")
RES = os.path.join(ROOT, "results_hgt")
MM2 = os.path.join(ROOT, "data", "envs", "compare", "bin", "minimap2")
W, WMIN = 5000, 1000
ID_MIN, BP_MIN = 0.99, 1000
DIST = ["same genus", "same family", "same order", "same class", "same phylum", "same domain", "different domain"]
HABS = ["gut", "host_other", "food", "engineered", "marine", "plant", "extreme", "subsurface", "freshwater", "soil",
        "sediment"]


def genomes():
    return {r["accession"]: r for r in csv.DictReader(open(os.path.join(HD, "genomes.tsv")), delimiter="\t")}


def universe(G):
    members = {l.split("\t")[0] for l in open(os.path.join(HD, "complete", "contigs.tsv"))}
    return sorted(a for a in members if G[a]["category"] == "isolate" and
                  G[a]["assembly_level"] in ("Complete Genome", "Chromosome") and G[a]["habitat"] in HABS)


def read_fasta_gz(path):
    seqs, buf = [], []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if buf:
                    seqs.append("".join(buf))
                buf = []
            else:
                buf.append(line.strip().upper())
    if buf:
        seqs.append("".join(buf))
    return seqs


def one(job):
    a, path = job
    g, w = [], []
    for ci, s in enumerate(read_fasta_gz(path)):
        g.append(f">{a}|{ci}\n{s}\n")
        for st in range(0, len(s), W):
            t = s[st:st + W]
            if len(t) >= WMIN:
                w.append(f">{a}|{ci}|{st}|{len(t)}\n{t}\n")
    return "".join(g), "".join(w)


def prepare():
    os.makedirs(RD, exist_ok=True)
    G = genomes()
    U = universe(G)
    with open(os.path.join(RD, "universe.txt"), "w") as fo:
        fo.write("\n".join(U) + "\n")
    with multiprocessing.Pool(16) as pool, open(os.path.join(RD, "U.fa.tmp"), "w") as fg, \
            open(os.path.join(RD, "U_windows.fa.tmp"), "w") as fw:
        for g, w in pool.imap(one, [(a, G[a]["path"]) for a in U], chunksize=8):
            fg.write(g)
            fw.write(w)
    for f in ("U.fa", "U_windows.fa"):
        os.replace(os.path.join(RD, f + ".tmp"), os.path.join(RD, f))
    print(len(U), "genomes", flush=True)


def run_map():
    o = os.path.join(RD, "mm2")
    cmd = (f"/usr/bin/time -f '%e %M %U %S' -o {o}.time {MM2} -x asm5 -c -N 5000 -p 0.0 --secondary=yes -t 48 "
           f"-I 100G {RD}/U.fa {RD}/U_windows.fa 2> {o}.log | cut -f1-12 | gzip -1 > {o}.paf.gz.tmp")
    subprocess.run(cmd, shell=True, check=True)
    # the pipe's exit code is gzip's: require minimap2's own end-of-run line
    if "[M::main] Real time:" not in open(o + ".log").read():
        raise SystemExit("minimap2 did not finish; see " + o + ".log")
    os.replace(o + ".paf.gz.tmp", o + ".paf.gz")


def lca_label(ta, tb):
    for r in range(6, -1, -1):
        if ta[:r + 1] == tb[:r + 1]:
            return DIST[5 - r] if r < 6 else "same species"
    return "different domain"


def pairs():
    G = genomes()
    tax = {a: [x[3:] for x in r["taxonomy"].split(";")] for a, r in G.items()}
    strict = collections.defaultdict(lambda: [0, 0, 0.0, 0])    # (q, t) -> windows, max aligned, max identity, alignments
    cov = collections.defaultdict(list)                        # (window, t) -> [(qs, qe)] at >= 99%
    with gzip.open(os.path.join(RD, "mm2.paf.gz"), "rt") as fh:
        for line in fh:
            p = line.split("\t")
            qa, ta = p[0].split("|", 1)[0], p[5].split("|", 1)[0]
            if qa == ta:
                continue
            m, L = int(p[9]), int(p[10])
            if not L or m / L < ID_MIN:
                continue
            cov[(p[0], ta)].append((int(p[2]), int(p[3])))
            if L >= BP_MIN:
                s = strict[(qa, ta)]
                s[0] += 1
                s[1] = max(s[1], L)
                s[2] = max(s[2], m / L)
                s[3] += 1
    union = collections.defaultdict(lambda: [0, 0, 0.0, 0])
    for (w, ta), iv in cov.items():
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
            u = union[(w.split("|", 1)[0], ta)]
            u[0] += 1
            u[1] = max(u[1], tot)
            u[3] += len(iv)
    for tag, D in (("complete_complete_mm2", strict), ("complete_complete_mm2u", union)):
        d = os.path.join(RES, tag)
        os.makedirs(d, exist_ok=True)
        with gzip.open(os.path.join(d, "pairs.tsv.gz.tmp"), "wt") as fo:
            fo.write("query\tpartner\tdistance\twindows\taligned_bp\tmax_ani\tblocks\n")
            for (q, t), v in sorted(D.items()):
                fo.write(f"{q}\t{t}\t{lca_label(tax[q], tax[t])}\t{v[0]}\t{v[1]}\t{v[2]:.4f}\t{v[3]}\n")
        os.replace(os.path.join(d, "pairs.tsv.gz.tmp"), os.path.join(d, "pairs.tsv.gz"))
        print(tag, len(D), "directed pairs", flush=True)


def compare():
    G = genomes()
    U = set(universe(G))
    tax = {a: [x[3:] for x in G[a]["taxonomy"].split(";")] for a in U}

    def load(tag):
        s = set()
        for r in csv.DictReader(gzip.open(os.path.join(RES, tag, "pairs.tsv.gz"), "rt"), delimiter="\t"):
            q, t = r["query"], r["partner"]
            if q in U and t in U and q != t:
                s.add((min(q, t), max(q, t)))
        return s

    def stratum(a, b):
        for r in range(5, -1, -1):
            if tax[a][:r + 1] == tax[b][:r + 1]:
                return DIST[5 - r]
        return "different domain"
    A = load("complete_complete")
    out = {"universe": len(U), "aif_pairs": len(A), "truths": {}}
    for tag in ("complete_complete_mm2", "complete_complete_mm2u"):
        subprocess.run(["/usr/bin/python3", "-I", os.path.join(ROOT, "bench_real", "hgt_ecology.py"), tag, "complete",
                        "complete"], check=True, capture_output=True)
        T = load(tag)
        rec = collections.defaultdict(collections.Counter)
        for pr in A | T:
            a, b = pr
            st = stratum(a, b)
            if st == "same genus":
                continue
            h = "same habitat" if G[a]["habitat"] == G[b]["habitat"] else "different habitat"
            for key in (f"{st}|{h}", f"between genera|{h}", f"{st}|all", "between genera|all"):
                c = rec[key]
                c["truth"] += pr in T
                c["aif"] += pr in A
                c["both"] += pr in A and pr in T
        R = {k: {**dict(v), "recall": v["both"] / v["truth"] if v["truth"] else None,
                 "aif_confirmed": v["both"] / v["aif"] if v["aif"] else None} for k, v in rec.items()}
        # Mantel-Haenszel ratio of recalls, same against different habitat, over strata above the genus
        num = den = 0.0
        for st in DIST[1:]:
            s, d = rec.get(f"{st}|same habitat"), rec.get(f"{st}|different habitat")
            if not s or not d or not s["truth"] or not d["truth"]:
                continue
            n = s["truth"] + d["truth"]
            num += s["both"] * d["truth"] / n
            den += d["both"] * s["truth"] / n
        E = json.load(open(os.path.join(RES, tag, "ecology.json")))
        out["truths"][tag] = {"pairs": len(T), "recall": R, "mh_recall_ratio_same_vs_different": num / den if den else None,
                              "ecology": {k: E[k] for k in ("genomes", "exchanging_pairs", "mh_odds_cross_genus", "mh_ci")},
                              "strata": {d: E["strata"][d] for d in DIST if d in E["strata"]}}
    E = json.load(open(os.path.join(RES, "complete_complete", "ecology.json")))
    out["aif_ecology"] = {k: E[k] for k in ("genomes", "exchanging_pairs", "mh_odds_cross_genus", "mh_ci")}
    out["aif_strata"] = {d: E["strata"][d] for d in DIST if d in E["strata"]}
    json.dump(out, open(os.path.join(RES, "recall_habitat.json"), "w"), indent=1)
    print("aif", out["aif_ecology"]["exchanging_pairs"], "pairs, MH", round(out["aif_ecology"]["mh_odds_cross_genus"], 2),
          out["aif_ecology"]["mh_ci"]["cross_genus"])
    for tag, v in out["truths"].items():
        e = v["ecology"]
        print(tag, e["exchanging_pairs"], "pairs, MH", round(e["mh_odds_cross_genus"], 2), e["mh_ci"]["cross_genus"],
              "| recall ratio same/different", round(v["mh_recall_ratio_same_vs_different"] or float("nan"), 3))
        for k in sorted(v["recall"]):
            r = v["recall"][k]
            print(f"   {k:32s} truth {r['truth']:6d} aif {r['aif']:6d} both {r['both']:6d} recall "
                  f"{(r['recall'] or 0):.3f} confirmed {(r['aif_confirmed'] or 0):.3f}")


def main():
    {"prepare": prepare, "map": run_map, "pairs": pairs, "compare": compare}[sys.argv[1]]()


if __name__ == "__main__":
    main()
