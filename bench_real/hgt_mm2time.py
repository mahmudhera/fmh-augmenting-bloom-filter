#!/usr/bin/env python3
"""What would the atlas cost with minimap2? Measured against the whole GTDB R232 index, not extrapolated.

The report's first minimap2 figure scaled a run against 2,000 genomes linearly to all 199,923 representatives.
Here minimap2 2.31 maps a sample of the complete-genome atlas windows (whole window parts; hgt_atlas.py balances
parts by genome size) to the split index of all representatives built for the gut-catalogue benchmark
(uhgg_compare.py: asm20 minimizers k19 w10, 27 parts of up to 25 Gbp, 2.08 TB), with the options of the validation
run (hgt_validate.py recall: asm5 scoring, base-level alignment, every secondary alignment kept: -N 5000 -p 0).
aif searches the same windows with the atlas's options (128 candidates, atlas filter) on the same machine first.

minimap2 stamps every index part as loaded and every query batch as mapped, so its time splits into loading the
index (fixed per run: 2.08 TB from disk) and mapping (per query base). A run of the whole atlas is projected as
fixed + rate x query bases.

The full index has asm20's minimizer density (w10); the validation used asm5's (w19). The density stage measures what
that changes at the validation scale (2,000-genome universe U, 300 genomes' windows R; index built in the run, its
build time taken out): asm5 options with the w19 index and with a w10 index.

Stages (data in data/hgt/mm2time/):
  aif PART...      aif db search of the parts                         -> aif.json, aif_partNNN.tsv
  density          validation-scale control, w19 and w10 indexes      -> density_w19.*, density_w10.*
  mm2 PART...      minimap2 against the full index                    -> mm2.paf.gz (no CIGAR), mm2.log, mm2.time
  summary PART...  -> results_hgt/mm2_cost.json
  all PART...      aif, density, mm2, summary

Usage: /usr/bin/python3 -I bench_real/hgt_mm2time.py all part000 part016 part032 part048
"""
import json
import os
import re
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HD = os.path.join(ROOT, "data", "hgt")
WIN = os.path.join(HD, "complete", "win")
OD = os.path.join(HD, "mm2time")
AIF = os.path.join(ROOT, "bin", "aif")
DB = os.path.join(ROOT, "data", "gtdb", "aif", "gtdb_0.88.aifd")
MM2 = os.path.join(ROOT, "data", "envs", "compare", "bin", "minimap2")
MMI = os.path.join(ROOT, "data", "compare", "mm2", "gtdb_r232.asm20.I25G.mmi")
MMI_LOG = os.path.join(ROOT, "data", "compare", "mm2", "index.log")   # reference length of every index part
VD = os.path.join(HD, "validate_complete")
THREADS = "48"
MM2_OPTS = ["-x", "asm5", "-c", "-N", "5000", "-p", "0.0", "--secondary=yes", "-t", THREADS]
ATLAS = {"complete": {"bp": 44.5e9, "aif_s": 2346.0}, "all": {"bp": 655e9, "aif_s": 28764.0}}
STAMP = re.compile(r"^\[M::(\w+)::([\d.]+)\*([\d.]+)\] (.*)$")


def timed(cmd, tf):
    """shell pipeline under /usr/bin/time (first command); returns wall s, peak KiB, user s, sys s"""
    subprocess.run(f"/usr/bin/time -f '%e %M %U %S' -o {tf} {cmd}", shell=True, check=True)
    e, m, u, s = open(tf).read().split()[-4:]
    return {"s": float(e), "kb": int(m), "user_s": float(u), "sys_s": float(s)}


def part_bp(parts):
    n = 0
    for p in parts:
        for l in open(os.path.join(WIN, p + ".fa")):
            if l[0] == ">":
                n += int(l.rsplit("|", 1)[1])
    return n


def load():
    return {"loadavg_start": open("/proc/loadavg").read().split()[:3]}


def run_aif(parts):
    os.makedirs(OD, exist_ok=True)
    t0 = time.time()
    subprocess.run(["cat", DB], stdout=subprocess.DEVNULL, check=True)   # memory-mapped database in the page cache
    res = {"warm_s": time.time() - t0, "parts": {}}
    for p in parts:
        out = os.path.join(OD, f"aif_{p}.tsv")
        r = load()
        r.update(timed(f"{AIF} db search {DB} {os.path.join(WIN, p + '.fa')} -t {THREADS} -n 128 --max-cand 128 | "
                       f"/usr/bin/python3 -I {os.path.join(ROOT, 'bench_real', 'hgt_atlas.py')} filter > {out}",
                       out + ".time"))
        res["parts"][p] = r
        print("aif", p, r, flush=True)
    json.dump(res, open(os.path.join(OD, "aif.json"), "w"), indent=1)


def run_density():
    uf, rf = os.path.join(VD, "U.fa"), os.path.join(VD, "R_windows.fa")
    subprocess.run(["cat", uf, rf], stdout=subprocess.DEVNULL, check=True)
    for w in ("19", "10"):
        o = os.path.join(OD, f"density_w{w}")
        if os.path.exists(o + ".json"):
            continue
        r = load()
        r.update(timed(f"{MM2} {' '.join(MM2_OPTS)} -w {w} -I 100G {uf} {rf} 2> {o}.log | gzip -1 > {o}.paf.gz",
                       o + ".time"))
        r.update(parse_log(o + ".log"))
        json.dump(r, open(o + ".json", "w"), indent=1)
        print("density", w, r, flush=True)


def run_mm2(parts):
    os.makedirs(OD, exist_ok=True)
    o = os.path.join(OD, "mm2")
    sp = os.path.join(OD, "mm2split")
    q = " ".join(os.path.join(WIN, p + ".fa") for p in parts)
    r = load()
    # the CIGAR (cg:Z) is dropped from the PAF to keep it small; nothing downstream needs it
    r.update(timed(f"{MM2} {' '.join(MM2_OPTS)} --split-prefix {sp} {MMI} {q} 2> {o}.log | "
                   f"sed 's/\\tcg:Z:[^\\t]*//' | gzip -1 > {o}.paf.gz.tmp", o + ".time"))
    os.replace(o + ".paf.gz.tmp", o + ".paf.gz")
    json.dump(r, open(o + ".json", "w"), indent=1)
    print("mm2", r, flush=True)


def parse_log(path):
    """minimap2 log -> index and mapping time, wall and CPU; for a split index, per part.

    Every stamp [M::fn::T*R] gives wall time T since the start and the cumulative CPU/wall ratio R, so the CPU spent
    up to a stamp is T*R and each interval's CPU is the difference. CPU time is what the machine's other load
    distorts least: a contended run gets fewer cores, not more work."""
    ev = []
    real = cpu_end = None
    for l in open(path):
        m = STAMP.match(l.rstrip("\n"))
        if m:
            # index work per part: loading, then mid_occ and index statistics (mm_idx_stat, single-threaded, ~45 s a
            # part of 25 Gbp); time up to these stamps is index time, time up to a "mapped" stamp is mapping
            t, r, msg = float(m.group(2)), float(m.group(3)), m.group(4)
            if msg.startswith("loaded/built the index"):
                ev.append(("load", t, t * r, 0))
            elif m.group(1) in ("mm_mapopt_update", "mm_idx_stat"):
                ln = re.search(r"total length: (\d+)", msg)
                ev.append(("index", t, t * r, int(ln.group(1)) if ln else 0))
            elif msg.startswith("mapped "):
                ev.append(("map", t, t * r, int(msg.split()[1])))
        elif l.startswith("[M::main] Real time:"):
            f = l.split()
            real, cpu_end = float(f[3]), float(f[6])
    load_s = map_s = load_cpu = map_cpu = 0.0
    last = last_cpu = 0.0
    parts = []
    for k, t, c, x in ev:
        dt, dc = t - last, max(0.0, c - last_cpu)
        if k == "load":
            parts.append({"load_s": 0.0, "map_s": 0.0, "load_cpu_s": 0.0, "map_cpu_s": 0.0, "ref_bp": 0, "mapped": 0})
        parts[-1]["ref_bp" if k == "index" else "mapped"] += x if k != "load" else 0
        key = "map" if k == "map" else "load"
        parts[-1][key + "_s"] += dt
        parts[-1][key + "_cpu_s"] += dc
        if k == "map":
            map_s += dt
            map_cpu += dc
        else:
            load_s += dt
            load_cpu += dc
        last, last_cpu = t, c
    return {"index_s": load_s, "map_s": map_s, "index_cpu_s": load_cpu, "map_cpu_s": map_cpu,
            "after_s": (real - last) if real else None, "after_cpu_s": (cpu_end - last_cpu) if real else None,
            "real_s": real, "cpu_s": cpu_end, "index_parts": len(parts), "per_part": parts}


def part_composition(plen):
    """per index part (the FASTA follows data/gtdb/meta/reps.list, cut every ~25 Gbp): genomes, RefSeq (GCF) share,
    and the number of the queried complete genomes whose own representative it holds"""
    import csv
    G = {r["accession"]: int(r["genome_size"] or 0) for r in csv.DictReader(open(os.path.join(HD, "genomes.tsv")), delimiter="\t")}
    Q = {l.split("\t", 1)[0] for l in open(os.path.join(HD, "complete", "contigs.tsv"))}
    bounds, c = [], 0
    for n in plen:
        c += n
        bounds.append(c)
    out = [{"genomes": 0, "refseq": 0, "queried": 0} for _ in plen]
    cum, i = 0, 0
    for l in open(os.path.join(ROOT, "data", "gtdb", "meta", "reps.list")):
        a = l.rstrip("\n").split("\t")[1]
        while i < len(plen) - 1 and cum >= bounds[i]:
            i += 1
        o = out[i]
        o["genomes"] += 1
        o["refseq"] += a.startswith("GCF_")
        o["queried"] += a in Q
        cum += G[a]
    for o in out:
        o["refseq_share"] = o["refseq"] / max(1, o["genomes"])
    return out


def summary(parts):
    """Projection of a whole atlas run with minimap2.

    The machine is shared, so wall times of the sample runs carry the other load. The comparison therefore uses CPU
    seconds on the same windows: minimap2's mapping CPU over aif's CPU. A whole-atlas minimap2 run is projected as
    aif's measured atlas time x that ratio (both tools run 48 threads and parallelise similarly), plus the fixed read
    of the index, taken from the four gut-catalogue runs (uhgg_compare.py, same index, quieter machine) and from
    this run."""
    sf = os.path.join(OD, "sample.json")
    if not os.path.exists(sf):
        json.dump({"parts": parts, "bp": part_bp(parts)}, open(sf, "w"))
    bp = json.load(open(sf))["bp"]
    A = json.load(open(os.path.join(OD, "aif.json")))
    M = json.load(open(os.path.join(OD, "mm2.json"))) if os.path.exists(os.path.join(OD, "mm2.json")) else {}
    L = parse_log(os.path.join(OD, "mm2.log"))
    nwin = max(q["mapped"] for q in L["per_part"])   # every index part maps every window
    plen = [int(x) for x in re.findall(r"total length: (\d+)", open(MMI_LOG).read())]
    ref_total = sum(plen)
    comp = part_composition(plen)
    for i, q in enumerate(L["per_part"]):
        q.update(comp[i])
    done = [q for q in L["per_part"] if q["mapped"] == nwin and q["ref_bp"]]
    ref_done = sum(q["ref_bp"] for q in done)
    merge_failed = "Assertion" in open(os.path.join(OD, "mm2.log")).read()
    if len(done) == len(plen) and L["real_s"] is None:
        # every part mapped, but minimap2 2.31 aborted while merging the parts' alignments (--split-prefix with -c and
        # -p 0: "mm_hit_sort: Assertion has_cigar + no_cigar == 1 failed"), so there is no final time stamp; the merge
        # took about 1 s in the gut-catalogue runs and is counted as 0
        L = {**L, "after_s": 0.0, "after_cpu_s": 0.0}
    elif L["real_s"] is None:
        # stopped before the end. Mapping cost depends on what a part holds: the RefSeq parts (GCF), where the complete
        # genomes and their close relatives are, cost about four times the GenBank parts. A part not mapped is
        # estimated from the mapped parts of like composition (RefSeq share within 0.25), per reference base.
        est = []
        for i, n in enumerate(plen):
            if i < len(done):
                continue
            like = [q for q in done if abs(q["refseq_share"] - comp[i]["refseq_share"]) < 0.25]
            e = {"part": i, "ref_bp": n, "refseq_share": comp[i]["refseq_share"], "like_parts": len(like)}
            for k in ("load_s", "map_s", "load_cpu_s", "map_cpu_s"):
                e[k] = sum(q[k] for q in like) / sum(q["ref_bp"] for q in like) * n
            est.append(e)
        L = {**L, **{k + "_measured": sum(q[k2] for q in done) for k, k2 in
                     (("index_s", "load_s"), ("map_s", "map_s"), ("index_cpu_s", "load_cpu_s"), ("map_cpu_s", "map_cpu_s"))}}
        L.update({"index_s": L["index_s_measured"] + sum(e["load_s"] for e in est),
                  "map_s": L["map_s_measured"] + sum(e["map_s"] for e in est),
                  "index_cpu_s": L["index_cpu_s_measured"] + sum(e["load_cpu_s"] for e in est),
                  "map_cpu_s": L["map_cpu_s_measured"] + sum(e["map_cpu_s"] for e in est),
                  "after_s": 0.0, "after_cpu_s": 0.0, "estimated_parts": est})
        M = {"s": L["index_s"] + L["map_s"], "complete": False}
    L.update({"parts_mapped": len(done), "ref_bp_mapped": ref_done, "ref_bp_total": ref_total,
              "ref_fraction_mapped": ref_done / ref_total, "merge_failed": merge_failed})
    aif_s = sum(v["s"] for v in A["parts"].values())
    aif_cpu = sum(v["user_s"] + v["sys_s"] for v in A["parts"].values())
    # merging the parts' alignments at the end (--split-prefix) counts as mapping
    map_s = L["map_s"] + (L["after_s"] or 0.0)
    map_cpu = L["map_cpu_s"] + (L["after_cpu_s"] or 0.0)
    ref_index = [parse_log(os.path.join(ROOT, "data", "compare", "runs", st, "minimap2.log"))["index_s"]
                 for st in ("S1", "S2", "S3", "pool")]
    index_ref = sum(ref_index) / len(ref_index)
    cpu_ratio = map_cpu / aif_cpu
    out = {"parts": parts, "sample_bp": bp, "sample_windows": nwin,
           "minimap2": {**M, **L, "mapping_s": map_s, "mapping_cpu_s": map_cpu, "mapping_s_per_gbp": map_s / bp * 1e9,
                        "mapping_cpu_s_per_gbp": map_cpu / bp * 1e9, "options": MM2_OPTS, "index": os.path.basename(MMI)},
           "aif": {"s": aif_s, "cpu_s": aif_cpu, "s_per_gbp": aif_s / bp * 1e9, "cpu_s_per_gbp": aif_cpu / bp * 1e9,
                   "warm_s": A["warm_s"], "parts": A["parts"]},
           "index_s_gut_runs": ref_index, "index_s_ref": index_ref,
           "ratio_mapping_cpu": cpu_ratio, "ratio_mapping_wall": map_s / aif_s, "projected": {}}
    for k in ("19", "10"):
        f = os.path.join(OD, f"density_w{k}.json")
        if os.path.exists(f):
            D = parse_log(os.path.join(OD, f"density_w{k}.log"))
            out[f"density_w{k}"] = {**D, "mapping_s": D["map_s"] + D["after_s"],
                                    "mapping_cpu_s": D["map_cpu_s"] + D["after_cpu_s"]}
    dens = None
    if "density_w19" in out and "density_w10" in out:
        dens = out["density_w10"]["mapping_cpu_s"] / out["density_w19"]["mapping_cpu_s"]
        out["density_factor_w10_over_w19"] = dens
    for name, a in ATLAS.items():
        mapping = a["aif_s"] * cpu_ratio
        P = {"query_bp": a["bp"], "aif_measured_s": a["aif_s"], "minimap2_mapping_s": mapping,
             "minimap2_index_s": index_ref, "minimap2_s": mapping + index_ref,
             "minimap2_h": (mapping + index_ref) / 3600, "minimap2_days": (mapping + index_ref) / 86400,
             "ratio": (mapping + index_ref) / a["aif_s"],
             "minimap2_wall_as_measured_s": L["index_s"] + map_s / bp * a["bp"]}
        if dens:
            m19 = mapping / dens
            P.update({"minimap2_w19_s": m19 + index_ref, "minimap2_w19_h": (m19 + index_ref) / 3600,
                      "ratio_w19": (m19 + index_ref) / a["aif_s"]})
        out["projected"][name] = P
    json.dump(out, open(os.path.join(ROOT, "results_hgt", "mm2_cost.json"), "w"), indent=1)
    print(f"sample {bp / 1e9:.2f} Gbp ({out['sample_windows']:,} windows): aif {aif_s:.0f} s wall, {aif_cpu:.0f} CPU s; "
          f"minimap2 {M['s']:.0f} s wall{'' if M.get('complete', True) else ' (scaled from ' + str(L['parts_mapped']) + ' parts, ' + format(100 * L['ref_fraction_mapped'], '.1f') + '% of the reference)'} = index {L['index_s']:.0f} s ({L['index_parts']} parts; gut runs "
          f"{index_ref:.0f} s) + mapping {map_s:.0f} s wall, {map_cpu:.0f} CPU s")
    print(f"mapping CPU minimap2/aif = {cpu_ratio:.1f}  (wall {map_s / aif_s:.1f})" +
          (f"; seed density w10/w19 = {dens:.2f}" if dens else ""))
    for name, P in out["projected"].items():
        print(f"{name}: minimap2 {P['minimap2_h']:.1f} h ({P['minimap2_days']:.2f} d) vs aif {P['aif_measured_s'] / 3600:.2f} h"
              f" -> {P['ratio']:.0f}x" + (f"; with an asm5 (w19) index's seeds {P['minimap2_w19_h']:.1f} h, "
                                         f"{P['ratio_w19']:.0f}x" if dens else "") +
              f"; as measured here {P['minimap2_wall_as_measured_s'] / 3600:.1f} h")


def main():
    st, parts = sys.argv[1], sys.argv[2:]
    if st in ("aif", "all"):
        run_aif(parts)
    if st in ("density", "all"):
        os.makedirs(OD, exist_ok=True)
        run_density()
    if st in ("mm2", "all"):
        run_mm2(parts)
    if st in ("summary", "all"):
        summary(parts)


if __name__ == "__main__":
    main()
