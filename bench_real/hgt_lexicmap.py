#!/usr/bin/env python3
"""aif against LexicMap on the atlas task: the windows of the BLAST validation set searched against all of GTDB R232.

LexicMap (Shen & Iqbal) aligns queries against millions of prokaryotic genomes; its GTDB R232 index (v0.10.1, built
for the gut-catalogue benchmark) holds 344 GB of seeds and a 161 GB genome store, which together exceed the node's
503 GB of RAM. aif's database is 77 GB. Both tools search the 52,055 5 kb windows of the 60 genomes that BLAST
adjudicated against a universe of 2,000 complete genomes (hgt_validate.py blast_truth), and are scored against BLAST
exactly as in Table 1: a call is an HSP of >= 500 bp at >= 99% identity (aif: ANI >= 0.99 over >= 500 aligned bp) to
a genome of the universe; genome pairs exchange when a window shares >= 1 kb.

Storage. Two runs per tool: indexes on the SSD (/home, NVMe) and on the hard drive (/usr1), the latter capped at
5 times the same tool's SSD time. Before each run every index file of both tools is evicted from the page cache
(posix_fadvise DONTNEED), then the part of the tool's index that fits in memory is read once and timed as its load:
aif's database, LexicMap's seeds (the seeds stay on the hard drive in both runs, linked into the SSD index, and are
cached). LexicMap's genome store is read during the search from the run's device, as its design requires.

Settings: aif with the atlas's 128 candidates; LexicMap with its top 128 genomes (-n 128, the same budget) and, on the
SSD, with all genomes (-n 0, its default).

Space: the user allows this work up to ~505 GiB under /home. aif's database (77 GiB) is on the SSD for the aif runs;
it is then removed and LexicMap's whole index (seeds 344 GiB, genomes 161 GiB) is copied for the LexicMap runs. The
copies are removed afterwards (clean). Every run starts from an empty page cache; aif's database fits in memory and is
read once (load time reported), LexicMap reads its index on demand (with -w its seeds took 400 GiB and were killed).

Usage: /usr/bin/python3 -I bench_real/hgt_lexicmap.py run aif        (then: run lexicmap; score; clean)
       -> data/hgt/lexicmap/, results_hgt/lexicmap_bench.json
"""
import collections
import json
import os
import re
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
HD = os.path.join(ROOT, "data", "hgt")
LD = os.path.join(HD, "lexicmap")
VD = os.path.join(HD, "validate_complete")
WIN = os.path.join(VD, "blast_sub_windows.fa")
SUB = os.path.join(HD, "lexicmap", "sub20.fa")     # every 20th window, for the storage comparison
AIF = os.path.join(ROOT, "bin", "aif")
LM = os.path.join(ROOT, "data", "envs", "compare", "bin", "lexicmap")
SSD = "/home/mrahmanh/ssd_bench"
STORE = {"ssd": {"aif": os.path.join(SSD, "aif", "gtdb_0.88.aifd"), "lmi": os.path.join(SSD, "lexicmap", "gtdb_r232.lmi")},
         "hdd": {"aif": os.path.join(ROOT, "data", "gtdb", "aif", "gtdb_0.88.aifd"),
                 "lmi": os.path.join(ROOT, "data", "compare", "lexicmap", "gtdb_r232.lmi")}}
CAP_FACTOR = 5
SSD_LIMIT_GIB = 510     # the user's cap on this work's files under /home (LexicMap's whole index, ~505 GiB)
THREADS = "48"
COMPLETE_BP = 44.5e9
RESF = os.path.join(ROOT, "results_hgt", "lexicmap_bench.json")


def files(path):
    if os.path.isfile(path):
        return [path]
    out = []
    for d, _, fs in os.walk(path, followlinks=True):
        out += [os.path.join(d, f) for f in fs]
    return out


def evict(paths):
    for p in paths:
        for f in files(p):
            try:
                fd = os.open(f, os.O_RDONLY)
                os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
                os.close(fd)
            except OSError:
                pass


def warm(paths):
    t0 = time.time()
    n = 0
    for p in paths:
        for f in files(p):
            with open(f, "rb", buffering=0) as fh:
                while True:
                    b = fh.read(1 << 24)
                    if not b:
                        break
                    n += len(b)
    return time.time() - t0, n


def all_index_paths():
    return [STORE["ssd"]["aif"], STORE["hdd"]["aif"], os.path.join(STORE["hdd"]["lmi"], "seeds"),
            os.path.join(STORE["hdd"]["lmi"], "genomes"), os.path.join(STORE["ssd"]["lmi"], "genomes"),
            os.path.join(STORE["ssd"]["lmi"], "seeds")]


def timed(cmd, tf, cap):
    pre = f"timeout --signal=TERM {int(cap)} " if cap else ""
    r = subprocess.run(f"/usr/bin/time -f '%e %M %U %S %x' -o {tf} {pre}{cmd}", shell=True)
    e, m, u, s, x = open(tf).read().split()[-5:]
    return {"s": float(e), "kb": int(m), "user_s": float(u), "sys_s": float(s), "exit": int(x),
            "capped": int(x) == 124, "cap_s": cap}


def run_one(tool, store, n=128, cap=None, sub=False):
    os.makedirs(LD, exist_ok=True)
    key = f"{tool}_{store}" + ("" if tool == "aif" else f"_n{n}") + ("_sub" if sub else "")
    win = SUB if sub else WIN
    # every run starts from an empty cache. aif's database fits in memory and is read once (timed as its load);
    # LexicMap's index (505 GiB) does not fit beside its working data (seeds in memory with -w took 400 GiB and were
    # killed), so it reads seeds and genomes on demand from the run's device, as its design requires
    evict(all_index_paths())
    if tool == "aif":
        load_s, load_b = warm([STORE[store]["aif"]])
        out = os.path.join(LD, key + ".tsv")
        r = timed(f"{AIF} db search {STORE[store]['aif']} {win} -t {THREADS} -n 128 --max-cand 128 | "
                  f"/usr/bin/python3 -I {os.path.join(ROOT, 'bench_real', 'hgt_atlas.py')} filter > {out}",
                  out + ".time", cap)
    else:
        load_s, load_b = 0.0, 0
        out = os.path.join(LD, key + ".tsv.gz")
        r = timed(f"{LM} search -d {STORE[store]['lmi']} -n {n} -j {THREADS} --log {LD}/{key}.log -o {out} {win}",
                  out + ".time", cap)
    if tool == "lexicmap":
        r["queries_done"], r["queries_per_min"] = progress(os.path.join(LD, key + ".log"))
    r.update({"tool": tool, "store": store, "load_s": load_s, "load_bytes": load_b, "output": out, "input": win,
              "loadavg": open("/proc/loadavg").read().split()[:3]})
    print(key, r, flush=True)
    return key, r


def ssd_usage_gib():
    """bytes of this work's files under /home; links (the seeds, which stay on /usr1) are not followed"""
    tot = 0
    for d, _, fs in os.walk(SSD, followlinks=False):
        for f in fs:
            p = os.path.join(d, f)
            if not os.path.islink(p):
                tot += os.path.getsize(p)
    return tot / 2**30


def stage_ssd(which):
    """the user allows at most SSD_LIMIT_GIB under /home for this work"""
    if which == "lexicmap":
        src, dst = STORE["hdd"]["lmi"], STORE["ssd"]["lmi"]
        if os.path.exists(STORE["ssd"]["aif"]):     # aif's SSD runs are done; make room for LexicMap's seeds
            os.remove(STORE["ssd"]["aif"])
        need = sum(os.path.getsize(f) for d in ("genomes", "seeds") for f in files(os.path.join(src, d))) / 2**30
        if need + 1 > SSD_LIMIT_GIB:
            raise SystemExit(f"LexicMap index ({need:.0f} GiB) would exceed {SSD_LIMIT_GIB} GiB on /home")
        os.makedirs(dst, exist_ok=True)
        for f in ("genomes.chunks.bin", "genomes.map.bin", "info.toml", "masks.bin"):
            subprocess.run(["cp", os.path.join(src, f), dst], check=True)
        t0 = time.time()
        subprocess.run(["rsync", "-a", os.path.join(src, "genomes") + "/", os.path.join(dst, "genomes") + "/"], check=True)
        if os.path.islink(os.path.join(dst, "seeds")):
            os.remove(os.path.join(dst, "seeds"))
        subprocess.run(["rsync", "-a", os.path.join(src, "seeds") + "/", os.path.join(dst, "seeds") + "/"], check=True)
        print(f"LexicMap genome store on the SSD ({time.time() - t0:.0f} s); /home usage {ssd_usage_gib():.0f} GiB", flush=True)
    assert ssd_usage_gib() <= SSD_LIMIT_GIB, ssd_usage_gib()


def make_sub():
    if not os.path.exists(SUB):
        recs, cur = [], None
        for l in open(WIN):
            if l[0] == ">":
                cur = [l, ""]
                recs.append(cur)
            else:
                cur[1] += l
        with open(SUB + ".tmp", "w") as fo:
            for r in recs[::20]:
                fo.write(r[0] + r[1])
        os.replace(SUB + ".tmp", SUB)


def progress(log):
    """last 'processed queries: N, speed: R queries per minute' of a LexicMap log"""
    m = re.findall(r"processed queries: (\d+), speed: ([\d.]+) queries per minute", open(log).read()) \
        if os.path.exists(log) else []
    return (int(m[-1][0]), float(m[-1][1])) if m else (0, 0.0)


def run(tools=("aif", "lexicmap")):
    """aif: SSD and hard drive. LexicMap: SSD (top 128 genomes), hard drive capped at 5x the SSD time, and all
    genomes on the SSD capped likewise; a capped run records how many windows it finished"""
    res = json.load(open(RESF)) if os.path.exists(RESF) else {"runs": {}}
    R = res["runs"]

    def save():
        json.dump(res, open(RESF, "w"), indent=1)
    if "aif" in tools:
        stage_ssd("aif")
        if "aif_ssd" not in R:
            R["aif_ssd"] = run_one("aif", "ssd")[1]
            save()
        if "aif_hdd" not in R:
            R["aif_hdd"] = run_one("aif", "hdd", cap=CAP_FACTOR * R["aif_ssd"]["s"])[1]
            save()
    if "lexicmap" in tools:
        stage_ssd("lexicmap")
        if "lexicmap_ssd_n128" not in R:
            R["lexicmap_ssd_n128"] = run_one("lexicmap", "ssd", 128)[1]
            save()
        cap = CAP_FACTOR * R.get("lexicmap_ssd_n128_first", R["lexicmap_ssd_n128"])["s"]
        for k, st, n in (("lexicmap_hdd_n128", "hdd", 128), ("lexicmap_ssd_n0", "ssd", 0)):
            if k not in R:
                R[k] = run_one("lexicmap", st, n, cap=cap)[1]
                save()
    score()


def score():
    """window- and pair-level recall and precision against BLAST, as hgt_validate.blast_truth and hgt_report.pair_level"""
    import csv
    import gzip
    from hgt_analyze import lca_class
    G = {r["accession"]: r for r in csv.DictReader(open(os.path.join(HD, "genomes.tsv")), delimiter="\t")}
    for g in G.values():
        g["tax"] = [x[3:] for x in g["taxonomy"].split(";")]
    U = {l[1:].split("|")[0] for l in open(os.path.join(VD, "U.fa")) if l[0] == ">"}
    Rb = {l[1:].split("|")[0] for l in open(WIN) if l[0] == ">"}
    bp = sum(int(l.rstrip("\n").rsplit("|", 1)[1]) for l in open(WIN) if l[0] == ">")
    truth, best = set(), collections.defaultdict(int)
    for f in os.listdir(os.path.join(VD, "blast")):
        if f.endswith(".tsv"):
            for l in open(os.path.join(VD, "blast", f)):
                q, sid, pi, le, qs, qe = l.rstrip("\n").split("\t")
                q = q.replace("__", "|")
                a, t = q.split("|")[0], sid.split("__")[0]
                if t != a and float(pi) >= 99.0:
                    if int(le) >= 500:
                        truth.add((q.rsplit("|", 1)[0], t))
                    best[(a, t)] = max(best[(a, t)], int(le))
    xg = lambda S: {k for k in S if lca_class(G[k[0].split("|")[0]]["tax"], G[k[1]]["tax"]) >= 1}
    T_pairs = {k for k, v in best.items() if v >= 1000 and lca_class(G[k[0]]["tax"], G[k[1]]["tax"]) >= 1}

    def windows(calls):
        both = calls & truth
        return {"calls": len(calls), "both": len(both), "recall": len(both) / max(1, len(truth)),
                "precision": len(both) / max(1, len(calls)), "recall_cross_genus": len(xg(both)) / max(1, len(xg(truth))),
                "precision_cross_genus": len(xg(both)) / max(1, len(xg(calls)))}

    def pairs(agg):
        C = {k for k, v in agg.items() if v >= 1000 and lca_class(G[k[0]]["tax"], G[k[1]]["tax"]) >= 1}
        return {"truth": len(T_pairs), "calls": len(C), "both": len(C & T_pairs),
                "recall": len(C & T_pairs) / max(1, len(T_pairs)), "precision": len(C & T_pairs) / max(1, len(C))}
    res = json.load(open(RESF))
    res.update({"windows": sum(1 for l in open(WIN) if l[0] == ">"), "window_bp": bp,
                "truth_windows": len(truth), "truth_windows_cross_genus": len(xg(truth)), "truth_pairs": len(T_pairs),
                "accuracy": {}})
    for key, r in res["runs"].items():
        inp = r.get("input", WIN)
        ibp = sum(int(l.rstrip("\n").rsplit("|", 1)[1]) for l in open(inp) if l[0] == ">")
        r["input_bp"] = ibp
        r["s_per_gbp"] = r["s"] / ibp * 1e9
        nq = sum(1 for l in open(inp) if l[0] == ">")
        if r.get("queries_done") and r["queries_done"] < nq:      # capped or stopped: time from its own speed
            r["projected_full_s"] = nq / r["queries_per_min"] * 60
            r["s_per_gbp"] = r["projected_full_s"] / ibp * 1e9
        r["projected_complete_atlas_h"] = r["s_per_gbp"] * COMPLETE_BP / 1e9 / 3600
        out = r["output"]
        if r.get("capped") or r.get("stopped") or not os.path.exists(out) or inp != WIN:
            continue
        calls, agg = set(), collections.defaultdict(float)
        if r["tool"] == "aif":
            for l in open(out):
                w, ref, rank, ani, af, th, lr = l.rstrip("\n").split("\t")
                a, ci, st, ln = w.split("|")
                al = float(af) * int(ln)
                if a in Rb and ref in U and float(ani) >= 0.99 and al >= 500:
                    calls.add((f"{a}|{ci}|{st}", ref))
                    agg[(a, ref)] = max(agg[(a, ref)], al)
        else:
            with gzip.open(out, "rt") as fh:
                for l in fh:
                    p = l.rstrip("\n").split("\t")
                    if p[0] == "query" or len(p) < 11:
                        continue
                    w, sg, alen, pid = p[0], p[3], int(p[9]), float(p[10])
                    a = w.split("|")[0]
                    if sg == a or sg not in U or pid < 99.0 or alen < 500:
                        continue
                    calls.add((w.rsplit("|", 1)[0], sg))
                    agg[(a, sg)] = max(agg[(a, sg)], alen)
        res["accuracy"][key] = {"windows": windows(calls), "pairs": pairs(agg)}
    json.dump(res, open(RESF, "w"), indent=1)
    for key, r in res["runs"].items():
        a = res["accuracy"].get(key)
        cpu = f"{r['user_s'] + r['sys_s']:9.0f}" if r.get("user_s") is not None else "        -"
        peak = f"{r['kb'] / 2**20:6.1f}" if r.get("kb") else "     -"
        tag = " (capped)" if r.get("capped") else " (stopped)" if r.get("stopped") else ""
        print(f"{key:24s} {r['s']:9.1f} s{tag}  load {r['load_s']:7.1f} s  CPU {cpu} s  peak {peak} GB  "
              f"projected atlas {r['projected_complete_atlas_h']:8.1f} h" +
              (f"  windows xg R/P {100 * a['windows']['recall_cross_genus']:.0f}/{100 * a['windows']['precision_cross_genus']:.0f}"
               f"  pairs R/P {100 * a['pairs']['recall']:.0f}/{100 * a['pairs']['precision']:.0f}" if a else ""))


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(tuple(sys.argv[2:]) or ("aif", "lexicmap"))
    elif sys.argv[1] == "score":
        score()
    elif sys.argv[1] == "clean":   # remove the SSD copies
        subprocess.run(["rm", "-rf", SSD], check=True)
