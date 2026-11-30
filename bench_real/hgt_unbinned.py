#!/usr/bin/env python3
"""What does a genome catalogue lose? Recent-transfer blocks on contigs that binning left behind.

The atlas (hgt_atlas.py) sees only binned, catalogued genomes: one GTDB representative per species. Mobile elements
are the DNA that moves, and they are also the DNA that binning loses, because plasmids, phages and insertion
sequences have a coverage and composition of their own. So the atlas may undercount exactly the transfers it is
about. Section 7.5 showed the opposite bias of MAGs (fragments of co-occurring organisms ADD spurious sharing);
this asks what they LOSE.

Design. Metagenome assemblies from SPIRE (Schmidt et al., NAR 2024; 99,146 samples, 16 Tbp) are downloaded with all
their MetaBAT2 bins of any quality. A contig of >= 5 kb is BINNED if its id appears in a bin of its own sample and
UNBINNED otherwise: same sample, same sequencing, same assembler, so the two sets differ only in whether binning
kept them. Each contig is cut into 5 kb windows and searched against all 199,923 GTDB R232 representatives with the
atlas's settings.

A contig's own taxonomy is unknown when it is unbinned, so "cross-genus" cannot be defined as in the atlas. Instead a
contig carries a MULTI-GENUS BLOCK when one of its regions matches >= 1 kb at >= 99% identity in representatives of
at least two different GTDB genera: direct evidence of recent sharing that needs no taxonomy for the contig itself.
Reported per habitat and matched on contig length:
  - share of contigs with a multi-genus block, binned against unbinned;
  - share of contigs with no GTDB match at all (what a catalogue search cannot see);
  - genus pairs linked by unbinned contigs that the atlas does not link;
  - gene content of the blocks (hgt_annotate.py classes): mobile elements against housekeeping.

Downloads are untrusted data and stay in data/hgt/spire/raw/; nothing from there is executed.

Stages (data in data/hgt/spire/, results in results_hgt/unbinned/):
  select    SPIRE API -> samples.tsv (per habitat class, capped per study)
  fetch     per sample: assembly, bin list and bin FASTAs, contig depths -> raw/<sample>/
  split     contigs >= 5 kb labelled binned / unbinned -> win/partNNN.fa, contigs.tsv
  search    aif db search of the windows, atlas filter, reduced per contig -> agg/partNNN.tsv.gz
  analyze   -> results_hgt/unbinned/summary.json, blocks.tsv.gz

Usage: /usr/bin/python3 -I bench_real/hgt_unbinned.py <stage>
"""
import collections
import csv
import gzip
import json
import os
import random
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HD = os.path.join(ROOT, "data", "hgt")
SD = os.path.join(HD, "spire")
RAW = os.path.join(SD, "raw")
RES = os.path.join(ROOT, "results_hgt", "unbinned")
AIF = os.path.join(ROOT, "bin", "aif")
DB = os.path.join(ROOT, "data", "gtdb", "aif", "gtdb_0.88.aifd")
API = "https://spire.embl.de/api/v1"
SITE = "https://spire.embl.de"
TOOL = "hgt_unbinned"           # generic client name; no personal details are sent
W, WMIN = 5000, 1000            # window length, shortest contig kept
ANI_P, BP_P = 0.99, 1000        # a match: >= 99% identity over >= 1 kb
OVL = 0.6                       # two partners each covering >= 60% of one window must overlap over >= 20% of it
THREADS = os.environ.get("THREADS", "48")
PER_HABITAT = int(os.environ.get("HGT_UB_N", "15"))
PER_STUDY = 3
MIN_MAGS, MIN_BP, MAX_BP = 10, 50e6, 1.2e9

# SPIRE environment (leaf name of its ontology) -> the atlas's habitat classes
HABITATS = {"gut": ["intestine"], "host_other": ["skin", "mouth", "airways"],
            "engineered": ["wastewater", "built environment"], "marine": ["marine"],
            "freshwater": ["fresh water"], "soil": ["soil"], "sediment": ["sediment"],
            "plant": ["plant host"]}


def get(url, tries=5, binary=False):
    """exceptions carry only strings: a worker's error has to pickle back to the parent pool"""
    last = ""
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": TOOL})
            with urllib.request.urlopen(req, timeout=600) as r:
                return r.read() if binary else r.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as e:
            last = f"HTTP {e.code}"
            if e.code in (400, 401, 403, 404, 410):     # the file is not there; retrying will not help
                raise RuntimeError(f"{last} {url}") from None
        except (urllib.error.URLError, OSError) as e:
            last = type(e).__name__ + ": " + str(e)[:120]
        if i < tries - 1:
            time.sleep(2 * (i + 1))
    raise RuntimeError(f"{last} {url}")


def fetch_to(url, path, spacing=0.4):
    """download to path atomically; skips an existing file"""
    if os.path.exists(path):
        return False
    b = get(url, binary=True)
    with open(path + ".tmp", "wb") as fo:
        fo.write(b)
    os.replace(path + ".tmp", path)
    time.sleep(spacing)
    return True


def select():
    os.makedirs(RAW, exist_ok=True)
    rng = random.Random(11)
    rows, seen = [], set()
    for hab, envs in HABITATS.items():
        cand = []
        for env in envs:
            u = f"{API}/samples?limit=10000&format=tsv&environment={urllib.parse.quote(env)}"
            txt = get(u)
            for r in csv.DictReader(txt.splitlines(), delimiter="\t"):
                try:
                    if (int(r["n_mags"] or 0) >= MIN_MAGS and MIN_BP <= float(r["assembly_bp"] or 0) <= MAX_BP
                            and r["sample_name"] not in seen):
                        r["habitat"], r["environment"] = hab, env
                        cand.append(r)
                except (ValueError, KeyError):
                    continue
            time.sleep(0.6)
        rng.shuffle(cand)
        per_study, keep = collections.Counter(), []
        for r in cand:
            if per_study[r["study"]] >= PER_STUDY:
                continue
            per_study[r["study"]] += 1
            keep.append(r)
            seen.add(r["sample_name"])
            if len(keep) >= PER_HABITAT:
                break
        rows += keep
        print(f"{hab:12s} {len(cand):5d} candidates -> {len(keep):3d} samples, "
              f"{len({r['study'] for r in keep})} studies", flush=True)
    cols = ["sample_name", "habitat", "environment", "study", "assembly_bp", "assembly_n50", "binned_fraction",
            "n_mags", "n_mq_mags", "n_hq_mags", "country", "environmental_package"]
    with open(os.path.join(SD, "samples.tsv.tmp"), "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    os.replace(os.path.join(SD, "samples.tsv.tmp"), os.path.join(SD, "samples.tsv"))
    print(len(rows), "samples;", sum(float(r["assembly_bp"]) for r in rows) / 1e9, "Gbp of assembly", flush=True)


def samples():
    return list(csv.DictReader(open(os.path.join(SD, "samples.tsv")), delimiter="\t"))


def fetch_one(r):
    """one sample: assembly, contig depths, the sample page and every MetaBAT2 bin listed on it"""
    import re
    s = r["sample_name"]
    d = os.path.join(RAW, s)
    os.makedirs(os.path.join(d, "bins"), exist_ok=True)
    done = os.path.join(d, "fetch.done")
    if os.path.exists(done):
        return s, r["habitat"], -1, ""
    t0 = time.time()
    try:
        fetch_to(f"{SITE}/download_assembly/{s}", os.path.join(d, "assembly.fa.gz"), spacing=0.1)
        try:        # coverage is recorded when available; the analysis does not depend on it
            fetch_to(f"{SITE}/download_contig_depths/{s}", os.path.join(d, "depths.tsv.gz"), spacing=0.1)
        except RuntimeError:
            pass
        page = os.path.join(d, "sample.html")
        if not os.path.exists(page):
            open(page + ".tmp", "w").write(get(f"{SITE}/spire/v1/sample/{s}"))
            os.replace(page + ".tmp", page)
        mags = sorted(set(re.findall(r"download_file/(spire_mag_\d+)", open(page).read())))
        for m in mags:
            fetch_to(f"{SITE}/download_file/{m}", os.path.join(d, "bins", m + ".fa.gz"), spacing=0.1)
    except Exception as e:                      # one bad sample must not take the pool down
        return s, r["habitat"], -2, f"{type(e).__name__}: {str(e)[:160]}"
    json.dump({"mags": mags, "habitat": r["habitat"], "study": r["study"], "s": time.time() - t0}, open(done, "w"))
    return s, r["habitat"], len(mags), ""


def fetch():
    """eight samples at a time, each file spaced 0.1 s"""
    import multiprocessing
    S = samples()
    n = 0
    bad = []
    with multiprocessing.Pool(8) as pool:
        for s, hab, nm, err in pool.imap_unordered(fetch_one, S):
            n += 1
            if err:
                bad.append((s, hab, err))
            tag = err if err else ("cached" if nm == -1 else f"{nm:4d} bins")
            print(f"[{n}/{len(S)}] {s} {hab:11s} {tag}", flush=True)
    print(f"done: {len(S) - len(bad)} samples, {len(bad)} failed", flush=True)
    for s, hab, err in bad:
        print("  FAILED", s, hab, err, flush=True)


def read_fa(path):
    """gzipped FASTA -> (id, sequence); ids are the first word of the header"""
    name, buf = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].split(None, 1)[0], []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def split():
    """contigs >= WMIN labelled binned / unbinned, cut into windows"""
    os.makedirs(os.path.join(SD, "win"), exist_ok=True)
    S = samples()
    tab = open(os.path.join(SD, "contigs.tsv.tmp"), "w")
    tab.write("sample\thabitat\tcontig\tlength\tbinned\n")
    fo, nb, part = None, 0, 0
    tot = collections.Counter()
    for r in S:
        s, hab = r["sample_name"], r["habitat"]
        d = os.path.join(RAW, s)
        if not os.path.exists(os.path.join(d, "fetch.done")):
            continue
        binned = set()
        bd = os.path.join(d, "bins")
        for f in sorted(os.listdir(bd)):
            if f.endswith(".fa.gz"):
                binned.update(cid for cid, _ in read_fa(os.path.join(bd, f)))
        for cid, seq in read_fa(os.path.join(d, "assembly.fa.gz")):
            if len(seq) < WMIN:
                continue
            b = int(cid in binned)
            tab.write(f"{s}\t{hab}\t{cid}\t{len(seq)}\t{b}\n")
            tot[(hab, b)] += len(seq)
            if fo is None or nb > 200e6:      # roll between contigs only
                fo and fo.close()
                fo = open(os.path.join(SD, "win", f"part{part:03d}.fa"), "w")
                part, nb = part + 1, 0
            for st in range(0, len(seq), W):
                t = seq[st:st + W]
                if len(t) < WMIN:
                    continue
                fo.write(f">{s}|{cid}|{st}|{len(t)}\n{t}\n")
                nb += len(t)
        print(f"{s} {hab:11s} binned {len(binned):7d} contigs", flush=True)
    fo and fo.close()
    tab.close()
    os.replace(os.path.join(SD, "contigs.tsv.tmp"), os.path.join(SD, "contigs.tsv"))
    for hab in sorted(HABITATS):
        print(f"{hab:12s} binned {tot[(hab, 1)] / 1e6:9.1f} Mbp  unbinned {tot[(hab, 0)] / 1e6:9.1f} Mbp", flush=True)
    print(part, "window files", flush=True)


def reduce_():
    """stdin: filtered aif hits of one part -> per (contig, partner) aligned bases at >= 99%, and per contig the best
    aligned bases at >= 97% ("a close relative exists in GTDB"). Parts break between contigs, so this is exact."""
    al = collections.defaultdict(float)
    best = collections.defaultdict(float)
    wins = collections.defaultdict(set)      # windows of a contig that carry a >= 99% match: its shared region
    pw = collections.defaultdict(dict)       # (contig, partner) -> {window: aligned bases there}
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        if len(f) < 7:
            continue
        w, ref, ani, af = f[0], f[1], float(f[3]), float(f[4])
        s_, cid, st, ln = w.split("|")
        bp = af * int(ln)
        k = s_ + "|" + cid
        if bp >= 500:
            if bp > best[k]:
                best[k] = bp
            if ani >= ANI_P:
                al[(k, ref)] += bp
                wins[k].add(int(st))
                pw[(k, ref)][int(st)] = pw[(k, ref)].get(int(st), 0.0) + bp
    out = sys.stdout
    for (k, ref), v in al.items():
        out.write(f"A\t{k}\t{ref}\t{v:.0f}\t" +
                  ",".join(f"{x}:{pw[(k, ref)][x]:.0f}" for x in sorted(pw[(k, ref)])) + "\n")
    for k, v in best.items():
        out.write(f"B\t{k}\t\t{v:.0f}\n")
    for k, v in wins.items():
        out.write(f"W\t{k}\t\t" + ",".join(str(x) for x in sorted(v)) + "\n")


def search():
    wd, ad = os.path.join(SD, "win"), os.path.join(SD, "agg")
    os.makedirs(ad, exist_ok=True)
    me = os.path.join(ROOT, "bench_real", "hgt_unbinned.py")
    for f in sorted(os.listdir(wd)):
        if not f.endswith(".fa"):
            continue
        out = os.path.join(ad, f.split(".")[0] + ".tsv.gz")
        if os.path.exists(out):
            continue
        t0 = time.time()
        subprocess.run(f"{AIF} db search {DB} {os.path.join(wd, f)} -t {THREADS} -n 128 --max-cand 128 | "
                       f"/usr/bin/python3 -I {os.path.join(ROOT, 'bench_real', 'hgt_atlas.py')} filter | "
                       f"/usr/bin/python3 -I {me} reduce | gzip -1 > {out}.tmp", shell=True, check=True)
        os.replace(out + ".tmp", out)
        n = sum(1 for _ in gzip.open(out, "rt"))
        print(f, n, "rows", f"{time.time() - t0:.0f} s", flush=True)


RANKS = {"genus": 5, "family": 4, "order": 3}
LBINS = [(1000, 2000), (2000, 5000), (5000, 10000), (10000, 20000), (20000, 50000), (50000, 10**9)]


def lbin(n):
    for i, (a, b) in enumerate(LBINS):
        if a <= n < b:
            return i
    return len(LBINS) - 1


def analyze():
    """per contig: partners at >= 99% over >= 1 kb, and how many distinct genera / families / orders they span"""
    os.makedirs(RES, exist_ok=True)
    G = {r["accession"]: [x[3:] for x in r["taxonomy"].split(";")]
         for r in csv.DictReader(open(os.path.join(HD, "genomes.tsv")), delimiter="\t")}
    C = {}
    for r in csv.DictReader(open(os.path.join(SD, "contigs.tsv")), delimiter="\t"):
        C[(r["sample"], r["contig"])] = (r["habitat"], int(r["length"]), int(r["binned"]))
    # aligned bases per (contig, partner), summed over the contig's windows, at >= 99%
    al = collections.defaultdict(lambda: collections.defaultdict(float))
    loose = collections.defaultdict(float)      # best aligned bp at >= 97%: "has a close relative in GTDB"
    shared = {}                                 # contig -> window starts carrying a >= 99% match
    byw = collections.defaultdict(lambda: collections.defaultdict(dict))  # contig -> window -> {partner: bases}
    ad = os.path.join(SD, "agg")
    for f in sorted(os.listdir(ad)):
        if not f.endswith(".tsv.gz"):
            continue
        with gzip.open(os.path.join(ad, f), "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                tag, key, ref, v = f[0], f[1], f[2], f[3]
                s_, cid = key.split("|", 1)
                k = (s_, cid)
                if k not in C:
                    continue
                if tag == "B":
                    loose[k] = max(loose[k], float(v))
                elif tag == "W":
                    shared[k] = v
                elif ref in G:
                    al[k][ref] += float(v)
                    if len(f) > 4 and f[4]:
                        for x in f[4].split(","):
                            st, bp = x.split(":")
                            byw[k][int(st)][ref] = byw[k][int(st)].get(ref, 0.0) + float(bp)
    rows = []
    stat = collections.defaultdict(collections.Counter)     # (habitat, binned, rank) -> counters
    cells = collections.defaultdict(collections.Counter)    # (lbin, binned) -> with / without, same-window test
    cells_any = collections.defaultdict(collections.Counter)   # the weaker whole-contig test, for comparison
    cells_w = collections.defaultdict(collections.Counter)     # same window, overlap not required
    gpairs = {"unbinned": set(), "binned": set()}
    per_sample = collections.defaultdict(collections.Counter)
    for k, (hab, ln, b) in C.items():
        P = {ref: v for ref, v in al.get(k, {}).items() if v >= BP_P}
        taxa = {r_: {tuple(G[ref][:RANKS[r_] + 1]) for ref in P} for r_ in RANKS}
        # same-window test: one 5 kb window matched by two families is a shared region; two families on
        # different windows of the same contig is what a chimeric assembly also looks like
        sw = {r_: 0 for r_ in RANKS}
        ov = {r_: 0 for r_ in RANKS}
        for st, refs in byw.get(k, {}).items():
            wlen = min(W, ln - st)
            keep = [r2 for r2 in refs if r2 in P]
            dom = [r2 for r2 in keep if refs[r2] >= OVL * wlen]
            for r_ in RANKS:
                sw[r_] = max(sw[r_], len({tuple(G[r2][:RANKS[r_] + 1]) for r2 in keep}))
                ov[r_] = max(ov[r_], len({tuple(G[r2][:RANKS[r_] + 1]) for r2 in dom}))
        has_match = bool(P)
        close = loose.get(k, 0) >= 500
        for lab, cond in (("any_match", has_match), ("close_relative", close),
                          ("multi_genus", len(taxa["genus"]) >= 2), ("multi_family", len(taxa["family"]) >= 2),
                          ("multi_order", len(taxa["order"]) >= 2),
                          ("multi_genus_1window", sw["genus"] >= 2), ("multi_family_1window", sw["family"] >= 2),
                          ("multi_order_1window", sw["order"] >= 2),
                          ("multi_genus_overlap", ov["genus"] >= 2), ("multi_family_overlap", ov["family"] >= 2),
                          ("multi_order_overlap", ov["order"] >= 2)):
            stat[(hab, b)][lab] += cond
        stat[(hab, b)]["contigs"] += 1
        stat[(hab, b)]["bp"] += ln
        per_sample[(k[0], b)]["contigs"] += 1
        per_sample[(k[0], b)]["multi_family"] += ov["family"] >= 2
        cells[(lbin(ln), b)]["with"] += ov["family"] >= 2
        cells[(lbin(ln), b)]["without"] += ov["family"] < 2
        cells_w[(lbin(ln), b)]["with"] += sw["family"] >= 2
        cells_w[(lbin(ln), b)]["without"] += sw["family"] < 2
        cells_any[(lbin(ln), b)]["with"] += len(taxa["family"]) >= 2
        cells_any[(lbin(ln), b)]["without"] += len(taxa["family"]) < 2
        if ov["family"] >= 2:
            gs = sorted({G[r2][5] for st, refs in byw.get(k, {}).items()
                         for r2 in refs if r2 in P and refs[r2] >= OVL * min(W, ln - st)})
            for i in range(len(gs)):
                for j in range(i + 1, len(gs)):
                    gpairs["unbinned" if b == 0 else "binned"].add((gs[i], gs[j]))
            top = sorted(P.items(), key=lambda x: -x[1])[:4]
            rows.append("\t".join([k[0], hab, k[1], str(ln), str(b), str(len(P)), str(len(taxa["genus"])),
                                    str(len(taxa["family"])), str(len(taxa["order"])),
                                    ",".join(f"{r_}:{int(v)}" for r_, v in top), shared.get(k, "")]) + "\n")
    with gzip.open(os.path.join(RES, "blocks.tsv.gz.tmp"), "wt") as fo:
        fo.write("sample\thabitat\tcontig\tlength\tbinned\tpartners\tgenera\tfamilies\torders\ttop_partners\t"
                 "shared_windows\n")
        fo.writelines(rows)
    os.replace(os.path.join(RES, "blocks.tsv.gz.tmp"), os.path.join(RES, "blocks.tsv.gz"))

    def mh(cells_):
        num = den = 0.0
        for i in range(len(LBINS)):
            a, b_ = cells_[(i, 0)]["with"], cells_[(i, 0)]["without"]
            c, d = cells_[(i, 1)]["with"], cells_[(i, 1)]["without"]
            n = a + b_ + c + d
            if n > 0:
                num += a * d / n
                den += b_ * c / n
        return num / den if den else float("nan")
    # bootstrap over samples
    S = sorted({k[0] for k in per_sample})
    by_sample = collections.defaultdict(collections.Counter)
    for (s_, b), v in per_sample.items():
        by_sample[s_][("c", b)] += v["contigs"]
        by_sample[s_][("m", b)] += v["multi_family"]
    cells_s = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    for k, (hab, ln, b) in C.items():
        P = {ref: v for ref, v in al.get(k, {}).items() if v >= BP_P}
        nf = 0
        for st, refs in byw.get(k, {}).items():
            nf = max(nf, len({tuple(G[r2][:5]) for r2 in refs if r2 in P and refs[r2] >= OVL * min(W, ln - st)}))
        cells_s[k[0]][(lbin(ln), b)]["with" if nf >= 2 else "without"] += 1
    rng = random.Random(7)
    boots = []
    for _ in range(300):
        acc = collections.defaultdict(collections.Counter)
        for _ in range(len(S)):
            s_ = S[rng.randrange(len(S))]
            for kk, cc in cells_s[s_].items():
                acc[kk]["with"] += cc["with"]
                acc[kk]["without"] += cc["without"]
        boots.append(mh(acc))
    boots = sorted(x for x in boots if x == x)
    ci = [boots[int(0.025 * len(boots))], boots[int(0.975 * len(boots)) - 1]] if boots else None
    atlas = set()
    ap = os.path.join(ROOT, "results_hgt", "all_flankcontig_reciprocal", "pairs.tsv.gz")
    if os.path.exists(ap):
        for r in csv.DictReader(gzip.open(ap, "rt"), delimiter="\t"):
            if r["distance"] != "same genus" and r["query"] in G and r["partner"] in G:
                a_, b_ = G[r["query"]][5], G[r["partner"]][5]
                atlas.add((min(a_, b_), max(a_, b_)))
    out = {"samples": len(S), "contigs": len(C), "length_bins": [list(x) for x in LBINS],
           "mh_unbinned_over_binned_multi_family": mh(cells), "mh_ci": ci,
           "mh_whole_contig_test": mh(cells_any), "mh_same_window_test": mh(cells_w), "overlap_fraction": OVL,
           "by_habitat": {}, "by_length": {}, "atlas_genus_pairs": len(atlas),
           "genus_pairs": {k: {"pairs": len(v), "not_in_atlas": len(v - atlas)} for k, v in gpairs.items()},
           "genus_pairs_unbinned_only": len(gpairs["unbinned"] - gpairs["binned"] - atlas)}
    for (hab, b), c in sorted(stat.items()):
        n = c["contigs"]
        out["by_habitat"].setdefault(hab, {})["unbinned" if b == 0 else "binned"] = {
            "contigs": n, "Mbp": c["bp"] / 1e6,
            **{lab: c[lab] / n for lab in ("any_match", "close_relative", "multi_genus", "multi_family", "multi_order")}}
    for i, (a_, b_) in enumerate(LBINS):
        row = {}
        for b in (0, 1):
            cc = cells[(i, b)]
            t = cc["with"] + cc["without"]
            row["unbinned" if b == 0 else "binned"] = {"contigs": t, "multi_family": cc["with"] / t if t else None}
        out["by_length"][f"{a_}-{b_}"] = row
    json.dump(out, open(os.path.join(RES, "summary.json"), "w"), indent=1)
    print(f"contigs {len(C):,}  MH unbinned/binned (multi-family block) "
          f"{out['mh_unbinned_over_binned_multi_family']:.2f} {['%.2f' % x for x in ci] if ci else ''}")
    for hab, v in out["by_habitat"].items():
        u, b = v.get("unbinned", {}), v.get("binned", {})
        print(f"{hab:12s} unbinned {u.get('contigs', 0):8,} contigs  match {100 * u.get('any_match', 0):5.1f}%  "
              f"multi-fam {100 * u.get('multi_family', 0):5.2f}%   |  binned {b.get('contigs', 0):8,}  "
              f"match {100 * b.get('any_match', 0):5.1f}%  multi-fam {100 * b.get('multi_family', 0):5.2f}%")
    print("genus pairs:", out["genus_pairs"], "| unbinned-only, not in atlas:", out["genus_pairs_unbinned_only"])



MOBILE = {"transposase", "integrase/recombinase", "conjugation / T4SS", "phage"}


def annotate():
    """gene content of the shared regions, binned against unbinned, with background windows of the same contigs"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import multiprocessing
    from hgt_annotate import CLASS_RULES, DIAMOND, KODB, classify, kegg, prodigal
    wd = os.path.join(SD, "annot")
    os.makedirs(wd, exist_ok=True)
    rng = random.Random(3)
    want = collections.defaultdict(list)     # sample -> (kind, binned, habitat, contig, [starts])
    nshared = collections.Counter()
    for r in csv.DictReader(gzip.open(os.path.join(RES, "blocks.tsv.gz"), "rt"), delimiter="\t"):
        if int(r["families"]) < 2 or not r["shared_windows"]:
            continue
        st = [int(x) for x in r["shared_windows"].split(",")]
        want[r["sample"]].append(("R", r["binned"], r["habitat"], r["contig"], st[:6]))
        nshared[r["binned"]] += len(st[:6])
    # background: windows of contigs of the same class without a multi-family block, matched in number per sample
    withblock = {(r["sample"], r["contig"]) for r in
                 csv.DictReader(gzip.open(os.path.join(RES, "blocks.tsv.gz"), "rt"), delimiter="\t")}
    bysample = collections.defaultdict(list)
    for r in csv.DictReader(open(os.path.join(SD, "contigs.tsv")), delimiter="\t"):
        if (r["sample"], r["contig"]) not in withblock and int(r["length"]) >= W:
            bysample[r["sample"]].append(r)
    for s_, lst in bysample.items():
        n = sum(len(x[4]) for x in want.get(s_, []))
        rng.shuffle(lst)
        for r in lst[:n]:
            st = rng.randrange(0, max(1, int(r["length"]) - W + 1))
            want[s_].append(("G", r["binned"], r["habitat"], r["contig"], [st]))
    nch = 48
    fas = [os.path.join(wd, f"c{c:02d}.fa") for c in range(nch)]
    if not all(os.path.exists(f) for f in fas):
        outs = [open(f + ".tmp", "w") for f in fas]
        for i, (s_, lst) in enumerate(sorted(want.items())):
            need = collections.defaultdict(list)
            for kind, b, hab, cid, starts in lst:
                need[cid].append((kind, b, hab, starts))
            for cid, seq in read_fa(os.path.join(RAW, s_, "assembly.fa.gz")):
                for kind, b, hab, starts in need.get(cid, ()):
                    for st in starts:
                        t = seq[st:st + W]
                        if len(t) >= WMIN:
                            o = outs[hash((s_, cid, st)) % nch]
                            o.write(f">{kind}|{b}|{hab}|{s_}|{cid}|{st}\n{t}\n")
            print(f"[{i + 1}/{len(want)}] {s_} extracted", flush=True)
        for o in outs:
            o.close()
        for f in fas:
            os.replace(f + ".tmp", f)
    with multiprocessing.get_context("fork").Pool(24) as pool:
        faas = pool.map(prodigal, fas)
    allp = os.path.join(wd, "proteins.faa")
    if not os.path.exists(allp):
        with open(allp + ".tmp", "w") as fo:
            for f in faas:
                fo.write(open(f).read())
        os.replace(allp + ".tmp", allp)
    hits = os.path.join(wd, "ko.tsv")
    if not os.path.exists(hits):
        subprocess.run([DIAMOND, "blastp", "--db", KODB, "-q", allp, "-o", hits + ".tmp", "--max-target-seqs", "1",
                        "--evalue", "1e-10", "--id", "30", "--query-cover", "50", "-p", THREADS, "--outfmt", "6",
                        "qseqid", "sseqid", "pident", "length", "qlen", "evalue"], check=True, capture_output=True)
        os.replace(hits + ".tmp", hits)
    ko = {}
    for l in open(hits):
        q, s_ = l.split("\t")[:2]
        if q not in ko and "~" in s_:
            ko[q] = s_.split("~")[1]
    names, brite = kegg()
    cnt = collections.defaultdict(collections.Counter)
    for l in open(allp):
        if l[0] != ">":
            continue
        gid = l[1:].split()[0]
        p = gid.rsplit("_", 1)[0].split("|")
        if len(p) < 6:
            continue
        kind, b, hab = p[0], p[1], p[2]
        c = classify(ko.get(gid), names, brite)
        for key in ((kind, b), (kind, b, hab)):
            cnt["|".join(key)][c] += 1
    cls = [c for c, _, _ in CLASS_RULES] + ["other KEGG ortholog", "no KEGG ortholog"]

    def summ(C):
        n = sum(C.values())
        return {"genes": n, "mobile": sum(C[c] for c in MOBILE) / n if n else None,
                "ribosome": C["ribosome / translation"] / n if n else None,
                "resistance": (C["antimicrobial resistance"] + C["metal resistance"]) / n if n else None,
                "classes": {c: C[c] for c in cls}}
    out = {k: summ(v) for k, v in cnt.items()}
    json.dump(out, open(os.path.join(RES, "content.json"), "w"), indent=1)
    LAB = {"R|0": "shared, unbinned", "R|1": "shared, binned", "G|0": "background, unbinned",
           "G|1": "background, binned"}
    for k in ("R|0", "R|1", "G|0", "G|1"):
        v = out.get(k)
        if v:
            print(f"{LAB[k]:22s} genes {v['genes']:8,}  mobile {100 * v['mobile']:5.2f}%  "
                  f"ribosome {100 * v['ribosome']:5.2f}%  resistance {100 * v['resistance']:5.2f}%")


def main():
    {"select": select, "fetch": fetch, "split": split, "search": search, "reduce": reduce_,
     "analyze": analyze, "annotate": annotate}[sys.argv[1]]()


if __name__ == "__main__":
    main()
