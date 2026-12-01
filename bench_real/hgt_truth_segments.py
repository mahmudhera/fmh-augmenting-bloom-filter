#!/usr/bin/env python3
"""C1 and C3 of report_hgt/criterion_plan.md: a segment-level BLAST truth, and a permutation null for it.

The published truth accepts a (window, partner) pair when some megablast HSP line has pident >= 99 over
length >= 500. megablast extends a high-identity core into diverged flanks, emits ONE HSP, and HSP containment
cleanup means the core is never emitted separately - so that truth cannot represent a transfer with diverged
flanks. Measured 2026-12-01: all 144 disputed cross-genus calls re-confirm at >= 99% / >= 500 bp when the block
alone is megablasted.

C1 rebuilds the truth from the alignments themselves. Re-running megablast with `btop` gives, for every HSP,
the match/mismatch/gap state of every alignment column. The MAXIMAL SEGMENT at >= 99% identity is then an
intrinsic property of the alignment, independent of where BLAST chose to start and stop extending, and the
caller and the truth are scored by the same rule.

C3 asks whether those segments mean anything: inside an alignment of L columns with M mismatches, a long
>= 99% stretch can arise purely because mismatches cluster. Permuting the mismatch positions gives the null.
A codon-aware variant permutes within columns of the same index mod 3, preserving the 3-periodicity that
coding sequence produces without any transfer.

Stages (data in data/hgt/validate_complete/blast_btop/, results in results_hgt/):
  blast      re-run the truth megablast with btop and a lower reporting floor
  segments   parse btop -> maximal >= 99% segments -> segment-level truth
  score      rescore every two-stage operating point against the segment truth
  null       C3: permutation and codon-aware permutation null for the observed segments

Usage: /usr/bin/python3 -I bench_real/hgt_truth_segments.py blast ; ... segments ; ... score ; ... null
"""
import collections
import json
import multiprocessing
import os
import random
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
HD = os.path.join(ROOT, "data", "hgt")
VD = os.path.join(HD, "validate_complete")
BD = os.path.join(VD, "blast")            # existing chunks q##.fa and the BLAST db
OD = os.path.join(VD, "blast_btop")       # new btop output
TD = os.path.join(HD, "twostage")
RES = os.path.join(ROOT, "results_hgt")
MM2 = os.path.join(ROOT, "data", "envs", "compare", "bin", "minimap2")
NPROC = 48

ANI_PCT = 99.0          # the identity a segment must reach
BP_MIN = 500            # the published criterion
BP_1KB = 1000           # the criterion criterion_plan.md recommends as primary
PERC_FLOOR = 80         # megablast reporting floor; the published truth used 95 and lost 47 calls to it
MAX_TARGET = 10000


# ---------------------------------------------------------------- btop

def btop_columns(btop):
    """Expand a BTOP string into a list of column states: 1 = identity, 0 = mismatch or gap.

    BTOP is a run-length encoding: digits are runs of identities; every other item is a PAIR of characters,
    query then subject, where '-' marks a gap. Returns (states, qbases) with qbases the query bases consumed
    per column (0 where the query has a gap)."""
    st, qb = [], []
    i, n = 0, len(btop)
    while i < n:
        c = btop[i]
        if c.isdigit():
            j = i
            while j < n and btop[j].isdigit():
                j += 1
            r = int(btop[i:j])
            st.extend([1] * r)
            qb.extend([1] * r)
            i = j
        else:
            q, s = btop[i], btop[i + 1]
            st.append(0)
            qb.append(0 if q == "-" else 1)
            i += 2
    return st, qb


def longest_segment(states, pct=ANI_PCT):
    """Longest run of alignment columns whose identity is >= pct.

    Weight an identity +1 and a non-identity -(pct/(100-pct)); a window has identity >= pct exactly when its
    weights sum to >= 0. The longest such window is the longest i<j with prefix P[i] <= P[j], found in O(n)
    from the decreasing stack of prefix minima. Returns (length_in_columns, start, end)."""
    w_bad = -pct / (100.0 - pct)
    n = len(states)
    P = [0.0] * (n + 1)
    for i, s in enumerate(states):
        P[i + 1] = P[i] + (1.0 if s else w_bad)
    stack = [0]
    for i in range(1, n + 1):
        if P[i] < P[stack[-1]]:
            stack.append(i)
    best, bi, bj = 0, 0, 0
    for j in range(n, -1, -1):
        while stack and P[stack[-1]] <= P[j]:
            i = stack.pop()
            if j - i > best:
                best, bi, bj = j - i, i, j
    return best, bi, bj


# ---------------------------------------------------------------- stage: blast

def blast_chunk(job):
    q, db, out = job
    if os.path.exists(out):
        return out
    subprocess.run(["/usr/bin/blastn", "-task", "megablast", "-query", q, "-db", db, "-evalue", "1e-20",
                    "-max_target_seqs", str(MAX_TARGET), "-perc_identity", str(PERC_FLOOR), "-num_threads", "1",
                    "-outfmt", "6 qseqid sseqid pident length qstart qend btop", "-out", out + ".tmp"],
                   check=True)
    os.replace(out + ".tmp", out)
    return out


def blast():
    os.makedirs(OD, exist_ok=True)
    db = os.path.join(BD, "U")
    chunks = sorted(f for f in os.listdir(BD) if f.startswith("q") and f.endswith(".fa"))
    assert chunks, "query chunks q##.fa not found; run hgt_validate.py blast first"
    jobs = [(os.path.join(BD, c), db, os.path.join(OD, c[:-3] + ".tsv")) for c in chunks]
    todo = sum(1 for _, _, o in jobs if not os.path.exists(o))
    print(f"megablast with btop: {len(jobs)} chunks ({todo} to run), "
          f"-perc_identity {PERC_FLOOR}, -max_target_seqs {MAX_TARGET}", flush=True)
    t0 = time.time()
    with multiprocessing.get_context("fork").Pool(min(NPROC, len(jobs))) as pool:
        for i, _ in enumerate(pool.imap_unordered(blast_chunk, jobs)):
            print(f"  {i + 1}/{len(jobs)} chunks, {time.time() - t0:.0f} s", flush=True)
    el = time.time() - t0
    sz = sum(os.path.getsize(o) for _, _, o in jobs)
    json.dump({"chunks": len(jobs), "wall_s": el, "bytes": sz, "perc_identity": PERC_FLOOR,
               "max_target_seqs": MAX_TARGET}, open(os.path.join(OD, "blast.time"), "w"))
    print(f"done in {el:.0f} s, {sz / 1e6:.0f} MB", flush=True)


# ---------------------------------------------------------------- stage: segments

def _seg_one(args):
    """Best >= 99% segment per (window, partner) over all that pair's HSPs."""
    path, = args
    best = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 7:
            continue
        q, sid, pid, le, qs, qe, btop = f[0], f[1], float(f[2]), int(f[3]), f[4], f[5], f[6]
        st, qb = btop_columns(btop)
        if len(st) != le:
            continue                       # malformed; skip rather than guess
        L, i, j = longest_segment(st)
        if L < BP_MIN:
            continue
        qbases = sum(qb[i:j])
        k = (q.replace("__", "|").rsplit("|", 1)[0], sid.split("__")[0])
        if k not in best or L > best[k][0]:
            best[k] = (L, qbases, le, pid)
    return best


def segments():
    files = sorted(os.path.join(OD, f) for f in os.listdir(OD) if f.endswith(".tsv"))
    print(f"parsing {len(files)} btop chunks", flush=True)
    t0 = time.time()
    best = {}
    with multiprocessing.get_context("fork").Pool(min(NPROC, len(files))) as pool:
        for b in pool.imap_unordered(_seg_one, [(f,) for f in files]):
            for k, v in b.items():
                if k not in best or v[0] > best[k][0]:
                    best[k] = v
    print(f"  {len(best):,} (window, partner) pairs with a >= {ANI_PCT}% segment of >= {BP_MIN} columns"
          f"  [{time.time() - t0:.0f} s]", flush=True)
    with open(os.path.join(VD, "segment_truth.tsv"), "w") as fo:
        fo.write("window\tpartner\tseg_columns\tseg_qbases\thsp_len\thsp_pident\n")
        for (w, r), (L, qb, le, pid) in sorted(best.items()):
            fo.write(f"{w}\t{r}\t{L}\t{qb}\t{le}\t{pid}\n")
    print(f"wrote {os.path.join(VD, 'segment_truth.tsv')}")


# ---------------------------------------------------------------- stage: score

def _load(minbp):
    T = set()
    for line in open(os.path.join(VD, "segment_truth.tsv")).readlines()[1:]:
        w, r, L, qb, le, pid = line.rstrip("\n").split("\t")
        if int(L) >= minbp:
            T.add((w, r))
    return T


def score():
    from hgt_analyze import lca_class
    from hgt_twostage import genomes, truth_set, BP_MIN as _bp
    G = genomes()
    for g in G.values():
        g["tax"] = [x[3:] for x in g["taxonomy"].split(";")]
    Told, U = truth_set(G)
    xg = lambda S: {k for k in S if lca_class(G[k[0].split("|")[0]]["tax"], G[k[1]]["tax"]) >= 1}

    ani = {}
    for line in open(os.path.join(TD, "raw_n512.tsv")):
        w, ref, a, af = line.rstrip("\n").split("\t")
        if w.split("|")[0] == ref:
            continue
        if float(af) * int(w.split("|")[3]) >= _bp:
            k = (w.rsplit("|", 1)[0], ref)
            ani[k] = max(ani.get(k, 0.0), float(a))
    conf = {}
    for line in open(os.path.join(TD, "conf_0.0.tsv")):
        g = line.rstrip("\n").split("\t")
        k = (g[0].rsplit("|", 1)[0], g[1])
        b = int(g[3]) if len(g) > 3 else 0
        if k not in conf or b > conf[k]:
            conf[k] = b

    out = {}
    for lab, T in (("published (whole-HSP, >= 500 bp)", Told),
                   ("segment truth, >= 500 bp", _load(BP_MIN)),
                   ("segment truth, >= 1 kb", _load(BP_1KB))):
        XT = xg(T)
        rows = []
        print(f"\n=== {lab}:  {len(T):,} windows, {len(XT):,} cross-genus")
        print(f"{'screen ANI':>10s} {'calls':>8s} {'xg recall':>10s} {'xg prec':>9s}")
        for t in (0.99, 0.97, 0.95, 0.93, 0.90, 0.0):
            S = {k for k, b in conf.items() if b >= BP_MIN and ani.get(k, 0.0) >= t and k[1] in U}
            xs, xb = xg(S), xg(S) & XT
            r = dict(screen_ani=t, calls=len(S),
                     xg_recall=len(xb) / max(1, len(XT)), xg_prec=len(xb) / max(1, len(xs)))
            rows.append(r)
            print(f"{t:10.2f} {len(S):8,} {100 * r['xg_recall']:9.1f}% {100 * r['xg_prec']:8.1f}%")
        out[lab] = {"truth": len(T), "truth_cross_genus": len(XT), "sweep": rows}
    json.dump(out, open(os.path.join(RES, "twostage_segment_truth.json"), "w"), indent=1)
    print("\nwrote results_hgt/twostage_segment_truth.json")


# ---------------------------------------------------------------- stage: null (C3)

def _null_one(args):
    """Permutation null for one alignment: is the observed >= 99% segment longer than mismatch clustering gives?"""
    states, nperm, seed = args
    obs, _, _ = longest_segment(states)
    n = len(states)
    bad = [i for i, s in enumerate(states) if not s]
    rnd = random.Random(seed)
    ge_u = ge_c = 0
    idx3 = [[i for i in range(n) if i % 3 == m] for m in range(3)]
    bad3 = [[i for i in bad if i % 3 == m] for m in range(3)]
    for _ in range(nperm):
        # uniform: mismatches anywhere
        p = [1] * n
        for i in rnd.sample(range(n), len(bad)):
            p[i] = 0
        if longest_segment(p)[0] >= obs:
            ge_u += 1
        # codon-aware: mismatches stay in their column-mod-3 class, preserving 3-periodicity
        p = [1] * n
        for m in range(3):
            if bad3[m]:
                for i in rnd.sample(idx3[m], len(bad3[m])):
                    p[i] = 0
        if longest_segment(p)[0] >= obs:
            ge_c += 1
    return obs, n, len(bad), ge_u / nperm, ge_c / nperm


CIG = __import__("re").compile(r"(\d+)([=XIDMNSHP])")


def cigar_states(c):
    """Alignment column states from an --eqx CIGAR: 1 = identity ('='), 0 = mismatch or gap ('X','I','D')."""
    st = []
    for n, op in CIG.findall(c):
        n = int(n)
        if op == "=":
            st.extend([1] * n)
        elif op in "XID":
            st.extend([0] * n)
        elif op == "M":          # only if --eqx was not in effect; treat as identity
            st.extend([1] * n)
    return st


def _confirm_seg_one(job):
    """Align one partner genome's candidate windows against it and report the longest >= 99% SEGMENT.

    The old confirm required the whole minimap2 alignment block to be >= 99%, which rejects a near-identical
    core embedded in a more diverged alignment - the same error the whole-HSP truth made. --eqx gives the
    per-column trace, so the segment criterion applies to the caller exactly as it does to the truth."""
    import gzip as _gz
    import shutil as _sh
    ref, path, recs = job
    td = tempfile.mkdtemp(dir=os.path.join(TD, "tmp"))
    try:
        q = os.path.join(td, "q.fa")
        with open(q, "w") as fo:
            for h, s in recs:
                fo.write(f">{h}\n{s}\n")
        r = os.path.join(td, "r.fa")
        with _gz.open(path, "rb") as fi, open(r, "wb") as fo:
            _sh.copyfileobj(fi, fo)
        p = subprocess.run([MM2, "-x", "asm10", "-c", "--eqx", "-N", "50", "-p", "0.0", "--secondary=yes",
                            "-t", "1", r, q], capture_output=True, text=True, check=True)
        best = collections.defaultdict(int)
        for line in p.stdout.splitlines():
            f = line.split("\t")
            if len(f) < 12:
                continue
            cg = None
            for x in f[12:]:
                if x.startswith("cg:Z:"):
                    cg = x[5:]
                    break
            if not cg:
                continue
            L = longest_segment(cigar_states(cg))[0]
            w = f[0]
            if L > best[w]:
                best[w] = L
        return [(w, ref, L) for w, L in best.items() if L >= BP_MIN]
    except subprocess.CalledProcessError:
        return []
    finally:
        import shutil as _s
        _s.rmtree(td, ignore_errors=True)


def confirm_seg():
    """Re-confirm every aif candidate, calling at the SEGMENT criterion on both sides."""
    from hgt_twostage import genomes as _g, windows as _w, BP_MIN as _bp
    G, W = _g(), _w()
    os.makedirs(os.path.join(TD, "tmp"), exist_ok=True)
    by = collections.defaultdict(list)
    for line in open(os.path.join(TD, "raw_n512.tsv")):
        w, ref, a, af = line.rstrip("\n").split("\t")
        if w.split("|")[0] == ref or ref not in G:
            continue
        if float(af) * int(w.split("|")[3]) >= _bp:
            by[ref].append(w)
    jobs = [(ref, G[ref]["path"], [(w, W[w]) for w in ws if w in W]) for ref, ws in by.items()]
    print(f"confirm (segment criterion): {sum(len(j[2]) for j in jobs):,} pairs over {len(jobs):,} genomes",
          flush=True)
    out = os.path.join(TD, "conf_seg.tsv")
    t0, n = time.time(), 0
    with open(out + ".tmp", "w") as fo, multiprocessing.get_context("fork").Pool(40) as pool:
        for i, res in enumerate(pool.imap_unordered(_confirm_seg_one, jobs, chunksize=8)):
            for w, ref, L in res:
                fo.write(f"{w}\t{ref}\t{L}\n")
                n += 1
            if (i + 1) % 5000 == 0:
                print(f"  {i + 1:,}/{len(jobs):,} genomes, {time.time() - t0:.0f} s", flush=True)
    os.replace(out + ".tmp", out)
    el = time.time() - t0
    json.dump({"pairs": sum(len(j[2]) for j in jobs), "genomes": len(jobs), "calls": n, "confirm_s": el},
              open(os.path.join(TD, "conf_seg.time"), "w"))
    print(f"confirm done: {n:,} calls in {el:.0f} s", flush=True)


def _band(pid):
    return ">= 99%" if pid >= 99 else "95-99%" if pid >= 95 else "80-95%"


def null(nperm=200, nmax=250):
    """C3: are the CROSS-GENUS SEGMENT-TRUTH entries longer than mismatch clustering alone produces?

    The segment criterion admits 2,352 cross-genus pairs where the whole-HSP rule admitted 227, and 57% of the
    new ones come from HSPs at 80-95% identity - exactly where a conserved core inside a diverged gene would
    masquerade as a transferred block. Each entry's own alignment is its null: permute the mismatch positions
    and ask how often a segment this long appears. Stratified by the identity of the HSP it came from, since
    that is where the question bites."""
    from hgt_analyze import lca_class
    from hgt_twostage import genomes
    G = genomes()
    for g in G.values():
        g["tax"] = [x[3:] for x in g["taxonomy"].split(";")]
    U = {l[1:].split("|")[0] for l in open(os.path.join(VD, "U.fa")) if l[0] == ">"}
    want = {}
    for line in open(os.path.join(VD, "segment_truth.tsv")).readlines()[1:]:
        w, r, L, qb, le, pid = line.rstrip("\n").split("\t")
        if w.split("|")[0] == r or r not in U:
            continue
        try:
            if lca_class(G[w.split("|")[0]]["tax"], G[r]["tax"]) < 1:
                continue
        except KeyError:
            continue
        want[(w, r)] = _band(float(pid))
    print(f"{len(want):,} cross-genus segment-truth entries", flush=True)

    cols = {}
    for f in sorted(os.listdir(OD)):
        if not f.endswith(".tsv"):
            continue
        for line in open(os.path.join(OD, f)):
            g = line.rstrip("\n").split("\t")
            if len(g) < 7:
                continue
            k = (g[0].replace("__", "|").rsplit("|", 1)[0], g[1].split("__")[0])
            if k not in want:
                continue
            st, _ = btop_columns(g[6])
            if len(st) != int(g[3]):
                continue
            L = longest_segment(st)[0]
            if k not in cols or L > cols[k][0]:
                cols[k] = (L, st)

    rnd = random.Random(11)
    out, res = {}, collections.defaultdict(list)
    for band in (">= 99%", "95-99%", "80-95%"):
        ks = [k for k in cols if want[k] == band]
        tot = len(ks)
        if len(ks) > nmax:
            ks = rnd.sample(ks, nmax)
        jobs = [(cols[k][1], nperm, hash(k) & 0xffffffff) for k in ks]
        print(f"  {band}: {len(jobs)} of {tot} alignments x {nperm} permutations", flush=True)
        with multiprocessing.get_context("fork").Pool(NPROC) as pool:
            for k, r in zip(ks, pool.imap(_null_one, jobs, chunksize=2)):
                res[band].append((k, r))
        out[band] = {"total": tot}
    print(f"\n{'HSP identity':14s} {'n':>5s} {'med seg':>8s} {'med aln':>8s} "
          f"{'beats uniform':>14s} {'beats codon':>13s}")
    for band in (">= 99%", "95-99%", "80-95%"):
        rows = res[band]
        n = len(rows)
        if not n:
            continue
        segs = sorted(r[0] for _, r in rows)
        alns = sorted(r[1] for _, r in rows)
        su = sum(1 for _, r in rows if r[3] < 0.05)
        sc_ = sum(1 for _, r in rows if r[4] < 0.05)
        print(f"{band:14s} {n:5d} {segs[n // 2]:8d} {alns[n // 2]:8d} "
              f"{su:6d} ({100 * su / n:4.1f}%) {sc_:6d} ({100 * sc_ / n:4.1f}%)")
        out[band].update({"n": n, "median_segment": segs[n // 2], "median_alignment": alns[n // 2],
                          "beats_uniform_null": su, "beats_codon_null": sc_, "nperm": nperm,
                          "rows": [{"window": k[0], "partner": k[1], "seg": r[0], "aln": r[1],
                                    "mismatches": r[2], "p_uniform": r[3], "p_codon": r[4]}
                                   for k, r in rows]})
    json.dump(out, open(os.path.join(RES, "segment_null.json"), "w"), indent=1)
    print("\nwrote results_hgt/segment_null.json")


# ---------------------------------------------------------------- C6: widen the benchmark

OD6 = os.path.join(VD, "blast_btop6")
WIN6 = os.path.join(VD, "R_windows.fa")           # all 257,644 windows of all 300 genomes
RAW6 = os.path.join(TD, "raw6_n512.tsv")
CONF6 = os.path.join(TD, "conf_seg6.tsv")
TRUTH6 = os.path.join(VD, "segment_truth6.tsv")


def c6_prep():
    """Query chunks covering every window of R_windows.fa (300 genomes), not the 60-genome subset."""
    os.makedirs(OD6, exist_ok=True)
    recs, nch = [], 48
    for l in open(WIN6):
        if l[0] == ">":
            recs.append([l, ""])
        else:
            recs[-1][1] += l
    print(f"{len(recs):,} windows from "
          f"{len({r[0][1:].split('|')[0] for r in recs})} genomes", flush=True)
    for c in range(nch):
        qf = os.path.join(OD6, f"q{c:02d}.fa")
        if os.path.exists(qf):
            continue
        with open(qf, "w") as fo:
            for i in range(c, len(recs), nch):
                fo.write(recs[i][0].replace("|", "__") + recs[i][1])
    print(f"wrote {nch} chunks to {OD6}", flush=True)


def c6_blast():
    db = os.path.join(BD, "U")
    jobs = [(os.path.join(OD6, f"q{c:02d}.fa"), db, os.path.join(OD6, f"q{c:02d}.tsv")) for c in range(48)]
    todo = sum(1 for _, _, o in jobs if not os.path.exists(o))
    print(f"C6 megablast+btop: {todo} of {len(jobs)} chunks to run", flush=True)
    t0 = time.time()
    with multiprocessing.get_context("fork").Pool(NPROC) as pool:
        for i, _ in enumerate(pool.imap_unordered(blast_chunk, jobs)):
            print(f"  {i + 1}/{len(jobs)}, {time.time() - t0:.0f} s", flush=True)
    sz = sum(os.path.getsize(o) for _, _, o in jobs if os.path.exists(o))
    json.dump({"wall_s": time.time() - t0, "bytes": sz}, open(os.path.join(OD6, "blast.time"), "w"))
    print(f"done in {time.time() - t0:.0f} s, {sz / 1e9:.1f} GB", flush=True)


def c6_segments():
    files = sorted(os.path.join(OD6, f) for f in os.listdir(OD6) if f.endswith(".tsv"))
    t0, best = time.time(), {}
    with multiprocessing.get_context("fork").Pool(NPROC) as pool:
        for b in pool.imap_unordered(_seg_one, [(f,) for f in files]):
            for k, v in b.items():
                if k not in best or v[0] > best[k][0]:
                    best[k] = v
    with open(TRUTH6, "w") as fo:
        fo.write("window\tpartner\tseg_columns\tseg_qbases\thsp_len\thsp_pident\n")
        for (w, r), (L, qb, le, pid) in sorted(best.items()):
            fo.write(f"{w}\t{r}\t{L}\t{qb}\t{le}\t{pid}\n")
    print(f"{len(best):,} pairs with a >= 99% segment of >= {BP_MIN} cols [{time.time() - t0:.0f} s]", flush=True)


def c6_screen(n=512):
    from hgt_twostage import AIF, DB
    if os.path.exists(RAW6):
        print("screen already done", flush=True)
        return
    cmd = (f"/usr/bin/time -f '%e %M' -o {RAW6}.time {AIF} db search {DB} {WIN6} -t 48 -n {n} --max-cand {n} "
           f"| awk -F'\\t' 'NR>1 && $10==\"ok\" {{print $1\"\\t\"$2\"\\t\"$4\"\\t\"$5}}' > {RAW6}.tmp")
    t0 = time.time()
    subprocess.run(cmd, shell=True, check=True)
    os.replace(RAW6 + ".tmp", RAW6)
    print(f"screen {open(RAW6 + '.time').read().strip()}  ({time.time() - t0:.0f} s wall)", flush=True)


def c6_confirm():
    from hgt_twostage import genomes as _g, BP_MIN as _bp
    G = _g()
    W, h = {}, None
    for l in open(WIN6):
        if l[0] == ">":
            h = l[1:].strip()
            W[h] = ""
        else:
            W[h] += l.strip()
    os.makedirs(os.path.join(TD, "tmp"), exist_ok=True)
    by = collections.defaultdict(list)
    for line in open(RAW6):
        w, ref, a, af = line.rstrip("\n").split("\t")
        if w.split("|")[0] == ref or ref not in G:
            continue
        if float(af) * int(w.split("|")[3]) >= _bp:
            by[ref].append(w)
    jobs = [(ref, G[ref]["path"], [(w, W[w]) for w in ws if w in W]) for ref, ws in by.items()]
    print(f"C6 confirm: {sum(len(j[2]) for j in jobs):,} pairs over {len(jobs):,} genomes", flush=True)
    t0, n = time.time(), 0
    with open(CONF6 + ".tmp", "w") as fo, multiprocessing.get_context("fork").Pool(40) as pool:
        for i, res in enumerate(pool.imap_unordered(_confirm_seg_one, jobs, chunksize=8)):
            for w, ref, L in res:
                fo.write(f"{w}\t{ref}\t{L}\n")
                n += 1
            if (i + 1) % 10000 == 0:
                print(f"  {i + 1:,}/{len(jobs):,}, {time.time() - t0:.0f} s", flush=True)
    os.replace(CONF6 + ".tmp", CONF6)
    json.dump({"pairs": sum(len(j[2]) for j in jobs), "genomes": len(jobs), "calls": n,
               "confirm_s": time.time() - t0}, open(CONF6 + ".time", "w"))
    print(f"C6 confirm done: {n:,} calls in {time.time() - t0:.0f} s", flush=True)


def c6_score():
    from hgt_analyze import lca_class
    from hgt_twostage import genomes
    G = genomes()
    for g in G.values():
        g["tax"] = [x[3:] for x in g["taxonomy"].split(";")]
    U = {l[1:].split("|")[0] for l in open(os.path.join(VD, "U.fa")) if l[0] == ">"}
    xg = lambda S: {k for k in S if lca_class(G[k[0].split("|")[0]]["tax"], G[k[1]]["tax"]) >= 1}
    ani, segc = {}, {}
    for line in open(RAW6):
        w, ref, a, af = line.rstrip("\n").split("\t")
        if w.split("|")[0] != ref and float(af) * int(w.split("|")[3]) >= BP_MIN:
            k = (w.rsplit("|", 1)[0], ref)
            ani[k] = max(ani.get(k, 0.0), float(a))
    for line in open(CONF6):
        w, ref, L = line.rstrip("\n").split("\t")
        k = (w.rsplit("|", 1)[0], ref)
        segc[k] = max(segc.get(k, 0), int(L))
    out = {}
    for m in (BP_MIN, BP_1KB):
        T = set()
        for l in open(TRUTH6).readlines()[1:]:
            w, r, L, qb, le, pid = l.rstrip("\n").split("\t")
            if w.split("|")[0] != r and r in U and int(L) >= m:
                T.add((w, r))
        XT = xg(T)
        print(f"\n=== C6 segment truth >= {m} bp: {len(XT):,} cross-genus "
              f"(60-genome run had {'2,352' if m == 500 else '637'})")
        print(f"{'caller':40s} {'xg calls':>9s} {'recall':>8s} {'prec':>8s}")
        rows = {}
        for lab, S in (("two-stage segment rule, screen 0.0", {k for k, L in segc.items() if L >= m}),
                       ("two-stage segment rule, screen 0.90",
                        {k for k, L in segc.items() if L >= m and ani.get(k, 0) >= 0.90})):
            S = {k for k in S if k[1] in U}
            xs, xb = xg(S), xg(S) & XT
            rows[lab] = {"calls": len(xs), "recall": 100 * len(xb) / max(1, len(XT)),
                         "precision": 100 * len(xb) / max(1, len(xs))}
            print(f"{lab:40s} {len(xs):9,} {rows[lab]['recall']:7.1f}% {rows[lab]['precision']:7.1f}%")
        # search-stage ceiling at matched budgets
        order = collections.defaultdict(list)
        for line in open(RAW6):
            w, ref, a, af = line.rstrip("\n").split("\t")
            if w.split("|")[0] != ref:
                order[w.rsplit("|", 1)[0]].append(ref)
        for nn in (128, 512):
            P = {(w, r) for w, l in order.items() for r in l[:nn]}
            cov = 100 * len(xg(P) & XT) / max(1, len(XT))
            rows[f"aif search ceiling, top {nn}"] = {"coverage": cov}
            print(f"{'aif search ceiling, top ' + str(nn):40s} {'':9s} {cov:7.1f}%")
        out[f">= {m} bp"] = {"truth_cross_genus": len(XT), "rows": rows}
    json.dump(out, open(os.path.join(RES, "c6_segment_scores.json"), "w"), indent=1)
    print("\nwrote results_hgt/c6_segment_scores.json")


def main():
    a = sys.argv[1]
    {"blast": blast, "segments": segments, "score": score, "confirm_seg": confirm_seg,
     "c6_prep": c6_prep, "c6_blast": c6_blast, "c6_segments": c6_segments, "c6_screen": c6_screen,
     "c6_confirm": c6_confirm, "c6_score": c6_score,
     "null": lambda: null(*(int(x) for x in sys.argv[2:]))}[a]()


if __name__ == "__main__":
    main()
