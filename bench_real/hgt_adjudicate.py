#!/usr/bin/env python3
"""Adjudicate EVERY cross-genus call from the full-candidate confirm run, so precision is measured on the
same footing at every screen threshold.

For each call the published truth rejects, take minimap2's own >= 99% block, cut that sub-sequence out of
the query window and megablast IT against the partner genome with the truth's own settings. A block the
truth missed only because megablast extended it into diverged flanks (dropping the HSP below 99%, or below
the -perc_identity 95 reporting floor) is confirmed here.

Grouped by partner genome: each assembly is decompressed and indexed once.
"""
import collections
import gzip
import multiprocessing
import os
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = "/usr1/mrahmanh/fmh-and-bloom-filter"
sys.path.insert(0, os.path.join(ROOT, "bench_real"))
from hgt_analyze import lca_class                              # noqa: E402
from hgt_twostage import genomes, truth_set, TD, WIN, MM2      # noqa: E402

G = genomes()
for g in G.values():
    g["tax"] = [x[3:] for x in g["taxonomy"].split(";")]
T, U = truth_set(G)
xg = lambda S: {k for k in S if lca_class(G[k[0].split("|")[0]]["tax"], G[k[1]]["tax"]) >= 1}

conf = {}
for line in open(os.path.join(TD, "conf_0.0.tsv")):
    g = line.rstrip("\n").split("\t")
    k = (g[0].rsplit("|", 1)[0], g[1])
    b = int(g[3]) if len(g) > 3 else 0
    if b >= 500 and g[1] in U and (k not in conf or b > conf[k]):
        conf[k] = b
DISPUTED = sorted(xg(set(conf)) - xg(T))

seq, h = {}, None
for l in open(WIN):
    if l[0] == ">":
        h = l[1:].strip()
        seq[h] = ""
    else:
        seq[h] += l.strip()
key = {k.rsplit("|", 1)[0]: k for k in seq}


def job(args):
    ref, ws = args
    td = tempfile.mkdtemp(dir=os.path.join(TD, "tmp"))
    out = []
    try:
        r = os.path.join(td, "r.fa")
        with gzip.open(G[ref]["path"], "rb") as fi, open(r, "wb") as fo:
            shutil.copyfileobj(fi, fo)
        q = os.path.join(td, "q.fa")
        with open(q, "w") as fo:
            for w in ws:
                fo.write(f">{key[w]}\n{seq[key[w]]}\n")
        p = subprocess.run([MM2, "-x", "asm5", "-c", "-N", "50", "-p", "0.0", "--secondary=yes", "-t", "1", r, q],
                           capture_output=True, text=True, check=True)
        blocks = collections.defaultdict(list)
        for line in p.stdout.splitlines():
            f = line.split("\t")
            if len(f) < 12:
                continue
            m, blen = int(f[9]), int(f[10])
            if blen and m / blen >= 0.99 and m >= 500:
                blocks[f[0].rsplit("|", 1)[0]].append((m, int(f[2]), int(f[3]), m / blen))
        # one piece FASTA for this genome: all disputed blocks at once
        pf = os.path.join(td, "p.fa")
        meta = {}
        with open(pf, "w") as fo:
            for w in ws:
                if not blocks.get(w):
                    continue
                m, qs, qe, mid = max(blocks[w])
                nm = w.replace("|", "__")
                meta[nm] = (w, qe - qs, mid)
                fo.write(f">{nm}\n{seq[key[w]][qs:qe]}\n")
        if not meta:
            return [(w, ref, 0, 0, 0.0, "no mm2 block") for w in ws]
        o = subprocess.run(["/usr/bin/blastn", "-task", "megablast", "-query", pf, "-subject", r,
                            "-evalue", "1e-20", "-perc_identity", "95", "-num_threads", "1",
                            "-outfmt", "6 qseqid pident length"],
                           capture_output=True, text=True, check=True).stdout
        best = collections.defaultdict(int)
        for line in o.splitlines():
            qid, pi, le = line.split("\t")
            if float(pi) >= 99.0:
                best[qid] = max(best[qid], int(le))
        seen = set()
        for nm, (w, plen, mid) in meta.items():
            seen.add(w)
            b99 = best.get(nm, 0)
            out.append((w, ref, plen, b99, mid,
                        "BLAST confirms the block" if b99 >= 500 else "BLAST rejects the block"))
        for w in ws:
            if w not in seen:
                out.append((w, ref, 0, 0, 0.0, "no mm2 block"))
        return out
    except subprocess.CalledProcessError as e:
        return [(w, ref, 0, 0, 0.0, f"error {e.returncode}") for w in ws]
    finally:
        shutil.rmtree(td, ignore_errors=True)


if __name__ == "__main__":
    os.makedirs(os.path.join(TD, "tmp"), exist_ok=True)
    by = collections.defaultdict(list)
    for w, ref in DISPUTED:
        by[ref].append(w)
    jobs = sorted(by.items())
    print(f"adjudicating {len(DISPUTED):,} disputed cross-genus calls over {len(jobs):,} partner genomes",
          flush=True)
    t0 = time.time()
    res = []
    with multiprocessing.get_context("fork").Pool(40) as pool:
        for i, r in enumerate(pool.imap_unordered(job, jobs, chunksize=4)):
            res.extend(r)
            if (i + 1) % 500 == 0:
                print(f"  {i + 1:,}/{len(jobs):,} genomes, {time.time() - t0:.0f} s", flush=True)
    c = collections.Counter(r[5] for r in res)
    n = sum(c.values())
    print(f"\ndone in {time.time() - t0:.0f} s")
    for v, k in c.most_common():
        print(f"  {k:6,}  ({100 * k / n:5.1f}%)  {v}")
    with open(os.path.join(ROOT, "results_hgt", "twostage_adjudicate_all.tsv"), "w") as fo:
        fo.write("window\tpartner\tblock_bp\tblast_confirmed_bp\tmm2_identity\tverdict\n")
        for r in sorted(res):
            fo.write("\t".join(str(x) for x in r) + "\n")
    print("wrote results_hgt/twostage_adjudicate_all.tsv")
