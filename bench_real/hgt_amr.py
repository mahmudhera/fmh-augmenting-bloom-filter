#!/usr/bin/env python3
"""Where do the resistance genes of gut pathogens come from? Recent reservoirs across the bacterial tree.

The atlas holds one genome per species, so a pathogen is one reference strain, usually poor in acquired resistance.
Here the queries are pathogen STRAINS: the 10,158 isolate genomes of the gut catalogue (UHGG v3), among them about
6,000 of priority pathogens (WHO 2024 and 2017 lists, CDC 2019 threats). Their resistance genes are called against
NCBI's Reference Gene Catalog (the AMRFinderPlus database: core AMR genes, point-mutation entries left out) with
DIAMOND at >= 90% identity over >= 90% of the reference, as AMRFinderPlus does for protein matches. A 5 kb window
centred on each gene, and random 5 kb windows of the same genomes as background, are searched with aif against all
199,923 GTDB R232 representatives with the atlas's settings. A partner is a representative of ANOTHER genus sharing
>= 1 kb of the window at >= 99% identity (the atlas criterion for recent transfer); the query's own genus is found
from the best hits of its background windows, so the two taxonomies (UHGG's and R232) need not agree by name.

Stages (data in data/hgt/amr/, results in results_hgt/amr/):
  select       isolate table with pathogen labels                        -> isolates.tsv
  proteins     Prokka CDS of every isolate translated from its GFF        -> prot/cNNN.faa.gz, contigs.tsv
  diamond      core AMR proteins of the catalogue; DIAMOND blastp         -> amr.dmnd, amr_hits.tsv
  windows      gene-centred and background windows                        -> win/wNN.fa, windows.tsv
  validate     calls against MGnify's AMRFinderPlus on species representatives -> results_hgt/amr/validate_calls.json
  search       aif db search of the windows, atlas filter                 -> hits.tsv
  analyze      partners, habitats, gene families                          -> results_hgt/amr/routes.json, partners.tsv.gz

Usage: /usr/bin/python3 -I bench_real/hgt_amr.py <stage>
"""
import collections
import csv
import gzip
import json
import multiprocessing
import os
import random
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HD = os.path.join(ROOT, "data", "hgt")
AD = os.path.join(HD, "amr")
RAW = os.path.join(AD, "raw")            # downloaded NCBI files (data only)
U = os.path.join(ROOT, "data", "uhgg3")
RES = os.path.join(ROOT, "results_hgt", "amr")
AIF = os.path.join(ROOT, "bin", "aif")
DB = os.path.join(ROOT, "data", "gtdb", "aif", "gtdb_0.88.aifd")
DIAMOND = os.path.join(ROOT, "data", "envs", "compare", "bin", "diamond")
THREADS = os.environ.get("THREADS", "32")
W, WMIN, NBG = 5000, 1000, 10          # window, shortest window, background windows per genome
ID_MIN, COV_MIN = 90.0, 90.0
ANI_P, BP_P = 0.99, 1000               # partner: >= 99% over >= 1 kb
REL_F, REL_N = 0.05, 3                 # relative: matches >= 5% (and >= 3) of a species' background windows at >= 95%
COMPLETE = ("Complete Genome", "Chromosome")
NCHUNK = 128

# UHGG v3 species name (last lineage field) -> pathogen label. WHO bacterial priority pathogens 2024 (critical,
# high, medium), WHO 2017 (Campylobacter, Helicobacter pylori), CDC 2019 threats (Clostridioides difficile).
# UHGG v3 names Escherichia coli "ECMA0423 sp047199055" (3,736 isolates; placed with E. coli by the analysis).
PATHOGENS = {
    "s__ECMA0423 sp047199055": "Escherichia coli", "s__Klebsiella pneumoniae": "Klebsiella pneumoniae",
    "s__Klebsiella variicola": "Klebsiella pneumoniae complex", "s__Klebsiella quasipneumoniae": "Klebsiella pneumoniae complex",
    "s__Enterobacter hormaechei_C": "Enterobacter cloacae complex", "s__Enterobacter cloacae": "Enterobacter cloacae complex",
    "s__Enterobacter cloacae_M": "Enterobacter cloacae complex", "s__Enterobacter kobei": "Enterobacter cloacae complex",
    "s__Enterobacter roggenkampii": "Enterobacter cloacae complex", "s__Enterobacter ludwigii": "Enterobacter cloacae complex",
    "s__Citrobacter freundii": "other Enterobacterales", "s__Klebsiella oxytoca": "other Enterobacterales",
    "s__Klebsiella michiganensis": "other Enterobacterales", "s__Klebsiella aerogenes": "other Enterobacterales",
    "s__Serratia nevei": "other Enterobacterales", "s__Proteus mirabilis": "other Enterobacterales",
    "s__Morganella morganii": "other Enterobacterales", "s__Providencia alcalifaciens": "other Enterobacterales",
    "s__Salmonella enterica": "Salmonella enterica", "s__Acinetobacter baumannii": "Acinetobacter baumannii",
    "s__Pseudomonas aeruginosa": "Pseudomonas aeruginosa", "s__Enterococcus_B faecium": "Enterococcus faecium",
    "s__Enterococcus faecalis": "Enterococcus faecalis", "s__Staphylococcus aureus": "Staphylococcus aureus",
    "s__Neisseria gonorrhoeae": "Neisseria gonorrhoeae", "s__Streptococcus agalactiae": "Streptococcus agalactiae",
    "s__Streptococcus pneumoniae": "Streptococcus pneumoniae", "s__Streptococcus pyogenes": "Streptococcus pyogenes",
    "s__Haemophilus influenzae": "Haemophilus influenzae", "s__Campylobacter_D jejuni": "Campylobacter",
    "s__Campylobacter_D coli": "Campylobacter", "s__Helicobacter pylori_BU": "Helicobacter pylori",
    "s__Helicobacter pylori_C": "Helicobacter pylori", "s__Clostridioides difficile": "Clostridioides difficile",
}
BASES = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES)
         for k, c in enumerate(BASES)}
RC = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def isolates():
    return list(csv.DictReader(open(os.path.join(AD, "isolates.tsv")), delimiter="\t"))


def select():
    os.makedirs(AD, exist_ok=True)
    cols = ["Genome", "Lineage", "Species_rep", "Genome_accession", "Study_accession", "Country", "Length",
            "N_contigs", "Completeness", "Contamination"]
    n = 0
    with open(os.path.join(AD, "isolates.tsv.tmp"), "w") as fo:
        fo.write("\t".join(cols + ["species", "pathogen"]) + "\n")
        for r in csv.DictReader(open(os.path.join(U, "meta", "genomes-all_metadata.tsv")), delimiter="\t"):
            if r["Genome_type"] != "Isolate":
                continue
            sp = r["Lineage"].split(";")[-1]
            fo.write("\t".join([r[c] for c in cols] + [sp, PATHOGENS.get(sp, "")]) + "\n")
            n += 1
    os.replace(os.path.join(AD, "isolates.tsv.tmp"), os.path.join(AD, "isolates.tsv"))
    P = collections.Counter(r["pathogen"] for r in isolates())
    print(n, "isolates;", sum(v for k, v in P.items() if k), "of priority pathogens:", dict(P.most_common()))


def read_gff(g):
    """GFF of one catalogue genome -> CDS [(contig, start0, end, strand)], {contig: sequence}"""
    cds, seqs, name, buf = [], {}, None, []
    with gzip.open(os.path.join(U, "gff", g + ".gff.gz"), "rt") as fh:
        fasta = False
        for line in fh:
            if fasta:
                if line[0] == ">":
                    if name:
                        seqs[name] = "".join(buf)
                    name, buf = line[1:].split()[0], []
                else:
                    buf.append(line.strip())
                continue
            if line.startswith("##FASTA"):
                fasta = True
                continue
            if line[0] == "#":
                continue
            f = line.split("\t", 8)
            if len(f) >= 8 and f[2] == "CDS":
                cds.append((f[0], int(f[3]) - 1, int(f[4]), f[6]))
    if name:
        seqs[name] = "".join(buf)
    return cds, seqs


def translate(s):
    p = "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
    return ("M" + p[1:] if p else p).rstrip("*")


def prot_chunk(job):
    k, genomes = job
    out = os.path.join(AD, "prot", f"c{k:03d}.faa.gz")
    if os.path.exists(out):
        return k, None
    rows = []
    with gzip.open(out + ".tmp", "wt", compresslevel=1) as fo:
        for g in genomes:
            cds, seqs = read_gff(g)
            for c, s0, e, st in cds:
                s = seqs[c][s0:e].upper()
                if st == "-":
                    s = s.translate(RC)[::-1]
                p = translate(s)
                if len(p) >= 30:
                    fo.write(f">{g}|{c}|{s0}|{e}|{st}\n{p}\n")
            rows += [f"{g}\t{c}\t{len(v)}\n" for c, v in seqs.items()]
    os.replace(out + ".tmp", out)
    return k, rows


def proteins():
    os.makedirs(os.path.join(AD, "prot"), exist_ok=True)
    gs = [r["Genome"] for r in isolates()]
    jobs = [(k, gs[k::NCHUNK]) for k in range(NCHUNK)]
    ct = os.path.join(AD, "contigs.tsv")
    with multiprocessing.Pool(int(THREADS)) as pool, open(ct + ".tmp", "a") as fo:
        for k, rows in pool.imap_unordered(prot_chunk, jobs):
            if rows:
                fo.writelines(rows)
            print("chunk", k, flush=True)
    os.replace(ct + ".tmp", ct)


def amr_catalog():
    """core AMR genes (type AMR, subtype AMR: no point-mutation entries) by protein accession"""
    cat = {}
    for r in csv.DictReader(open(os.path.join(RAW, "ReferenceGeneCatalog.txt")), delimiter="\t"):
        if r["type"] == "AMR" and r["subtype"] == "AMR" and r["scope"] == "core":
            for a in (r["refseq_protein_accession"], r["genbank_protein_accession"]):
                if a:
                    cat[a] = {"gene": r["allele"] or r["gene_family"], "family": r["gene_family"], "class": r["class"],
                              "subclass": r["subclass"], "product": r["product_name"]}
    return cat


def diamond():
    cat = amr_catalog()
    fa = os.path.join(AD, "amr_core.faa")
    n = 0
    with open(fa, "w") as fo:
        keep = False
        for line in open(os.path.join(RAW, "AMRProt.fa")):
            if line[0] == ">":
                acc = line[1:].split("|")[0]
                keep = acc in cat
                if keep:
                    fo.write(f">{acc}\n")
                    n += 1
            elif keep:
                fo.write(line)
    print(n, "core AMR proteins", flush=True)
    db = os.path.join(AD, "amr")
    subprocess.run([DIAMOND, "makedb", "--in", fa, "-d", db, "--quiet"], check=True)
    out = os.path.join(AD, "amr_hits.tsv")
    with open(out + ".tmp", "w") as fo:
        for f in sorted(os.listdir(os.path.join(AD, "prot"))):
            if not f.endswith(".faa.gz"):
                continue
            r = subprocess.run([DIAMOND, "blastp", "-q", os.path.join(AD, "prot", f), "-d", db, "--id", str(ID_MIN),
                                "--subject-cover", str(COV_MIN), "-k", "1", "-p", THREADS, "--quiet", "-f", "6",
                                "qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"],
                               check=True, capture_output=True, text=True)
            fo.write(r.stdout)
            print(f, r.stdout.count("\n"), "hits", flush=True)
    os.replace(out + ".tmp", out)


def win_genome(job):
    g, genes, seed = job
    cds, seqs = read_gff(g)
    rng = random.Random(seed)
    out = []
    for c, s0, e, st, info in genes:
        L = len(seqs[c])
        if L < WMIN:
            continue
        a = max(0, min((s0 + e) // 2 - W // 2, L - W))
        s = seqs[c][a:a + W]
        out.append(("amr", f"{g}|{c.rsplit('_', 1)[1]}|{a}|{len(s)}", s, info, f"{s0}-{e}"))
    long = [(c, len(v)) for c, v in seqs.items() if len(v) >= W]
    tot = sum(n for _, n in long)
    busy = collections.defaultdict(list)
    for c, s0, e, *_ in genes:
        busy[c].append((s0, e))
    tries = 0
    nb = 0
    while long and nb < NBG and tries < 200:
        tries += 1
        x = rng.randrange(tot)
        for c, n in long:
            if x < n:
                break
            x -= n
        a = min(x, n - W)
        if any(s0 < a + W and e > a for s0, e in busy[c]):
            continue
        busy[c].append((a, a + W))
        out.append(("bg", f"{g}|{c.rsplit('_', 1)[1]}|{a}|{W}", seqs[c][a:a + W], "", ""))
        nb += 1
    return out


def windows():
    cat = amr_catalog()
    genes = collections.defaultdict(list)
    for line in open(os.path.join(AD, "amr_hits.tsv")):
        q, s, pid, ln, ql, sl, ev, bs = line.rstrip("\n").split("\t")
        g, c, s0, e, st = q.split("|")
        i = cat[s]
        genes[g].append((c, int(s0), int(e), st, "\t".join([i["gene"], i["family"], i["class"], i["subclass"], pid])))
    os.makedirs(os.path.join(AD, "win"), exist_ok=True)
    gs = [r["Genome"] for r in isolates()]
    jobs = [(g, genes.get(g, []), k) for k, g in enumerate(gs)]
    tab = open(os.path.join(AD, "windows.tsv.tmp"), "w")
    tab.write("window\tkind\tgene\tfamily\tclass\tsubclass\tpident\tcds\n")
    fo, nw, part = None, 0, 0
    with multiprocessing.Pool(int(THREADS)) as pool:
        for rows in pool.imap(win_genome, jobs, chunksize=8):
            for kind, h, s, info, pos in rows:
                if fo is None or nw >= 100000:
                    fo and fo.close()
                    fo = open(os.path.join(AD, "win", f"w{part:02d}.fa"), "w")
                    part += 1
                    nw = 0
                fo.write(f">{h}\n{s}\n")
                nw += 1
                tab.write(f"{h}\t{kind}\t{info if info else chr(9) * 4}\t{pos}\n")
    fo and fo.close()
    tab.close()
    os.replace(os.path.join(AD, "windows.tsv.tmp"), os.path.join(AD, "windows.tsv"))
    print(part, "window files", flush=True)


def search():
    out = os.path.join(AD, "hits.tsv")
    fs = sorted(f for f in os.listdir(os.path.join(AD, "win")) if f.endswith(".fa"))
    with open(out + ".tmp", "w") as fo:
        for f in fs:
            r = subprocess.run(f"{AIF} db search {DB} {os.path.join(AD, 'win', f)} -t {THREADS} -n 128 --max-cand 128 | "
                               f"/usr/bin/python3 -I {os.path.join(ROOT, 'bench_real', 'hgt_atlas.py')} filter",
                               shell=True, check=True, capture_output=True, text=True)
            fo.write(r.stdout)
            print(f, r.stdout.count("\n"), "hits", flush=True)
    os.replace(out + ".tmp", out)

def validate():
    """my calls against MGnify's AMRFinderPlus calls (core AMR genes) on the isolates that are species representatives:
    both annotate the same Prokka CDS, so calls are matched by CDS coordinates"""
    reps = [r["Genome"] for r in isolates() if r["Genome"] == r["Species_rep"]]
    mine = collections.defaultdict(dict)
    for line in open(os.path.join(AD, "amr_hits.tsv")):
        q = line.split("\t", 2)
        g, c, s0, e, st = q[0].split("|")
        mine[g][(c, int(s0) + 1, int(e))] = q[1]
    cat = amr_catalog()
    tp = fp = fn = 0
    fam_ok = 0
    miss = collections.Counter()
    extra = collections.Counter()
    for g in reps:
        theirs = {}
        with gzip.open(os.path.join(U, "gff", g + ".gff.gz"), "rt") as fh:
            for line in fh:
                if line.startswith("##FASTA"):
                    break
                if "amrfinderplus_scope=core" in line and "element_type=AMR;element_subtype=AMR" in line:
                    f = line.split("\t")
                    sym = re.search(r"amrfinderplus_gene_symbol=([^;]*)", f[8]).group(1)
                    theirs[(f[0], int(f[3]), int(f[4]))] = sym
        M = mine.get(g, {})
        for k, sym in theirs.items():
            if k in M:
                tp += 1
                fam = cat[M[k]]["family"]
                fam_ok += sym == cat[M[k]]["gene"] or sym.startswith(fam.rstrip("_fam")) or fam.startswith(sym)
            else:
                fn += 1
                miss[sym] += 1
        for k, a in M.items():
            if k not in theirs:
                fp += 1
                extra[cat[a]["gene"]] += 1
    res = {"species_rep_isolates": len(reps), "both": tp, "mgnify_only": fn, "mine_only": fp,
           "recall_vs_amrfinderplus": tp / max(1, tp + fn), "precision_vs_amrfinderplus": tp / max(1, tp + fp),
           "same_gene_family": fam_ok / max(1, tp), "top_missed": miss.most_common(15), "top_extra": extra.most_common(15)}
    os.makedirs(RES, exist_ok=True)
    json.dump(res, open(os.path.join(RES, "validate_calls.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if not k.startswith("top")}))
    print("missed", res["top_missed"][:10])
    print("extra", res["top_extra"][:10])


RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
DIST = {4: "same family", 3: "same order", 2: "same class", 1: "same phylum", 0: "same domain", -1: "different domain"}


def analyze():
    """partners of gene-centred and background windows; routes by pathogen, gene family, partner habitat and taxon"""
    os.makedirs(RES, exist_ok=True)
    I = {r["Genome"]: r for r in isolates()}
    R = {r["accession"]: r for r in csv.DictReader(open(os.path.join(HD, "genomes.tsv")), delimiter="\t")}
    tax = {a: [x[3:] for x in r["taxonomy"].split(";")] for a, r in R.items()}
    win = collections.defaultdict(list)
    for r in csv.DictReader(open(os.path.join(AD, "windows.tsv")), delimiter="\t"):
        win[r["window"]].append(r)
    hits = collections.defaultdict(list)
    for line in open(os.path.join(AD, "hits.tsv")):
        q, ref, rank, ani, af, theta, lr = line.rstrip("\n").split("\t")
        hits[q].append((ref, float(ani), float(af) * int(q.rsplit("|", 1)[1])))
    # placement in R232: the representative most often hit at >= 95% over >= 70% of a background window
    vote = collections.defaultdict(collections.Counter)
    for q, rows in win.items():
        if rows[0]["kind"] != "bg":
            continue
        g = q.split("|")[0]
        for ref, ani, al in hits.get(q, ()):
            if ani >= 0.95 and al >= 0.7 * int(q.rsplit("|", 1)[1]):
                vote[g][ref] += 1
    place = {g: c.most_common(1)[0][0] for g, c in vote.items() if c}
    placed_species = collections.Counter((I[g]["pathogen"] or "other", " ".join(tax[r][6:7])) for g, r in place.items())
    # R232 splits some species complexes across genera (Escherichia coli lies in Escherichia, ECMA0423, G047199095,
    # G047199115 and, as "Enterobacter flexneri_A", in Enterobacter), so a genus name alone does not tell a relative
    # from a transfer partner. Per catalogue species: the home representative and genus are the most common
    # placement; a RELATIVE is a representative matching >= REL_F of the species' background windows at >= 95% over
    # >= 70% of the window (complex members match 19-84%, representatives of other genera almost all < 1%).
    sp_of = lambda g: I[g]["species"]
    nbg = collections.Counter()
    fbg = collections.defaultdict(collections.Counter)
    for q, rows in win.items():
        if rows[0]["kind"] != "bg":
            continue
        g = q.split("|")[0]
        nbg[sp_of(g)] += 1
        for ref in {ref for ref, ani, al in hits.get(q, ()) if ani >= 0.95 and al >= 0.7 * int(q.rsplit("|", 1)[1])}:
            fbg[sp_of(g)][ref] += 1
    relatives = {sp: {ref for ref, n in c.items() if n >= max(REL_N, REL_F * nbg[sp])} for sp, c in fbg.items()}
    home_rep, home_genus = {}, {}
    for sp in {sp_of(g) for g in place}:
        c = collections.Counter(place[g] for g in place if sp_of(g) == sp)
        cg = collections.Counter(tax[place[g]][5] for g in place if sp_of(g) == sp)
        home_genus[sp] = cg.most_common(1)[0][0]
        home_rep[sp] = next(r for r, _ in c.most_common() if tax[r][5] == home_genus[sp])
    relof = collections.defaultdict(set)
    for sp, rs in relatives.items():
        if sp in home_genus:
            for r in rs:
                relof[r].add(home_genus[sp])
    glab = lambda r: next(iter(relof[r])) if len(relof.get(r, ())) == 1 else tax[r][5]

    def lca(a, b):
        for i in range(6, -1, -1):
            if tax[a][:i + 1] == tax[b][:i + 1]:
                return i
        return -1
    group = lambda g: I[g]["pathogen"] or "other isolates"
    rows_out = []
    per = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    fam = collections.defaultdict(lambda: {"copies": 0, "shared": 0, "shared_isolate": 0, "shared_complete": 0,
                                           "xphylum_complete": 0,
                                           "genera_complete": collections.Counter(), "genera": collections.Counter(),
                                           "habitats": collections.Counter(), "pathogens": collections.Counter(),
                                           "class": ""})
    links = collections.defaultdict(set)        # (pathogen group, partner habitat) -> {(family, partner)}
    gen_links = collections.defaultdict(set)    # (pathogen group, partner genus) -> {family}
    partner_reps = {"amr": collections.defaultdict(set), "bg": collections.defaultdict(set)}
    partner_iso = {(k, c, t): set() for k in ("amr", "bg") for c in ("pathogens", "other isolates")
                   for t in ("isolate", "complete")}
    br_c = collections.defaultdict(lambda: {"pathogens": set(), "families": set(), "partners": set()})
    gen_reps = collections.defaultdict(set)     # (pathogen group, partner genus) -> {partner}
    for q, rows in win.items():
        g = q.split("|")[0]
        if g not in place:
            continue
        kind = rows[0]["kind"]
        sp = sp_of(g)
        home, rel = home_rep[sp], relatives.get(sp, set())
        P = [(ref, ani, al) for ref, ani, al in hits.get(q, ()) if ani >= ANI_P and al >= BP_P and ref in R and
             ref not in rel and tax[ref][5] != home_genus[sp] and lca(home, ref) < 5]
        Pi = [x for x in P if R[x[0]]["category"] == "isolate"]
        Pc = [x for x in Pi if R[x[0]]["assembly_level"] in COMPLETE]
        Pf = [x for x in P if lca(home, x[0]) < 4]
        grp = group(g)
        for k in ("all", grp) if grp != "other isolates" else ("other isolates",):
            c = per[k][kind]
            c["windows"] += len(rows) if kind == "amr" else 1
            c["shared"] += (len(rows) if kind == "amr" else 1) * bool(P)
            c["shared_isolate"] += (len(rows) if kind == "amr" else 1) * bool(Pi)
            c["shared_family"] += (len(rows) if kind == "amr" else 1) * bool(Pf)
            c["shared_complete"] += (len(rows) if kind == "amr" else 1) * bool(Pc)
            c["xphylum_complete"] += (len(rows) if kind == "amr" else 1) * any(lca(home, x[0]) < 1 for x in Pc)
        for ref, ani, al in P:
            partner_reps[kind][grp].add(ref)
        for ref, ani, al in Pi:
            partner_iso[(kind, "other isolates" if grp == "other isolates" else "pathogens", "isolate")].add(ref)
        for ref, ani, al in Pc:
            partner_iso[(kind, "other isolates" if grp == "other isolates" else "pathogens", "complete")].add(ref)
        if kind != "amr":
            continue
        for r in rows:
            if grp == "other isolates":
                continue
            F = fam[r["family"]]
            F["class"] = r["class"]
            F["copies"] += 1
            F["shared"] += bool(P)
            F["shared_isolate"] += bool(Pi)
            F["shared_complete"] += bool(Pc)
            F["xphylum_complete"] += any(lca(home, x[0]) < 1 for x in Pc)
            for ref, ani, al in Pc:
                F["genera_complete"][glab(ref)] += 1
                if grp != "other isolates":
                    b = br_c[glab(ref)]
                    b["pathogens"].add(grp)
                    b["families"].add(r["family"])
                    b["partners"].add(ref)
            F["pathogens"][grp] += 1
            for ref, ani, al in Pi:
                F["genera"][glab(ref)] += 1
                F["habitats"][R[ref]["habitat"]] += 1
                links[(grp, R[ref]["habitat"])].add((r["family"], ref))
                gen_links[(grp, glab(ref))].add(r["family"])
                gen_reps[(grp, glab(ref))].add(ref)
            for ref, ani, al in P:
                rows_out.append("\t".join([q, g, grp, " ".join(tax[home][5:7]), r["gene"], r["family"], r["class"], ref,
                                           glab(ref), tax[ref][4], tax[ref][1], R[ref]["category"], R[ref]["habitat"],
                                           DIST[lca(home, ref)] if lca(home, ref) < 5 else "same genus",
                                           f"{ani:.4f}", str(int(al))]) + "\n")
    with gzip.open(os.path.join(RES, "partners.tsv.gz.tmp"), "wt") as fo:
        fo.write("window\tgenome\tpathogen\thome_species\tgene\tfamily\tclass\tpartner\tpartner_genus\tpartner_family\t"
                 "partner_phylum\tpartner_category\tpartner_habitat\tdistance\tani\taligned_bp\n")
        fo.writelines(rows_out)
    os.replace(os.path.join(RES, "partners.tsv.gz.tmp"), os.path.join(RES, "partners.tsv.gz"))
    # habitat reference: the habitats of all R232 isolate representatives
    href = collections.Counter(r["habitat"] for r in R.values() if r["category"] == "isolate")
    out = {"isolates": len(I), "placed": len(place), "placement": {f"{a}|{b}": n for (a, b), n in placed_species.most_common(60)},
           "groups": {k: {kk: dict(vv) for kk, vv in v.items()} for k, v in per.items()},
           "genomes": dict(collections.Counter(group(g) for g in place)) | {"all": sum(1 for g in place if I[g]["pathogen"])},
           "families": {}, "habitat_links": {}, "genus_links": {}, "habitat_reference_isolates": dict(href),
           "partner_reps": {k: {g: len(s) for g, s in v.items()} for k, v in partner_reps.items()},
           "relative_fraction": REL_F, "home": {sp: {"genus": home_genus[sp], "rep": home_rep[sp],
                                                     "relatives": sorted(" ".join(tax[r][5:7]) for r in relatives.get(sp, ()))}
                                                for sp in home_genus if sp in PATHOGENS}}
    for f, F in sorted(fam.items(), key=lambda x: -x[1]["shared_isolate"]):
        out["families"][f] = {"class": F["class"], "copies": F["copies"], "shared": F["shared"],
                              "shared_isolate": F["shared_isolate"], "partner_genera": len(F["genera"]),
                              "shared_complete": F["shared_complete"], "partner_genera_complete": len(F["genera_complete"]),
                              "xphylum_complete": F["xphylum_complete"],
                              "top_genera_complete": F["genera_complete"].most_common(8),
                              "top_genera": F["genera"].most_common(8), "habitats": dict(F["habitats"]),
                              "pathogens": dict(F["pathogens"])}
    for (gname, h), sset in links.items():
        out["habitat_links"].setdefault(gname, {})[h] = {"links": len(sset), "families": len({x[0] for x in sset}),
                                                          "partners": len({x[1] for x in sset})}
    for (gname, gen), fset in gen_links.items():
        out["genus_links"].setdefault(gname, {})[gen] = {"families": sorted(fset), "partners": len(gen_reps[(gname, gen)])}
    known = {"gut", "host_other", "food", "engineered", "marine", "plant", "extreme", "subsurface", "freshwater", "soil",
             "sediment"}
    def refw(complete):
        byphy = collections.defaultdict(collections.Counter)
        for a, r in R.items():
            if r["category"] == "isolate" and r["habitat"] in known and (not complete or r["assembly_level"] in COMPLETE):
                byphy[tax[a][1]][r["habitat"]] += 1
        return {ph: {h: v / sum(c.values()) for h, v in c.items()} for ph, c in byphy.items()}
    EXPW = {"isolate": refw(False), "complete": refw(True)}

    def enrich(S, tier):
        expw = EXPW[tier]
        K = [a for a in S if R[a]["habitat"] in known]

        def ratio(sample):
            o, e = collections.Counter(R[a]["habitat"] for a in sample), collections.Counter()
            for a in sample:
                for h, v in expw[tax[a][1]].items():
                    e[h] += v
            return o, e
        o, e = ratio(K)
        rng = random.Random(1)
        boot = [ratio([rng.choice(K) for _ in K]) for _ in range(500)]
        res = {"partners": len(S), "known_habitat": len(K), "habitats": {}}
        for h in sorted(known, key=lambda h: -o[h]):
            b = sorted(bo[h] / be[h] for bo, be in boot if be[h])
            res["habitats"][h] = {"observed": o[h], "expected": e[h], "ratio": o[h] / e[h] if e[h] else None,
                                  "ci": [b[int(0.025 * len(b))], b[int(0.975 * len(b)) - 1]] if b else None}
        return res
    out["habitat_enrichment"] = {f"{k}|{c}|{t}": enrich(S, t) for (k, c, t), S in partner_iso.items() if S}
    out["bridges_complete"] = sorted(({"genus": g, "pathogens": sorted(v["pathogens"]), "families": len(v["families"]),
                                       "partners": len(v["partners"])} for g, v in br_c.items()),
                                     key=lambda x: (-len(x["pathogens"]), -x["families"]))[:40]
    # bridge genera: partner genera that share resistance genes with the most pathogen groups
    br = collections.defaultdict(lambda: {"pathogens": set(), "families": set(), "partners": set()})
    for (gname, gen), fset in gen_links.items():
        if gname != "other isolates":
            br[gen]["pathogens"].add(gname)
            br[gen]["families"] |= fset
            br[gen]["partners"] |= gen_reps[(gname, gen)]
    out["bridges"] = sorted(({"genus": g, "pathogens": sorted(v["pathogens"]), "families": len(v["families"]),
                              "partners": len(v["partners"])} for g, v in br.items()),
                            key=lambda x: (-len(x["pathogens"]), -x["families"]))[:40]
    out["links"] = {gname: sum(len(v) for (g2, h), v in links.items() if g2 == gname) for gname in {g for g, h in links}}
    json.dump(out, open(os.path.join(RES, "routes.json"), "w"), indent=1)
    print(f"placed {len(place)} of {len(I)} isolates")
    for k, v in sorted(per.items(), key=lambda x: -x[1]["amr"]["windows"]):
        a, b = v["amr"], v["bg"]
        if not a["windows"] or not b["windows"]:
            continue
        print(f"{k:30s} AMR genes {a['windows']:6d}  cross-genus {100 * a['shared'] / a['windows']:5.1f}% "
              f"(isolate partner {100 * a['shared_isolate'] / a['windows']:5.1f}%, complete "
              f"{100 * a['shared_complete'] / a['windows']:5.1f}% vs bg {100 * b['shared_complete'] / b['windows']:5.2f}%, other family "
              f"{100 * a['shared_family'] / a['windows']:5.1f}%)  background {100 * b['shared'] / b['windows']:5.2f}% "
              f"({100 * b['shared_isolate'] / b['windows']:5.2f}%)")
    for f, F in list(out["families"].items())[:25]:
        print(f"{f:22s} {F['class'][:18]:18s} copies {F['copies']:6d} shared(isolate) {F['shared_isolate']:6d} "
              f"genera {F['partner_genera']:3d} {F['top_genera'][:4]}")


def main():
    st = sys.argv[1]
    {"select": select, "proteins": proteins, "diamond": diamond, "windows": windows, "search": search,
     "validate": validate, "analyze": analyze}[st]()


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    main()
