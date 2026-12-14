#!/usr/bin/env python3
"""Extend the HGT atlas habitat / odds-ratio analysis to BacDive (branch bacdive-habitats).

Plan: report_hgt/bacdive_plan.md. The GTDB baseline this is contrasted against is frozen in Section 11 there.

BacDive (DSMZ) curates ~97,000 bacterial and archaeal strains with a three-level controlled vocabulary for
isolation source (Cat1/Cat2/Cat3) and measured physiology (oxygen tolerance, growth temperature, Gram stain,
sporulation, motility, halophily, risk group). Our habitat classes come from keyword rules over NCBI free text,
and ~23,500 of 38,398 isolate representatives have no usable class. BacDive can fill part of that gap with
curated labels, and supplies physiology as a second set of exposures for the same Mantel-Haenszel machinery.

API v2 (api.bacdive.dsmz.de), no registration required since February 2026, 100 strain IDs per fetch call,
CC BY 4.0. There is no bulk dump, so the whole ID space is walked in blocks of 100 (~1,800 calls), which is far
cheaper than ~39,000 reverse lookups by assembly accession and also returns the physiology fields.

Downloads are untrusted data: they land in their own directory, are parsed with `python3 -I`, and nothing is
executed from there.

Stages:
  fetch    walk the BacDive ID space, store gzipped blocks        data/bacdive/raw/block_*.json.gz
  index    flatten the blocks into one strain table               data/bacdive/strains.tsv.gz
  link     match BacDive strains to GTDB representatives          results_hgt/bacdive/link.tsv
  labels   crosswalk Cat1/2/3 onto our 11 habitat classes         data/hgt/genomes_bacdive.tsv
  concord  NCBI-derived class vs BacDive class where both exist   results_hgt/bacdive/concord.json
  features pair contingency tables, marginal + adjusted odds      results_hgt/bacdive/features.json

Usage: /usr/bin/python3 -I bench_real/hgt_bacdive.py <stage>
"""
import concurrent.futures
import gzip
import json
import os
import random
import sys
import threading
import time
import urllib.error
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BD = os.path.join(ROOT, "data", "bacdive")
RAW = os.path.join(BD, "raw")
RES = os.path.join(ROOT, "results_hgt", "bacdive")
HD = os.path.join(ROOT, "data", "hgt")

API = "https://api.bacdive.dsmz.de/v2/fetch/"
UA = "aif-hgt-atlas/1.0 (research script)"   # generic: no personal details are ever sent
BLOCK = 100              # the API's hard limit on IDs per call
MAXID = 182000           # probed: IDs are dense to ~175,000 and empty by 180,000
WORKERS = 4              # small pool; the server, not politeness, is the bottleneck (~10 s per call)
PAUSE = 0.3              # per worker, so the aggregate stays gentle
RETRIES = 5


def get(url, timeout=120):
    """One polite GET with exponential backoff. Returns parsed JSON or None on a hard failure."""
    delay = 2.0
    for attempt in range(RETRIES):
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as fh:
                return json.loads(fh.read().decode("utf-8", "replace"))
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504):
                time.sleep(delay + random.random())
                delay *= 2
                continue
            if e.code == 404:
                return {"count": 0, "results": {}}
            sys.stderr.write(f"  HTTP {e.code} on {url[:90]}\n")
            return None
        except Exception as e:                                    # network hiccup, truncated read, bad JSON
            sys.stderr.write(f"  {type(e).__name__} on {url[:90]} (attempt {attempt + 1})\n")
            time.sleep(delay + random.random())
            delay *= 2
    return None


def block_path(lo):
    return os.path.join(RAW, f"block_{lo:07d}.json.gz")


_lock = threading.Lock()
_state = {"done": 0, "strains": 0, "fail": 0, "t0": 0.0, "todo": 0}


def _one_block(lo):
    """Fetch and store one block of BLOCK ids. Returns the number of strains it held."""
    p = block_path(lo)
    ids = ";".join(str(i) for i in range(lo, min(lo + BLOCK, MAXID + 1)))
    d = get(API + ids)
    if d is None:
        with _lock:
            _state["fail"] += 1
        return 0
    n = d.get("count", 0) or 0
    tmp = f"{p}.{os.getpid()}.{threading.get_ident()}.tmp"
    with gzip.open(tmp, "wt", compresslevel=6) as fo:
        json.dump(d, fo)
    os.replace(tmp, p)
    with _lock:
        _state["done"] += 1
        _state["strains"] += n
        if _state["done"] % 50 == 0:
            el = time.time() - _state["t0"]
            rate = _state["done"] / el if el else 0
            left = (_state["todo"] - _state["done"]) / rate if rate else 0
            sys.stdout.write(f"  {_state['done']:>5,d}/{_state['todo']:,} blocks  "
                             f"{_state['strains']:>7,d} new strains  {el:6.0f} s elapsed  "
                             f"{left / 60:5.1f} min left\n")
            sys.stdout.flush()
    time.sleep(PAUSE)
    return n


def fetch():
    """Fetch the whole ID space in blocks of BLOCK, WORKERS at a time. Resumable."""
    os.makedirs(RAW, exist_ok=True)
    todo, have, kept = [], 0, 0
    for lo in range(1, MAXID + 1, BLOCK):
        p = block_path(lo)
        if os.path.exists(p):
            try:
                with gzip.open(p, "rt") as fh:
                    kept += json.load(fh).get("count", 0) or 0
                have += 1
                continue
            except Exception:
                os.remove(p)                                       # truncated by an interrupted run
        todo.append(lo)
    _state.update(t0=time.time(), todo=len(todo))
    print(f"fetch: {have:,} blocks already on disk ({kept:,} strains), {len(todo):,} to go, "
          f"{WORKERS} workers", flush=True)
    if todo:
        with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as ex:
            list(ex.map(_one_block, todo))
    sz = sum(os.path.getsize(os.path.join(RAW, f)) for f in os.listdir(RAW) if f.startswith("block_"))
    total = kept + _state["strains"]
    print(f"fetch done: {total:,} strains in {have + _state['done']:,} blocks, {sz / 1e9:.2f} GB, "
          f"{_state['fail']} failed blocks, {time.time() - _state['t0']:.0f} s", flush=True)
    json.dump({"strains": total, "blocks": have + _state["done"], "bytes": sz, "failed": _state["fail"]},
              open(os.path.join(BD, "fetch.json"), "w"), indent=1)


# ------------------------------------------------------------------ index

def aslist(v):
    """BacDive gives a bare dict when there is one reference and a list when there are several."""
    if v is None:
        return []
    return v if isinstance(v, list) else [v]


def vote(values):
    """Most frequent non-empty value among the references; ties broken by first seen."""
    vals = [str(v).strip() for v in values if v not in (None, "", "not determined")]
    if not vals:
        return ""
    best, bn = "", 0
    for v in dict.fromkeys(vals):
        n = vals.count(v)
        if n > bn:
            best, bn = v, n
    return best


def numrange(s):
    """'30' -> 30.0; '20-30' -> 25.0; '' -> None."""
    s = str(s).replace("–", "-").strip()
    try:
        if "-" in s.lstrip("-"):
            a, b = s.lstrip("-").split("-")[:2]
            return (float(a) + float(b)) / 2.0
        return float(s)
    except Exception:
        return None


OXY = [("facultative", "facultative"), ("microaerophil", "microaerophile"), ("aerotolerant", "anaerobe"),
       ("obligate aerobe", "aerobe"), ("obligate anaerobe", "anaerobe"), ("anaerobe", "anaerobe"),
       ("aerobe", "aerobe")]


def oxyclass(s):
    s = s.lower()
    for pat, cls in OXY:
        if pat in s:
            return cls
    return ""


def tempclass(t):
    if t is None:
        return ""
    if t < 20:
        return "psychro"
    if t < 45:
        return "meso"
    if t < 80:
        return "thermo"
    return "hyperthermo"


COLS = ["bacdive_id", "domain", "phylum", "class", "order", "family", "genus", "species", "full_name",
        "type_strain", "gca", "taxid_strain", "taxid_species", "dsm", "cats", "sample_type", "country",
        "continent", "oxygen", "temp", "temp_class", "gram", "motility", "spore", "biosafety", "nacl_max",
        "gc_bacdive"]


def parse_record(rec):
    g = rec.get("General") or {}
    nt = rec.get("Name and taxonomic classification") or {}
    mor = rec.get("Morphology") or {}
    cul = rec.get("Culture and growth conditions") or {}
    phy = rec.get("Physiology and metabolism") or {}
    iso = rec.get("Isolation, sampling and environmental information") or {}
    saf = rec.get("Interaction and safety") or {}
    seq = rec.get("Sequence information") or {}

    r = {c: "" for c in COLS}
    r["bacdive_id"] = g.get("BacDive-ID", "")
    for k in ("domain", "phylum", "class", "order", "family", "genus", "species"):
        r[k] = nt.get(k, "") or ""
    r["full_name"] = nt.get("full scientific name", "") or ""
    r["type_strain"] = nt.get("type strain", "") or ""
    r["dsm"] = g.get("DSM-Number", "") or ""

    # NCBI tax ids, by matching level
    for e in aslist(g.get("NCBI tax id")):
        lvl, tid = e.get("Matching level", ""), e.get("NCBI tax id", "")
        if lvl == "strain" and not r["taxid_strain"]:
            r["taxid_strain"] = tid
        elif lvl == "species" and not r["taxid_species"]:
            r["taxid_species"] = tid

    # genome assembly accessions, version stripped
    accs = []
    for e in aslist(seq.get("Genome sequences")):
        a = str(e.get("INSDC accession", "") or "").split(".")[0]
        if a.startswith(("GCA_", "GCF_")) and a not in accs:
            accs.append(a)
    r["gca"] = ";".join(accs)
    r["gc_bacdive"] = vote([e.get("GC-content", "") for e in aslist(seq.get("GC content"))])

    # isolation: the controlled three-level vocabulary, plus the free-text sample type
    cats = []
    for e in aslist(iso.get("isolation source categories")):
        t = "|".join((e.get("Cat1", "") or "", e.get("Cat2", "") or "", e.get("Cat3", "") or ""))
        if t.strip("|") and t not in cats:
            cats.append(t)
    r["cats"] = ";".join(cats)
    isol = aslist(iso.get("isolation"))
    r["sample_type"] = vote([e.get("sample type", "") for e in isol])
    r["country"] = vote([e.get("country", "") for e in isol])
    r["continent"] = vote([e.get("continent", "") for e in isol])

    # physiology
    r["oxygen"] = oxyclass(vote([e.get("oxygen tolerance", "") for e in aslist(phy.get("oxygen tolerance"))]))
    r["spore"] = vote([e.get("spore formation", "") for e in aslist(phy.get("spore formation"))])
    r["gram"] = vote([e.get("gram stain", "") for e in aslist(mor.get("cell morphology"))])
    r["motility"] = vote([e.get("motility", "") for e in aslist(mor.get("cell morphology"))])
    r["biosafety"] = vote([e.get("biosafety level", "") for e in aslist(saf.get("risk assessment"))])

    # growth temperature: optima preferred over mere growth
    opt = [numrange(e.get("temperature", "")) for e in aslist(cul.get("culture temp"))
           if e.get("type") == "optimum"]
    opt = [t for t in opt if t is not None]
    if not opt:
        opt = [numrange(e.get("temperature", "")) for e in aslist(cul.get("culture temp"))
               if str(e.get("growth", "")).lower() in ("positive", "yes")]
        opt = [t for t in opt if t is not None]
    if opt:
        opt.sort()
        t = opt[len(opt) // 2]
        r["temp"], r["temp_class"] = f"{t:.1f}", tempclass(t)

    # halophily: the highest NaCl concentration at which growth was positive
    best = None
    for e in aslist(phy.get("halophily")):
        if str(e.get("salt", "")).upper() != "NACL":
            continue
        if str(e.get("growth", "")).lower() not in ("positive", "yes"):
            continue
        c = numrange(str(e.get("concentration", "")).replace("%", ""))
        if c is not None and (best is None or c > best):
            best = c
    if best is not None:
        r["nacl_max"] = f"{best:g}"
    return r


def index():
    """Flatten every fetched block into one strain table."""
    import glob
    t0 = time.time()
    out = os.path.join(BD, "strains.tsv.gz")
    n = 0
    with gzip.open(out + ".tmp", "wt", compresslevel=6) as fo:
        fo.write("\t".join(COLS) + "\n")
        for f in sorted(glob.glob(os.path.join(RAW, "block_*.json.gz"))):
            try:
                with gzip.open(f, "rt") as fh:
                    d = json.load(fh)
            except Exception as e:
                sys.stderr.write(f"  unreadable {os.path.basename(f)}: {type(e).__name__}\n")
                continue
            res = d.get("results") or {}
            for rec in (res.values() if isinstance(res, dict) else res):
                if not isinstance(rec, dict):
                    continue
                r = parse_record(rec)
                if not r["bacdive_id"]:
                    continue
                fo.write("\t".join(str(r[c]).replace("\t", " ").replace("\n", " ") for c in COLS) + "\n")
                n += 1
    os.replace(out + ".tmp", out)
    print(f"index: {n:,} strains -> {out} in {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ link

GTDB_COLS = ["accession", "ncbi_genbank_assembly_accession", "ncbi_strain_identifiers", "ncbi_taxid",
             "ncbi_species_taxid", "ncbi_organism_name", "gtdb_taxonomy", "gc_percentage",
             "gtdb_type_designation_ncbi_taxa", "ncbi_genome_category", "gtdb_representative"]


def gtdb_reps():
    """Representative accession (no GB_/RS_ prefix) -> the metadata columns we need."""
    import csv as _csv
    out = {}
    for f in ("bac120_metadata.tsv.gz", "ar53_metadata.tsv.gz"):
        with gzip.open(os.path.join(ROOT, "data", "gtdb", f), "rt") as fh:
            rd = _csv.DictReader(fh, delimiter="\t")
            for r in rd:
                if r.get("gtdb_representative") not in ("t", "True", "TRUE"):
                    continue
                acc = r["accession"][3:] if r["accession"][:3] in ("GB_", "RS_") else r["accession"]
                out[acc] = {c: r.get(c, "") for c in GTDB_COLS}
    return out


def dsm_numbers(s):
    """Pull DSM / DSMZ numbers out of a free-text strain-identifier string."""
    import re
    return {m.group(1) for m in re.finditer(r"\bDSMZ?[ \-]?(\d{1,6})\b", s or "", re.I)}


def norm_species(genus, species):
    return f"{(genus or '').strip()} {(species or '').strip()}".strip().lower()


def link():
    """Match BacDive strains to GTDB representatives by four keys, in precedence order."""
    import csv as _csv
    import collections as _c
    t0 = time.time()
    os.makedirs(RES, exist_ok=True)
    reps = gtdb_reps()
    print(f"GTDB representatives: {len(reps):,}", flush=True)

    # our current habitat classes, so the yield can be split into "new label" and "already had one"
    hab = {}
    with open(os.path.join(HD, "genomes.tsv")) as fh:
        for r in _csv.DictReader(fh, delimiter="\t"):
            hab[r["accession"]] = (r["habitat"], r["category"])

    # ---- indexes over the GTDB side
    by_acc, by_dsm, by_taxid, by_species_type = {}, _c.defaultdict(list), {}, _c.defaultdict(list)
    for acc, r in reps.items():
        by_acc[acc.split(".")[0]] = acc
        gb = (r["ncbi_genbank_assembly_accession"] or "").split(".")[0]
        if gb.startswith("GC"):
            by_acc.setdefault(gb, acc)
        for d in dsm_numbers(r["ncbi_strain_identifiers"]):
            by_dsm[d].append(acc)
        if r["ncbi_taxid"]:
            by_taxid.setdefault(r["ncbi_taxid"], acc)
        if "type strain of species" in (r["gtdb_type_designation_ncbi_taxa"] or ""):
            sp = (r["gtdb_taxonomy"] or "").split(";s__")[-1].strip().lower()
            if sp:
                by_species_type[sp].append(acc)

    # ---- walk the BacDive table
    rows = []
    keys = _c.Counter()
    claimed = {}
    with gzip.open(os.path.join(BD, "strains.tsv.gz"), "rt") as fh:
        for s in _csv.DictReader(fh, delimiter="\t"):
            hit, key = None, ""
            for a in s["gca"].split(";"):
                a = a.split(".")[0]
                if a and a in by_acc:
                    hit, key = by_acc[a], "assembly"
                    break
            if hit is None and s["taxid_strain"] and s["taxid_strain"] in by_taxid:
                hit, key = by_taxid[s["taxid_strain"]], "taxid"
            if hit is None and s["dsm"]:
                c = by_dsm.get(str(s["dsm"]), [])
                if len(c) == 1:
                    hit, key = c[0], "dsm"
            if hit is None and s["type_strain"] == "yes":
                c = by_species_type.get(norm_species(s["genus"], s["species"]), [])
                if len(c) == 1:
                    hit, key = c[0], "name"
            if hit is None:
                continue
            # one representative keeps the match found by the strongest key
            rank = {"assembly": 0, "taxid": 1, "dsm": 2, "name": 3}
            if hit in claimed and rank[claimed[hit]] <= rank[key]:
                continue
            claimed[hit] = key
            s["accession"], s["key"] = hit, key
            rows.append(s)

    out = {}
    for s in rows:
        out[s["accession"]] = s
    for s in out.values():
        keys[s["key"]] += 1

    # ---- yield, split by whether we already had a usable habitat class
    cats_ok = {a: s for a, s in out.items() if s["cats"]}
    stat = _c.Counter()
    for a, s in out.items():
        h, cat = hab.get(a, ("unknown", "?"))
        had = h not in ("unknown", "other", "")
        stat[(cat, "linked", had)] += 1
        if s["cats"]:
            stat[(cat, "with_cats", had)] += 1

    path = os.path.join(RES, "link.tsv")
    cols = ["accession", "key"] + COLS
    with open(path, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for a in sorted(out):
            fo.write("\t".join(str(out[a].get(c, "")) for c in cols) + "\n")

    summary = {
        "gtdb_representatives": len(reps),
        "bacdive_linked": len(out),
        "by_key": dict(keys),
        "with_categories": len(cats_ok),
        "isolate_linked": sum(v for (c, w, h), v in stat.items() if c == "isolate" and w == "linked"),
        "isolate_with_cats": sum(v for (c, w, h), v in stat.items() if c == "isolate" and w == "with_cats"),
        "isolate_with_cats_new_label": sum(v for (c, w, h), v in stat.items()
                                           if c == "isolate" and w == "with_cats" and not h),
        "isolate_with_cats_had_label": sum(v for (c, w, h), v in stat.items()
                                           if c == "isolate" and w == "with_cats" and h),
        "by_category": {f"{c}|{w}|{'had_label' if h else 'no_label'}": v for (c, w, h), v in sorted(stat.items())},
    }
    json.dump(summary, open(os.path.join(RES, "link.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1), flush=True)
    print(f"link: {len(out):,} representatives -> {path} in {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ labels

# BacDive Cat1|Cat2|Cat3 -> the atlas's 11 habitat classes. Ordered: the first rule that matches any of a
# strain's category tuples wins, which is the same semantics as HABITAT_RULES in hgt_atlas.py. #Condition and
# #Climate describe conditions rather than places, so they are consulted only as a fallback (CONDITION_RULES).
CAT_RULES = [
    ("gut", r"#(Gastrointestinal tract|Feces|Stool|Rumen|Intestin|Colon|Caecum|Cecum|Dung|Manure)"),
    ("plant", r"#Host\|#Plants|#Host Body-Site\|#Plant|#(Rhizosphere|Phyllosphere|Root \(Rhizome\)|Leaf|"
              r"Fruit \(Seed\)|Herbaceous plants|Tree|Algae)"),
    ("host_other", r"^#(Infection|Host Body-Site|Host Body Product)\||^#Host\|#(Human|Mammals|Birds|Fish|"
                   r"Reptilia|Amphibia|Arthropoda|Mollusca|Nematoda|Annelida|Porifera|Cnidaria|Invertebrates|"
                   r"Other Animals|Vertebrates)"),
    ("food", r"#Food production|#(Fermented|Dairy|Beverage|Meat|Cheese|Milk)"),
    ("engineered", r"^#Engineered\|#(Waste|Biodegradation|Industrial|Contamination|Built environment|"
                   r"Bioremediation|Laboratory)"),
    ("subsurface", r"#(Geologic|Groundwater|Aquifer|Subsurface|Cave|Mine|Borehole|Oil|Rock|Well)"),
    ("extreme", r"#(Thermal spring|Hot spring|Hydrothermal|Hypersaline|Salt lake|Soda lake|Brine|Geyser|"
                r"Volcan|Glacier|Permafrost|Desert|Acid mine|Microbial mat|Stromatolite|Ice)"),
    ("sediment", r"#(Sediment|Mud \(Sludge\)|Mud)"),
    ("marine", r"#(Marine|Ocean|Sea|Seawater|Coral|Tidal flat|Estuary|Mangrove|Salt marsh|Beach|Coast)"),
    ("freshwater", r"#(Freshwater|Lake|Pond|River|Stream|Creek|Wetland|Drinking water|Reservoir)"),
    ("soil", r"#(Soil|Forest|Sandy|Grassland|Field|Agriculture|Peat|Paddy|Compost soil|Terrestrial)"),
]
# consulted only when no rule above matched any tuple
CONDITION_RULES = [
    ("extreme", r"#(Thermophilic|Hyperthermophilic|Psychrophilic|Hypersaline|Acidic|Alkaline|Saline)"),
]


def _compile(rules):
    import re
    return [(h, re.compile(p, re.I)) for h, p in rules]


CAT_RE = None
COND_RE = None


def bacdive_habitat(cats):
    """cats is the semicolon-joined 'Cat1|Cat2|Cat3' string. Returns one of the 11 classes, or ''."""
    global CAT_RE, COND_RE
    if CAT_RE is None:
        CAT_RE, COND_RE = _compile(CAT_RULES), _compile(CONDITION_RULES)
    tuples = [t for t in (cats or "").split(";") if t.strip("|")]
    if not tuples:
        return ""
    for h, rx in CAT_RE:
        for t in tuples:
            if rx.search(t):
                return h
    for h, rx in COND_RE:
        for t in tuples:
            if rx.search(t):
                return h
    return ""


def labels():
    """Write genome tables relabelled from BacDive, and the concordance with the NCBI-derived classes."""
    import csv as _csv
    import collections as _c
    t0 = time.time()
    link_rows = {}
    with open(os.path.join(RES, "link.tsv")) as fh:
        for r in _csv.DictReader(fh, delimiter="\t"):
            link_rows[r["accession"]] = r

    bd_hab = {a: bacdive_habitat(r["cats"]) for a, r in link_rows.items()}

    with open(os.path.join(HD, "genomes.tsv")) as fh:
        rd = _csv.DictReader(fh, delimiter="\t")
        cols = rd.fieldnames
        genomes = list(rd)

    def usable(h):
        return h not in ("unknown", "other", "", None)

    # three label sets: BacDive only, and the union with BacDive taking precedence
    n_bd, n_union_new, n_overwrite = 0, 0, 0
    conc = _c.Counter()
    for g in genomes:
        a = g["accession"]
        b = bd_hab.get(a, "")
        g["_ncbi"] = g["habitat"]
        g["_bd"] = b if b else "unknown"
        if b:
            n_bd += 1
            if usable(g["habitat"]):
                conc[(g["habitat"], b)] += 1
                if g["habitat"] != b:
                    n_overwrite += 1
            else:
                n_union_new += 1

    for tag, field in (("bacdive", "_bd"), ("union", None)):
        path = os.path.join(HD, f"genomes_{tag}.tsv")
        with open(path, "w") as fo:
            fo.write("\t".join(cols) + "\n")
            for g in genomes:
                h = g["_bd"] if tag == "bacdive" else (g["_bd"] if usable(g["_bd"]) else g["_ncbi"])
                fo.write("\t".join((h if c == "habitat" else g[c]) for c in cols) + "\n")
        print(f"  wrote {path}", flush=True)

    # concordance, restricted to genomes that have both
    both = sum(conc.values())
    agree = sum(v for (x, y), v in conc.items() if x == y)
    summary = {
        "bacdive_labelled": n_bd,
        "new_labels": n_union_new,
        "both_labelled": both,
        "agree": agree,
        "agreement_rate": round(agree / both, 4) if both else None,
        "disagreements_top": [{"ncbi": x, "bacdive": y, "n": v}
                              for (x, y), v in conc.most_common() if x != y][:25],
        "matrix": {f"{x}|{y}": v for (x, y), v in sorted(conc.items())},
        "bacdive_class_counts": dict(_c.Counter(h for h in bd_hab.values() if h).most_common()),
        "unmapped_with_cats": sum(1 for a, r in link_rows.items() if r["cats"] and not bd_hab[a]),
    }
    json.dump(summary, open(os.path.join(RES, "concord.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k not in ("matrix", "disagreements_top")}, indent=1),
          flush=True)
    print(f"labels: {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "fetch"
    {"fetch": fetch, "index": index, "link": link, "labels": labels}[stage]()
