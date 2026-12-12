# Datasets and competing work for a GTDB-scale recent-transfer atlas (as of 7 December 2026)

Scope: resources and literature 2020–2026 that could be added to the aif HGT atlas within days, plus the
competing-atlas / novelty picture. Server confirmed on 2026-12-07: 64 cores, 503 GB RAM, **6.7 TB free on
`/usr1`** (spinning), 826 GB free on `/home` (SSD).

> SECTIONS 1–3 AND 6 ARE PENDING — parallel researchers are still returning. Sections 4 and 5 are complete.

## Mobile-element and plasmid resources

### Takeaway
proMGE2 (NAR, 14 Nov 2026) is three weeks old and already publishes a cross-taxon HGT table broken down by MGE
class — it is the direct competitor for the "which vehicle moved each transfer" analysis, but it is
recombinase-anchored, family-level, covers 855k genomes and reports only ~270k events, against this atlas's
~4–5 M genus-level alignment-confirmed segments over 199,923 species. The cheapest and strongest vehicle
assignment here is not an annotation pipeline at all: it is an aif containment search of the transferred
segments against the nucleotide references that already exist (proMGE2's 5.4 M non-redundant MGEs, IMG/PR's
699,973 plasmids, IMG/VR v4's 15.7 M viral genomes, PLSDB's 72,360 curated plasmids, ICEberg 3.0's IMEs).

### Cited Findings
- **proMGE2** — Grekova, Schudoma, Letunic, Kim, Podlesny, Fullam, Schmidt, Orakov, Mende, Schiller, Erbstein,
  Bartmanski, Zimmermann-Kogadeeva, Zimmermann, Kuhn, Bork, Khedkar, "proMGE2 — a planetary-scale resource of
  mobile genetic elements in microbial (meta)genomes", *Nucleic Acids Research* gkag1163, published 14 Nov 2026 —
  [NAR](https://academic.oup.com/nar/advance-article/doi/10.1093/nar/gkag1163/9051884)
  - 673,876 isolate genomes (proGenomes3) + 181,447 high-quality MAGs (SPIRE) = **855,323 genomes**, reported as
    5,143 + 7,023 = **10,615 species clusters**; inclusion required completeness ≥90%, contamination ≤5%, GTDB
    **r207** taxonomy, GUNC pass. MAGs come from ~47,242 samples in 545 studies.
  - **16,452,752 MGEs** (excl. "cellular"); IS_Tn 8,363,467; Phage-like 2,077,291; Mobility island 1,668,998;
    Conjugative element (plasmids + ICEs) 874,274; Phage 796,670; Integron 35,214; Nested 2,636,838 (~16%).
    **5,419,060 non-redundant MGE100 clusters** (100% nt identity).
  - Method: 68 recombinase profile HMMs (huh_y1, huh_y2, ser_tn, ser_ce, ser_lsr, cas1) + pan-genome boundary
    calling, as a Nextflow pipeline (proMGEflow). **A transfer with no detectable recombinase is invisible to it.**
  - **Their HGT definition**: an MGE100 cluster present in genomes of different **families**. Counts:
    **267,515 predicted HGT MGEs in isolates** + 2,955 in MAGs. Of the isolate events, **IS_Tn = 232,108 (87%)**;
    MI 20,190; Phage-like 7,745; CE 4,742; Integron 2,463; Phage 267.
  - AMR cargo: ~630k MGEs (~4% of non-cellular) carry ≥1 AMR annotation (abricate + MEGARes 2.0.0 + argNorm
    v1.1.0, ARO terms), spanning 1,855 species and 23 drug classes. **Isolates: IS_Tn carry the most AMR
    (271,600); MAGs: conjugative elements carry the most AMR (3,182 vs IS_Tn 2,253)** — an inversion that looks
    like clinical-isolate sampling bias.
  - Habitat: MAG MGEs assigned to the **40 habitat clusters** of Kim et al. (Cell 2026). The paper states only
    that "different MGE categories were broadly represented across habitats" (Fig. 3, 2,537,619 MGEs in SPIRE
    MAGs from 43,958 samples) — **it does not publish an HGT-by-habitat or HGT-by-vehicle-by-habitat analysis.**
  - Stated limitations: MAG MGE counts are conservative; recombinase HMMs trained on isolate proteomes miss
    divergent MAG recombinases; habitat clusters differ substantially in sample depth.
  - Downloads, all live at [promge.embl.de/download.cgi](https://promge.embl.de/download.cgi) (CC BY-SA 4.0, base
    `https://promge.embl.de/data/`, MD5s given, **no file sizes published**): `mge_profile.tsv.gz` (coordinates +
    class per genome), `mge_nested.tsv.gz`, `mge100_clusters.tsv.gz`, `mge_antibiotic.tsv.gz`, **`hgt.tsv.gz`
    (their entire HGT claim in one file)**, `genomes_quality.tsv.gz`, `genomes_taxonomy.tsv.gz`,
    `mge100.gff3.gz`, **`mge100.fna.gz` (>5 M non-redundant MGE nucleotide sequences)**, **`hmms.tgz` (the 68
    recombinase HMMs)**, `README.md`. Code: [promgeflow](https://github.com/grp-bork/promgeflow),
    [Zenodo 23923727](https://doi.org/10.5281/zenodo.23923727).
  - Their web "annotate" feature takes **~1 h per average genome** — running proMGEflow over 200k genomes is not
    an option (~200k CPU-h); use the precomputed tables or the HMMs on segments only.
  - Predecessor: Khedkar et al., "Landscape of mobile genetic elements and their antibiotic resistance cargo in
    prokaryotic genomes", *NAR* 2022;50(6):3155–3168 (the ~85k-genome census).
- **Correction to the brief**: there is no "Dmitrijeva et al., NAR 2024, diverse ecological roles of HGT".
  Dmitrijeva's HGT paper is *Nature Ecology & Evolution* 2024 (von Mering lab; see Section 5); her NAR appearance
  is as a co-author on proGenomes4. The "ecology of HGT" and "vehicle of HGT" niches are held by different groups.
- **proGenomes4** — Fullam, Letunic, Maistrenko, Castro, Coelho, Grekova, Schudoma, Khedkar, Robbani, Kuhn,
  Schmidt, Bork, Mende, "proGenomes4: providing 2 million accurately and consistently annotated high-quality
  prokaryotic genomes", *NAR* 2026;54(D1):D852–D857, PMID 41261732, **PMC12807698, open access CC BY** —
  [DOI](https://doi.org/10.1093/nar/gkaf1208). ~2 M high-quality genomes (≈2× proGenomes3), >7 billion genes
  (intro says 8 billion — **conflict, flag**), **32,887 species carrying ecological habitat metadata**,
  precomputed pan-genomes, systematic MGE and BGC annotation, new CLI
  ([progenomes-cli](https://github.com/BigDataBiology/progenomes-cli), subcommands `view`/`download`, can
  download contigs/genes/proteins **per habitat**), site [progenomes.embl.de](https://progenomes.embl.de).
  Habitat sources: BV-BRC v3.53.3 (379,068 genomes annotated, 2× proGenomes3) and Microbe Atlas Project v3 16S
  /MAPseq links at 98% OTU. QC'd from 3.1 M NCBI genomes downloaded 3 Apr 2025. No file sizes published.
- **mobileOG-db** — Brown CL, Mullet J, Hindi F, Stoll JE, Gupta S, Choi M, Keenum I, Vikesland P, Pruden A,
  Zhang L, *Appl Environ Microbiol* 2022, [doi:10.1128/aem.00991-22](https://doi.org/10.1128/aem.00991-22),
  PMID 36036594. Built from 10,776,212 proteins over 8 source databases; >15,000 manual curation events; >700,000
  deduplicated sequences in the release. Five major categories (integration/excision; replication/recombination
  /repair; stability/transfer/defense; transfer; phage). Current public release **beatrix-1.6**; a **2.0/2.0.1
  pre-release (Jan 2025)** is ~10× larger (mostly phage proteins from IMG/VR + IMG/PR) and **adds unambiguous
  element-class labels: plasmid / conjugative element / recombination / phage**. Portal
  [mobileogdb.flsi.cloud.vt.edu](https://mobileogdb.flsi.cloud.vt.edu/) **returned HTTP 503**; working mirror
  **[Zenodo 14725479](https://zenodo.org/records/14725479) — `mobileOGdb_90-2.0.fasta`, 2.3 GB**, 90%-clustered,
  MD5 008c6374eaaa91f86710e6c230eec76c. Pipeline [clb21565/mobileOG-db](https://github.com/clb21565/mobileOG-db).
- **IMG/PR** — Camargo AP, Kyrpides NC, Roux S et al., *NAR* 2024;52(D1):D164–D173,
  [doi:10.1093/nar/gkad964](https://academic.oup.com/nar/article/52/D1/D164/7335748). **699,973 plasmid
  sequences**; 154,680 (22.1%) complete; 287,783 (41.1%) ≥50% aligned to a reference plasmid; **214,950 plasmid
  taxonomic units (PTUs)**, 63.9% singletons. Predicted with **geNomad v1.1.0** (`--enable-score-calibration
  --max-fdr 0.02`) plus a ≥5-point evidence criterion — i.e. this *is* the precomputed geNomad plasmid annotation
  of IMG/M. Metadata: length, genes, Pfam, **GOLD ecosystem and geographic location**, completeness, topology,
  geNomad score, host taxonomy, conjugation genes, oriT, ARGs. **279,412 plasmids (39.9%) have host taxon
  assignments** across 4 archaeal + 45 bacterial phyla; 57,247 plasmids carry the full autonomous-conjugation gene
  set. Download at [genome.jgi.doe.gov/portal/IMG_PR](https://genome.jgi.doe.gov/portal/IMG_PR) (free JGI login);
  browser [img.jgi.doe.gov/pr](https://img.jgi.doe.gov/pr/). **No file sizes published.**
- **PLSDB 2025** — Molano LAG et al., "The PLSDB 2025 update", *NAR* 2025;53(D1):D189–D196,
  [doi:10.1093/nar/gkae1095](https://doi.org/10.1093/nar/gkae1095), PMC11701622. **72,360 dereplicated plasmids**
  in release `2024_05_31_v2` (34,513 in 2021; 13,789 in 2018), **~7 GB of sequence information**. Best-curated
  metadata of any plasmid resource: host taxonomy, `isolation_source` / `host_tissue_sampled` / `env_broad_scale`,
  **geography from `geo_loc_name`/`lat_lon` geocoded with OpenStreetMap and cross-checked against Bing Maps**,
  host disease via Disease + Symptom Ontologies with manual curation, host-associated vs environmental ecosystem,
  PGAP gene calls, antiSMASH 7.1.0 BGCs, AMRFinderPlus + RGI via hAMRonization, mobility and replicon typing.
  Downloads: [ccb-microbe.cs.uni-saarland.de/plsdb2025/download](https://ccb-microbe.cs.uni-saarland.de/plsdb2025/download)
  — `download_meta.tar.gz` (metadata + annotations + **Mash sketches** + prebuilt BLAST DB) and `download_fasta`
  (generated on request). **Mash is internal to their dereplication pipeline** (`mash sketch -S 123 -k 21 -s 1000
  -i`; `mash dist -d 0.00123693`), not a user search service, but the sketches ship in the metadata archive.
  No file sizes published. A `collection_date` field is not named in the paper although BioSample carries it —
  **verify**.
- **ICEberg 3.0** — Wang M, Goh Y-X, Tai C, Wang H, Deng Z, Ou H-Y, *NAR* 2024;52(D1):D732–D737 (online 23 Oct
  2023), PMID 37870467, PMC10767825. **2,065 ICEs, 607 IMEs, 275 CIMEs**, plus 1,386 ICEs from the human
  microbiome split by body site. 45 download files, all live, base
  `https://tool2-mml.sjtu.edu.cn/ICEberg3/data/download/`, `.fas` FASTA, no sizes published — including
  **`IME_seq_{all,predicted,experimental}.fas`, the only curated IME/CIME sequence set in existence** (the class
  proMGE2 does not break out), and per-body-site human-microbiome ICE files. Cargo files: ARGs (3,151 from
  ResFinder), virulence factors (27,980, VFDB), metal resistance (427, BacMet2), degradation (3,353),
  symbiosis (443). **ICEfinder 2.0 standalone is email-request-only** (hyou@sjtu.edu.cn).
- **geNomad** — Camargo AP, Roux S, Schulz F, Babinski M, Xu Y, Hu B, Chain PSG, Nayfach S, Kyrpides NC,
  "Identification of mobile genetic elements with geNomad", *Nature Biotechnology* 2024,
  [doi:10.1038/s41587-023-01953-y](https://doi.org/10.1038/s41587-023-01953-y), PMC11324519. Measured speed
  (Table 1): 10,000 metagenomic scaffolds totalling **18.3 Mb** on an AWS c5.12xlarge (48 vCPU) in **241.73 ±
  0.18 s** (vs VirSorter2 default 6,303 s, PlasX 1,965 s, viralVerify 1,642 s, VIBRANT 662 s). Virus MCC 95.3%;
  **plasmid sensitivity 89.8% but precision only 70.8%** — a lone geNomad plasmid call is not ground truth.
  Database v1.9 (18 Feb 2025) on [Zenodo 14886553](https://zenodo.org/records/14886553): `genomad_db_v1.9.tar.gz`
  **842.0 MB**, `genomad_hmm_v1.9.tar.gz` **3.5 GB**, `genomad_msa_v1.9.tar.gz` **682.3 MB**,
  `genomad_metadata_v1.9.tsv.gz` 7.1 MB — **5.0 GB total**. **No standalone precomputed GTDB/RefSeq geNomad
  annotation exists**; what exists is geNomad applied to ~260 million IMG/M scaffolds (2.7 Tbp) and released as
  IMG/VR v4 and IMG/PR. Docs [portal.nersc.gov/genomad](https://portal.nersc.gov/genomad/),
  code [apcamargo/genomad](https://github.com/apcamargo/genomad).
- **Virus/prophage references**: **IMG/VR v4** (Camargo et al., *NAR* 2023;51(D1):D733–D743) —
  **15,663,652 UViGs** from 25,603 metagenomes + 13,971 RefSeq references, 231,408 vOTUs, with ecological,
  taxonomic and host metadata, JGI portal login. **MetaVR (2026)** — 24,435,662 UViGs (+57.6% vs IMG/VR v4).
  **INPHARED** (Millard lab) — **28,777 complete phage genomes (Feb 2026)**, cultured isolates only, monthly
  releases, [RyanCook94/inphared](https://github.com/RyanCook94/inphared); a 2026 preprint (bioRxiv
  2026.05.06.722914) flags redundancy/sampling bias. **PhageScope** (*NAR* 2024;52(D1):D756–D761) —
  **873,718 phage sequences** with 15 annotation layers, [phagescope.deepomics.org](https://phagescope.deepomics.org)
  (bulk download route unconfirmed). **GPD** — 142,809 raw viral contigs, 79,889 after CheckV, 47,383 at >50%
  completeness (human gut only).
- **Defence systems**: **PADLOC** (Payne et al., *NAR* 2021;49(19):10868–10878; webserver *NAR* 2022;
  PMC8565338 / PMC9252829) — >180 system definitions, >3,500 HMMs, PADLOC-DB v2.0.0,
  [padloc.otago.ac.nz](https://padloc.otago.ac.nz), **"<1 minute for a genome with ~4,500 proteins"** ⇒ 200k
  genomes ≈ 3,300 CPU-h ≈ **~2 wall-days on 64 cores, genuinely feasible**. **DefenseFinder v2.0.0 / Models
  2.0.2** ([release](https://github.com/mdmparis/defense-finder/releases/tag/v2.0.0)) — and
  **[defensefinder.mdmlab.fr/wiki/refseq](https://defensefinder.mdmlab.fr/wiki/refseq) hosts precomputed results
  for all fully sequenced RefSeq bacteria**, i.e. a free join with zero compute.
- **MacSyFinder v2 / CONJscan / TXSScan** — Néron, Denise, Coluzzi, Touchon, Rocha, Abby, *Peer Community
  Journal* 2023, [doi:10.24072/pcjournal.250](https://doi.org/10.24072/pcjournal.250). CONJscan delimits
  conjugative systems and ICEs and gives MPF typing (MPF_T/F/G/I/B) plus MOB relaxase classes — the step that
  turns "plasmid" into a mechanism. `parallel_macsyfinder` Nextflow workflow exists; **proMGE2 ran MacSyFinder
  v2.1.4 + CONJScan v2.1 over 855,323 genomes**, an existence proof that it scales.
- **IS / transposon / integron**: **ISEScan** (Xie & Tang, *Bioinformatics* 2017;33(21):3340–3347,
  [github](https://github.com/xiezhq/ISEScan)) uses 621 transposase pHMMs (355 single-sequence models) and takes
  **~20 min for the 4.6 Mb *E. coli* NC_000913 on two cores** ⇒ ~0.67 CPU-h/genome ⇒ 200k genomes ≈ 133,000
  CPU-h ≈ **87 wall-days on 64 cores — not feasible**; use proMGE2's precomputed IS_Tn calls or the transposase
  HMMs on segments only. **TnCentral** (Ross et al., *mBio* 2021;12(5):e02060-21,
  [tncentral.ncc.unesp.br](https://tncentral.ncc.unesp.br)) — ~400 curated elements, a positive-control set.
  **IntegronFinder 2.0** (Néron et al., *Microorganisms* 2022;10(4):700, PMC9024848) detects integron-integrases,
  *attC* sites and CALIN, and v2 **runs directly on draft genomes and metagenome contigs**, so it will run on
  5 kb windows; applied in-paper to >20,000 complete genomes.
- **AMR**: **AMRFinderPlus** v4.2.7, NCBI Reference Gene Catalog ~9,900 entries at DB 4.0.1 (Dec 2024, per a 2025
  review, PMC12783659; the 2021 *Sci Rep* paper PMC8208984 reports 6,428 genes / 627 HMMs / 682 point mutations
  at DB 2020-07-16.2); [ncbi/amr](https://github.com/ncbi/amr/releases), gene hierarchy at
  [ncbi.nlm.nih.gov/pathogens/docs/gene_hierarchy](https://www.ncbi.nlm.nih.gov/pathogens/docs/gene_hierarchy/).
  **CARD** currently reports 8,582 ontology terms, 6,442 reference sequences, 4,480 SNPs, 6,480 detection models;
  ARO v4.0.1 dated 2025-05-29 at [card.mcmaster.ca/download](https://card.mcmaster.ca/download); last major paper
  is CARD 2023 (*NAR* 2023;51(D1):D690–D699, PMC9825576). **CARD also ships a draft Mobilome Ontology (MOBIO)**
  — a ready-made controlled vocabulary for vehicle labels.

### Inferences
- The strongest and cheapest vehicle assignment is a **nucleotide containment search with aif** of the
  transferred segments against the concatenated MGE/plasmid/virus nucleotide references (proMGE2
  `mge100.fna.gz` ≈ 5.4 M sequences + IMG/PR 699,973 plasmids + PLSDB 72,360 + ICEberg + IMG/VR v4). This plays
  to the tool already built, is hours not days, covers vehicles with no recombinase, and is sequence-level
  rather than HMM-level evidence.
- Derived geNomad throughput (241.73 s × 48 vCPU / 18.3 Mb ≈ **176 CPU-h per Gbp**, an upper bound because
  database load is amortised better on larger inputs): 199,923 whole genomes (~0.8 Tbp) ≈ 141,000 CPU-h ≈
  **92 wall-days — not feasible**; 4.5 M × 5 kb segments (~22.5 Gbp) ≈ **~2.6 wall-days**; dereplicated segments
  (~2.5–5 Gbp) ≈ **7–14 wall-hours — the version to run**, propagating the label within clusters.
- proMGE2's "IS_Tn = 87% of cross-family HGT" is probably inflated: IS elements are short, multicopy and
  near-identical by construction, so 100%-identity clustering counts them preferentially, and one IS hop moves
  no cargo. A ≥1 kb alignment-confirmed criterion is a materially more conservative definition of a transfer.
- Running **proMGE2's own 68 recombinase HMMs (`hmms.tgz`) on the atlas's segments** is the key reproducibility
  move: it reproduces the competitor's exact classification on this event set, so the IS-vs-plasmid comparison
  can be stated on identical footing.

### Gaps
- **No file sizes are published** for proMGE2's downloads, PLSDB's archives, IMG/PR, ICEberg 3.0, mobileOG-db
  v1.6 or PhageScope. A `curl -sIL` probing pass is needed before committing disk.
- proMGE2's species coverage (10,615 clusters for 855,323 genomes) looks low against proGenomes3's ~41k species
  and should be verified by counting `genomes_taxonomy.tsv.gz` — it is load-bearing for the "17× more events over
  19× more species" framing.
- proGenomes4 gene count conflicts between abstract (7 billion) and introduction (8 billion).
- Not retrieved: MGV catalogue counts; PhageScope bulk download route; mobileOG-db's recommended DIAMOND
  thresholds; current DefenseFinder/PADLOC system counts; MacSyFinder published throughput; total runtime of the
  geNomad IMG/M run; INTEGRALL's 2024–2026 status.
- mobileogdb.flsi.cloud.vt.edu returned HTTP 503 at the time of checking.

## Competing atlases and large transfer studies (2018–2026): what is already published

### Takeaway
The single most dangerous precedent is **Sheinman et al., eLife 2021**, which used almost exactly this atlas's
operational definition (long near-identical matches between genomes of different genera) over 93,481 RefSeq
genomes, and already published the ARG enrichment and the cross-phylum frequency. "Ecology predicts exchange" is
published three times over (Smillie 2011; Dmitrijeva 2024; Lund 2025), and in **February 2026 the Bork lab put
cross-habitat gene flow — including a gut↔wastewater antibiotic-resistance island — on the cover of *Cell***.
What is **not** published anywhere found: a GTDB-scale, species-dereplicated, nucleotide-level recent-transfer
census; any analysis of transfer by **country or by collection date**; and any habitat-stratified analysis of the
**vehicle** of transfer.

### Cited Findings

**Closest methodological precedent (highest novelty risk)**
- **Sheinman M, Arkhipova K, Arndt PF, Dutilh BE, Hermsen R, Massip F, "Identical sequences found in distant
  genomes reveal frequent horizontal transfer across the bacterial domain", *eLife* 2021;10:e62719**, PMID
  34121661, PMC8270642, CC BY — [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/).
  - **93,481 bacterial genomes from NCBI RefSeq** (downloaded 3 April 2017), 1,343,042 contigs, ~0.4 Tbp.
  - Operational definition: a **maximal exact match longer than 300 bp** (so 100% identity) between contigs of
    **different genera**; restricted dataset compares different families using contigs >10^6 bp. Found with
    **MUMmer 3.0** (`mummer -maxmatch -n -b -l 300`). ~10^9 cross-genus sequence pairs compared.
  - **138,273 HGT events** reported. **~8% of species had exchanged material with a species from a different
    phylum** (19 of 34 phyla); **32.6% of species had exchanged with a different family**.
  - **Antibiotic resistance genes were the most enriched transferred functional category, ~37×.** Transfer rates
    vary by >3 orders of magnitude across functional categories.
  - Habitat **was** analysed — but genera were annotated as gut / soil / marine **by Google text mining**, which
    the authors themselves call poorly defined; Gram stain and GC content were analysed at genus level with
    PATRIC metadata. **Geography was not analysed. Collection date was not analysed** (the "~1000 year" window is
    a model estimate, not sampling dates).
  - Stated limitations: assumes continuous rather than bursty HGT; misclassified contigs, assembly errors and
    uneven database sampling bias the estimates; only ~the last 1000 years is detectable so figures are lower
    bounds; cannot separate low transfer rate from low fixation; ecology/GC/Gram are confounded.
  - Code [mishashe/HGT](https://github.com/mishashe/HGT); results in Supplementary files 1–9.
- **Sheinman M, Stentella T, Etheimer P, Massip F, Arndt PF, "Reconstructing the Network of Horizontal Gene
  Exchange in Bacteria to Differentiate Direct and Indirect Transfers", *Genome Biol Evol* 2026;18(5):evag099**,
  PMID 41999584, PMC13148533, CC BY — [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC13148533/); preprint
  bioRxiv 2025.11.20.689518. Maximal exact matches **≥1,000 bp between genomes of different genera** (bfmem),
  but only **8 genera / ~10,068 Enterobacteriaceae RefSeq genomes** (Escherichia 3,928; Klebsiella 3,068;
  Salmonella 1,787; Enterobacter 721; Serratia 287; Proteus 197; Raoultella 80; Cronobacter 46). Result: single
  episodic transfers give exponential match-length distributions, continuous HGT gives power-law tails, and the
  exponent distinguishes intra-clade transfer (α = n+1) from **hub-mediated dissemination** (α = n+2); one
  high-transferability hub plus a genus-specific "transferability" parameter reproduces the data. Mechanism
  attribution rests on matches being enriched for plasmid-located sequence (Fig. 5) — i.e. **they claim HGT is
  predominantly plasmid-mediated**. They state they could not find a second family sampled densely enough.
- **Sheinman M, Arndt PF, Massip F, "Modeling the mosaic structure of bacterial genomes to infer their
  evolutionary history", *PNAS* 2024;121**, PMID 38517978, PMC10990148 — match-length distributions used to
  separate vertical from horizontal segments and estimate divergence times and exchange rates, on
  Enterobacteriaceae.

**Ecology-of-HGT line (the "shared habitat predicts exchange" claim)**
- **Smillie CS et al., "Ecology drives a global network of gene exchange connecting the human microbiome",
  *Nature* 2011;480:241–244** — ~10,000 unique genes moving by HGT among **2,235** genomes; ecology, not
  phylogeny or geography, best predicts the exchange network —
  [Nature](http://www.nature.com/nature/journal/v480/n7376/abs/nature10571.html).
- **Dmitrijeva M, Tackmann J, Matias Rodrigues JF, Huerta-Cepas J, Coelho LP, von Mering C, "A global survey of
  prokaryotic genomes reveals the eco-evolutionary pressures driving horizontal gene transfer", *Nature Ecology &
  Evolution* 2024;8(5):986–998**, PMID 38443606, PMC11090817 —
  [PMC full text](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11090817/fullTextXML).
  - **proGenomes v2.2**: 82,400 genomes filtered to **78,315 genomes in 8,790 species**; MAGs and SAGs removed,
    GUNC-chimeric removed, GTDB-incohesive removed, genomes without 16S or a confident MicrobeAtlas mapping
    removed. 41 M genes in 22 M clusters; 961,821 clusters (4.4%) span >5 species.
  - Method is **gene-tree/species-tree reconciliation with RANGER-DTL** (MMseqs2 ≥80% id / 50% overlap; FastTree
    GTR; transfer counted if seen in ≥80% of reconciliations with ≥0.5 min branch support). **2.4 million
    transfer events, 8,756 species, 1.7 million species pairs (4.4% of possible pairs).**
  - "Recent" is a gene-distance bin, not a rank: bin e ≈ ≥99% identity, bin d ≈ ≥95%; the habitat analysis uses
    gene pairs at **≥98% nucleotide identity**.
  - **Habitat result (direct overlap with this atlas)**: four environments only — animal, aquatic, plant, soil.
    Median fraction of transferred genes at ≥98% identity: **animal 1.32%, plant 0.46%, soil 0.16%, aquatic
    0.10%**. Animal-associated specialists exchange at a much higher rate with each other than any other
    habitat/generalism combination. **No engineered, wastewater or built-environment habitat is analysed
    anywhere in the paper.** No habitat-level odds ratios are given.
  - Co-occurrence: MicrobeAtlas (NCBI SRA, data as of 7 March 2020), MAPseq to MAPref v2.2.1; samples with
    ≥1,000 reads, ≥20 OTUs at 97%, ≥90% community coverage; presence at ≥0.01% relative abundance. 3,758 OTUs;
    the co-occurrence/HGT correlation survives a power-law phylogenetic-distance correction. FlashWeave v0.19.0
    interactions: 1,012 vs 571 (1.8×) conditioned, 12,525 vs 10,071 (1.2×) unconditioned, for OTU pairs with ≥7
    transferred genes (83,725 pairs) vs ≤1 (7,762,564 pairs).
  - Function: most recent transfers show **>3-fold enrichment for resistance to β-lactams, aminoglycosides,
    tetracyclines, macrolides, phenicols and rifamycins**; recent transfers enriched for defence, intracellular
    trafficking, cell cycle, transcription, replication/repair, mobilome and unknown function; older transfers
    for amino-acid, carbohydrate and energy metabolism. **Functional enrichment is reported by time since
    transfer, never stratified by habitat.** No MGE-vehicle analysis (only the mobilome COG category).
  - Limitations they state: older transfers under-detected; accessory-gene trees less reliable than core; cannot
    tell whether AMR transfers predate antibiotic use; lack matched isolate-to-environment abundances.
  - Data: [progenomes2.embl.de](http://progenomes2.embl.de), [microbeatlas.org](https://microbeatlas.org/),
    figshare **10.6084/m9.figshare.22893632**; code
    [marydmit/eco_evolutionary_factors_and_hgt](https://github.com/marydmit/eco_evolutionary_factors_and_hgt).
- **Van Etten J, Johnson MD, "The ecology of horizontal gene transfer", *Trends in Genetics* 2026;42(6):539–554**,
  PMID 41832122, [doi:10.1016/j.tig.2026.02.002](https://doi.org/10.1016/j.tig.2026.02.002) — **not open
  access**. Argues the field over-focuses on individual transferred genes, neglecting non-gene DNA, donor–
  recipient dynamics and background trends; proposes treating DNA mobility as a feature of community ecology and
  DNA as a public good; concludes DNA transfer is a fundamental ecological process **still largely unmeasured**.

**Planetary-scale cross-habitat gene flow (newest, highest-profile competitor)**
- **Kim CY, Podlesny D, Schiller J, Khedkar S, Fullam A, Orakov A, Schudoma C, Robbani SM, Grekova A, Kuhn M,
  Bork P, "Planetary microbiome structure and generalist-driven gene flow across disparate habitats", *Cell*
  2026;189(7):2073–2091.e21**, online 9 Feb 2026, PMID 41666926,
  [doi:10.1016/j.cell.2025.12.051](https://doi.org/10.1016/j.cell.2025.12.051); preprint bioRxiv
  10.1101/2025.07.18.664989 (PPR1052118). **85,604 public metagenomes**; species-based unsupervised clustering
  into **40 habitat clusters**; genomic and functional traits from **2,065,975 genomes**; ocean temperature and
  host lifestyle as key structuring factors; microbiomes structured primarily by host-associated vs environmental
  rather than by biogeography. Verbatim from the abstract: *"Generalists emerged as vehicles thriving and
  facilitating gene flow across ecologically disparate habitat types, illustrated by generalist-mediated
  horizontal transfer of an antibiotic resistance island across human gut and wastewater, further dispersing to
  other habitats."* Peer Bork died before publication (EMBL release carries a remembrance).
- **Matias Rodrigues JF, Tackmann J, Malfertheiner L, … von Mering C, "The MicrobeAtlas database: global trends
  and insights into Earth's microbial ecosystems", *Cell* 2026;189(7):2092–2107.e17**, PMID 41747730,
  [doi:10.1016/j.cell.2026.01.021](https://doi.org/10.1016/j.cell.2026.01.021); preprint bioRxiv
  10.1101/2025.07.18.665519 (PPR1052300, **open access in Europe PMC**). **>2 million microbiome samples**
  harmonised across technologies, hierarchical SSU-rRNA quantification at adjustable resolution, **rich
  geographic metadata**, links to genome/phenotype/ecology resources, recurring community structures and
  taxonomy-specific generalism trends. Site [microbeatlas.org](https://microbeatlas.org).

**Antibiotic-resistance transfer at scale**
- **Lund D, Parras-Moltó M, Inda-Díaz JS, Ebmeyer S, Larsson DGJ, Johnning A, Kristiansson E, "Genetic
  compatibility and ecological connectivity drive the dissemination of antibiotic resistance genes", *Nature
  Communications* 2025;16:2595**, PMID 40090954, PMC11911422, CC BY —
  [doi](https://doi.org/10.1038/s41467-025-57825-3). Phylogenetic identification of ARG transfer events across
  **~1 million bacterial genomes**, combined with **>20,000 metagenomes** (animal, human, soil, water,
  wastewater) in random-forest models. **Genetic incompatibility measured as nucleotide-composition difference
  lowers the chance of transfer between evolutionarily distant bacteria; sharing an environment raises it, with
  the strongest effects in human and wastewater settings.**
- **Evans DR et al., "Systematic detection of horizontal gene transfer across genera among multidrug-resistant
  bacteria in a single hospital", *eLife* 2020**, PMC7156236 — 2,173 isolates, one hospital, 18 months
  (Nov 2016–May 2018); shared sequences in 196 genomes across 11 genera in 51 clusters; transfer judged with a
  60-day window around culture dates. **The scale reference for "dated cross-genus transfer": one hospital.**
- A June 2025 *mSphere* paper analysed **~1 million resistance genes from transfer events** and reported
  inter-phylum movement between lineages previously thought too distant — [journals.asm.org
  msphere.00114-25](https://journals.asm.org/doi/pdf/10.1128/msphere.00114-25).
- A 2021 study queried 56,716 genomes and reported 152 gene-exchange networks containing 22,963 genomes —
  "Forecasting the dissemination of antibiotic resistance genes across bacterial genomes", PMC8065159.

**Gut / industrialisation line**
- **Groussin M et al., "Elevated rates of horizontal gene transfer in the industrialized human microbiome",
  *Cell* 2021** — [cell.com](https://www.cell.com/cell/fulltext/S0092-8674(21)00241-5).
- **Rühlemann M, Ma Y, … Alm EJ, Groussin M, Poyet M, "Convergent genomic evolution of human gut bacteria along
  an industrialization gradient", *Cell* 2026**, online 2 Nov 2026, PMID 42971204,
  [doi:10.1016/j.cell.2026.10.014](https://doi.org/10.1016/j.cell.2026.10.014), **not open access**; preprint
  bioRxiv 10.1101/2025.10.20.683395. Isolate genomes across geographies and lifestyles: **paired isolate genomes
  capture more functional elements and more HGT signal than MAGs**; strains from industrialized hosts have larger
  proteomes and greater pangenome fluidity attributed to recent HGT; convergent lifestyle-linked adaptation in
  stress response, cell-envelope remodelling and central metabolism. An OIST release states 80–90% of gene gains
  were horizontal transfers — [OIST](https://www.oist.jp/news-center/news/2026/11/2/human-gut-bacteria-genome-directly-impacted-industrialization).

**Metagenome-contig HGT tools**
- **WAAFLE** — "Profiling lateral gene transfer events in the human microbiome using WAAFLE", *Nature
  Microbiology* 2024 — [nature.com](https://www.nature.com/articles/s41564-024-01881-w). Infers HGT from
  assembled contigs at the individual level; its own paper reports sensitivity consistently higher than
  **MetaCHIP** (Song et al., *Microbiome* 2019, PMC6399960), whose specificity is correspondingly very high.
- **Kente**, a graph-based pangenomic approach for HGT detection in microbiomes, bioRxiv June 2026,
  [PMC13321334](https://pmc.ncbi.nlm.nih.gov/articles/PMC13321334/) — reports that WAAFLE and MetaCHIP found no
  candidate intra-genus HGT under its simulation conditions, and that WAAFLE calls often reflect open A–B
  patterns rather than fully flanked A–B–A events.
- **HGTphyloDetect** benchmarked only against HGTector on a yeast benchmark — no three-way benchmark of
  MetaCHIP / WAAFLE / HGTphyloDetect exists.

**Contamination critique — directly relevant to the MAG-inflation finding**
- **Godron N, Ruppé E, Leclercq SO, "Genome contamination may lead to an overestimation of horizontal gene
  transfer inferences", *Nature Communications* 2026;17:1219**, PMID 41629337, PMC12865159 —
  [doi](https://doi.org/10.1038/s41467-026-69064-1); reply by Sommer & Munck, *Nat Commun* 2026;17:4454, PMID
  42156749, PMC13186939. A Matters Arising on Ellabaan et al. 2021. Re-analysing the 182 SRA runs supplied by the
  original authors: **134/182 (74%) contaminated** at >5% of reads from another family (Enterobacteriaceae 41/62,
  Staphylococcaceae 88/97, Streptococcaceae 5/23); 88 of the 134 cross-phylum. **30 of the original 34 proposed
  transfer events (88%) were incorrectly assigned because of contamination.** In every contaminated run the
  ARG-carrying contigs fell in the **sequencing-depth range of the contaminating taxon**, not the expected taxon.
  IS1-mediated inter-phylum dissemination shrinks from 3 phyla / 12 families to 4 Firmicutes families.
  Recommends systematic database decontamination, **naming AllTheBacteria and FCS-GX as examples**. MAGs, GUNC
  and CheckM are not discussed.

**HGT databases / browsers (resource competition)**
- **HGTree v2.0**, *NAR* 2023;51(D1):D1010 — 20,536 complete non-redundant prokaryotic genomes by tree
  reconciliation, with a browser — [NAR](https://academic.oup.com/nar/article/51/D1/D1010/6814458).
  Predecessor HGTree, *NAR* 2016;44(D1):D610 (2,472 genomes). **HGT-DB** is older still.
- **GutMetaNet**, *NAR* 2025;53(D1):D772 — integrates HGT with functional redundancy for individual gut
  microbiome samples; **7,144 intra-phylum and 905 inter-phylum HGT clusters** —
  [NAR](https://academic.oup.com/nar/article/53/D1/D772/7889251). Gut only.
- **Jeong H, Arif B, Caetano-Anollés G, Kim KM, Nasir A, "Horizontal gene transfer in human-associated
  microorganisms inferred by phylogenetic reconstruction and reconciliation", *Scientific Reports* 2019;9**,
  [doi:10.1038/s41598-019-42227-5](https://doi.org/10.1038/s41598-019-42227-5) — >80,000 gene trees reconciled
  against 16S species trees.

**Other 2025–2026 items that narrow the open space**
- "Co-occurrence is associated with horizontal gene transfer across marine bacteria independent of phylogeny",
  bioRxiv 2025 — [biorxiv](https://www.biorxiv.org/content/10.1101/2025.03.25.645238v2.full); a 2025 preprint
  analysing **15,339 marine prokaryotic genomes** reports increased HGT between genomes sampled under more
  similar environmental conditions.
- "Biogeographical and phylogenetic constraints on horizontal gene transfer and genome evolution in
  *Streptomyces*", bioRxiv 2025 — recombination constrained **primarily by phylogeny rather than geography**,
  with geography acting on a shorter timescale —
  [biorxiv](https://www.biorxiv.org/content/10.1101/2025.09.05.674406v1.full).
- "Genomic resistance in historical clinical isolates increased in frequency and mobility after the age of
  antibiotics", PMC12401160 — uses **isolation year regex-extracted from NCTC metadata**; the clearest precedent
  for date-stamped resistance mobility, at NCTC scale.
- "The fate of horizontally acquired genes: rapid initial turnover followed by long-term persistence",
  *Mol Biol Evol* 2026;43(7):msag146 —
  [MBE](https://academic.oup.com/mbe/article/43/7/msag146/8733634).

### Inferences
- **What is already published, and must not be claimed as new**: (i) long near-identical DNA shared between
  genera is frequent and is enriched ~37× for ARGs (Sheinman 2021); (ii) shared habitat/ecology predicts exchange
  better than phylogeny (Smillie 2011, Dmitrijeva 2024); (iii) host-associated (animal) species exchange more
  than soil and aquatic ones, at ≥98% identity (Dmitrijeva 2024: 1.32% vs 0.16% / 0.10%); (iv) human and
  wastewater environments show the strongest environment effect on ARG transfer (Lund 2025); (v) cross-habitat
  gene flow including a gut↔wastewater ARG island (Kim 2026, *Cell*); (vi) MGE-class breakdown of cross-family
  transfer (proMGE2 2026); (vii) industrialized gut microbiomes have elevated HGT (Groussin 2021, Rühlemann 2026);
  (viii) contamination inflates HGT inference (Godron 2026). Items (iii)–(v) between them cover a large part of
  the atlas's current headline.
- **What survives as novel**: the **scale and resolution combination** — 199,923 GTDB species representatives
  (one per species, dereplicated, so not pathogen-weighted) at genus level with alignment confirmation, versus
  Sheinman's 93,481 redundant RefSeq genomes, Dmitrijeva's 8,790 species, proMGE2's ~10.6k species clusters.
  Also: the **engineered-habitat hub quantified against natural habitats within lineages** (nobody has run
  engineered habitats as a category in a genome-wide transfer census); the **MAG-inflation artifact located to
  co-habitat fragments rather than to contamination** (distinct from and complementary to Godron 2026); and the
  **cargo-is-identical-everywhere negative result** (Dmitrijeva stratified function by transfer age, never by
  habitat).
- **Two live conflicts the atlas is uniquely able to adjudicate.** (1) **IS/Tn vs plasmid**: proMGE2 says IS_Tn
  accounts for 87% of cross-family HGT; Sheinman 2026 says HGT is predominantly plasmid-mediated — from 8
  Enterobacteriaceae genera. Nobody has settled this at domain scale with direct vehicle assignment. (2)
  **Phylogeny vs geography vs habitat**: the Streptomyces preprint says phylogeny dominates geography; Smillie
  says ecology dominates phylogeny and geography; no study has tested geography at domain scale because no
  census has had country metadata attached.
- **Resource novelty is clean**: no public nucleotide-level recent-transfer atlas at GTDB scale with a browser
  exists. HGTree v2.0 (20,536 genomes, tree reconciliation) and GutMetaNet (gut only) are the incumbents.
- The Kim et al. *Cell* 2026 paper is the most dangerous for framing, not for data: it owns the phrase
  "cross-habitat gene flow" and the gut→wastewater→environment ARG anecdote, at 16S/metagenome resolution with
  generalist species as the unit. A genome-pair, alignment-confirmed census is a different measurement, and the
  atlas can cite it as motivation rather than compete with it — but the headline "human-made habitats are hubs
  of recent exchange" now needs to be positioned carefully against it.

### Gaps
- **The operational definition of "gene flow" in Kim et al. (Cell 2026) could not be retrieved.** The journal
  version is paywalled (403 from cell.com and sciencedirect), the bioRxiv preprint refuses automated fetches
  (403 on both `.full` and the PDF), Europe PMC has no full-text XML for PPR1052118, and the Bork lab and SPIRE
  sites carry no methods or data page for it. Only the abstract is available. **This must be read manually
  before the manuscript is positioned** — specifically whether their gene-flow unit is nucleotide-identity
  segments, MGE100 clusters, or gene-cluster sharing, and whether a downloadable event table exists.
- Likewise for Rühlemann et al. (Cell 2026) — the record does not state how many isolate genomes were analysed
  or which HGT method was used.
- No country- or continent-level global HGT analysis was found in any search phrasing; this is reported as an
  absence of evidence from several searches, not as a verified absence.
- No formal method was found that estimates transfer dates from isolate collection dates at scale; the
  precedents are hospital-scale windows (Evans 2020) and NCTC-scale isolation-year regexes (PMC12401160).
