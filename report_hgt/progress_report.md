# Project progress report

**Project:** `fmh-augmenting-bloom-filter` — aif: FracMinHash + Bloom-filter sketches for contig ANI and
alignment fraction, and its biological applications.
**Date:** 2026-12-01. **Tool version:** aif v1.7. **Branch:** `hgt-atlas`.

This report covers the seven `aif_*` deliverables, each with its experimental setup, results, and a critical
analysis. An eighth document, `fmh_bloom_filter_theory.pdf` (`report/`), is the earlier foundational theory
draft superseded by `aif_theory.pdf`; it is not counted among the seven.

---

## Part I — Where the project stands

aif answers two questions about a contig against a reference: the identity of the aligned part (ANI) and the
fraction of the contig that aligns (AF). It does so from a sketch costing **0.88 bits per base** — 44% of
2-bit sequence, and about a ninth of what the same selected k-mers would cost stored exactly as 64-bit hashes —
so that a 200,000-genome database is **77–82.5 GB and fits in one machine's memory**. That
single property is what the whole project is built on: it converts all-vs-all sequence comparison from a
cluster job into a database query.

The seven reports form a ladder: theory predicts the error, a simulation benchmark confirms it, real genomes
test it, three applications (viral clustering, gut-catalogue contamination, the HGT atlas) exercise it, and an
overview synthesises. The ladder is intact — each rung's claims are supported by the one below.

**The state of the central claim.** As of 2026-12-02 the methods claim is better founded than it was a week
ago, and narrower than it briefly appeared. aif alone searches the full atlas (141.3 M windows, 655 Gbp) in
8.0 h at 56% cross-genus recall; a two-stage design (aif screens, minimap2 confirms), scored with the segment
criterion applied to the truth and the caller alike, reaches **75.4% cross-genus recall at 100% precision**
(83.5% at ≥ 1 kb) against a search-stage ceiling of 75.6%. The confirm stage is therefore essentially lossless
and every remaining miss sits at aif's ANI detection floor (~0.88; at k = 20 the model's
lowest identity level is 0.8645).

Two earlier statements are **superseded** (2026-12-01, `criterion_plan.md`). The figure "89.4% recall vs
LexicMap 70.9%, precision 58.5%" was measured with the whole-HSP rule on both sides; precision was never 58.5%
and recall was never 89.4% against a consistent criterion. And aif's search does not beat LexicMap's: uncapped,
LexicMap finds 100% of truth partners, and at an equal candidate budget of 128 the two are indistinguishable
(aif 32.1–34.7% vs LexicMap 29.0–35.8%). What survives is a cost-and-shape claim, not an accuracy win — aif's
screen returns a median of **10 candidates per window in 42 s**, a list small enough to confirm exhaustively,
where LexicMap at `-n 0` emitted 120 M rows for 13,543 windows and did not finish.

**The state of the biology claim.** Shared habitat predicts recent exchange at a Mantel–Haenszel odds ratio of
2.0 (complete genomes) to 4.8 (isolates), and the effect survives every control applied: same-project
exclusion, mobile-gene filtering, alignment-based truth, lineage stratification, and pathogen/clinical removal.
Human-associated and human-made habitats are the hubs. The exposure is sampling and diversity, not analysis.

**The two weaknesses that matter.** (1) The accuracy criterion is inconsistent across the project and the
caller and truth do not share one — see `report_hgt/criterion_plan.md`. (2) Seven reports, no single
manuscript. Packaging and demos are a deliberate, deferred decision, not an oversight.

---

## Part II — The seven reports

### 1. `aif_theory.pdf` — The Theory of aif
*Tiered Bloom-filter FracMinHash sketches for contig ANI and alignment fraction* (`report_theory/`)

**Purpose.** Derive what the estimator can and cannot do, before measuring it — so that benchmark results are
predictions confirmed rather than observations rationalised.

**Setup.** An analytic model plus Monte-Carlo checks (`scripts/mc_check_theorem1.py`). The sketch: canonical
*k*-mers of the reference whose selection hash falls below a threshold (~12% of them) go into two cache-blocked
Bloom filters, one per hash range, with FPRs ≈ 0.6% and 10%. The query tests every selected *k*-mer of the raw
contig in its tier; hits and misses, in contig order, are read by an HMM with one unaligned state and 28
aligned states spanning identities 86.5%–99.95% at *k* = 20. AF is the posterior aligned length; containment is
the FP-corrected hit rate over the aligned part; ANI is its *k*-th root with a bias correction, or the
posterior-mean identity for mosaic contigs. A contig is reported when the likelihood ratio against "all
unaligned" is at least e¹⁰.

**Results.**
- Containment and ANI are unbiased to *O*(1/(*nsθ*)), with a closed-form variance **simulation confirms to
  within 3%**.
- At equal bits, aif's standard deviation is ~half that of exact FracMinHash and 1.1–1.6× the floor of
  comparing every *k*-mer.
- The two-tier hedge keeps detection working to ~85% ANI, costing 26–30% of attainable containment efficiency
  at ≥99% ANI.
- Detection has a **parameter-free false-report bound** per reference, e^(−λ), which data beat by two orders of
  magnitude. Sensitivity is predictable: half of contigs detected from 172 bp at 95% ANI, 854 bp at 90%, 3.5 kb
  at 86%, none below ~82% at *k* = 20.
- AF is identifiable from query positions alone, but resolution is limited by the model's lowest identity
  levels, which **absorb unaligned stretches up to ~1.5 kb inside alignments and ~0.5 kb at contig ends**.
- Mosaic contigs read high by a power-mean bias; the heterogeneity test and posterior-mean ANI remove it unless
  part of the contig lies below the level grid.
- Database search is exactly pairwise search on the references it evaluates; at GTDB scale the *screen* decides
  which those are, and it misses short divergent contigs.

**Critical analysis.** This is the strongest document in the set and the project's main intellectual asset. The
theory is genuinely predictive — Theorem 1 predicts the benchmark's RMSE to within 0–17% (median 4%), which is
rare in tool papers and is the right kind of evidence.

Its real value is that it **names its own failure modes before anyone else can**: the absorption of unaligned
stretches into low-identity levels is the root cause of the AF over-call seen in every downstream report, and
the theory says exactly why. The report even quantifies the fix (dividing the redraw prior of the lowest eight
levels by 10 would shorten the break-even from 1.5 kb to 0.8 kb inside alignments). That fix has **not been
implemented** — v1.7's local-identity AF is a partial, post-hoc remedy. This is the clearest case in the
project of a known, derived improvement left on the table.

The second untaken improvement is positional anchors on the reference, which would permit colinearity checks,
chimera detection and the indel span-discrepancy correction. It is named in the theory and recurs as a
limitation in four of the six other reports. The cost analysis exists; the implementation does not.

Weaknesses: the calibration guarantee is finite-sample but holds only for contigs resembling the calibration
set, which is an exchangeability assumption that later reports show does not fully hold (coverage drops to
92–93% on GTDB's diverse taxa). And the database-scale threshold (λ ≥ ln *R* + ln(1/α)) is argued but not
tested — a database null experiment is proposed and never run.

---

### 2. `aif_benchmark_report.pdf` — Implementation and benchmark against skani
*(`report_bench/`)*

**Purpose.** Beat skani on contig ANI and AF error at equal sketch budget, across scenarios covering the
theory, and record time and memory.

**Setup.** Four complete bacterial genomes spanning GC content serve as references and as contig templates:
*E. coli* K-12 MG1655 (4.64 Mbp, 51% GC), *B. subtilis* 168 (4.22 Mbp, 44%), *P. aeruginosa* PAO1 (6.26 Mbp,
67%), *S. aureus* NCTC 8325 (2.82 Mbp, 33%). Each contig is a reference segment, reverse-complemented with
probability ½, mutated with substitutions plus (in some conditions) indels or heterogeneous rates, and
optionally padded with foreign sequence or built from two distant loci. **28 conditions, 25 contigs per genome
each, 2,800 contigs total.** Truth is exact by construction: ANI = 1 − substitutions/aligned columns (indel
columns excluded); AF = homologous bases / contig length. A **second, freshly generated benchmark** is used
once, for confirmation.

**Results.**
- **Targets met.** skani's ANI MAE (1.117 pp pooled; 1.448 pp condition mean) and AF MAE (7.43; 9.98 pp) were
  the targets. aif reaches **0.357 / 0.502 pp ANI (3.1× / 2.9× lower)** and **0.39 / 0.51 pp AF (19× / 20×
  lower)**, while reporting 8.3 pp more contigs.
- **Uniform.** aif's errors are lower for both metrics in **28 of 28 conditions**, on both benchmarks.
- **Budget efficiency.** aif at 0.44 bits/base (half skani's budget) beats every skani preset including
  `--slow` at 3.33 bits/base, on both errors.
- **Resources.** Peak memory ≤15.5 MB vs 19.0 MB. Faster on query sets of tens of Mbp; slower only when a few
  hundred contigs meet a newly sketched reference.
- **Theory confirmed.** Theorem 1 predicts RMSE to within 0–17%, median 4%.

**Critical analysis.** The design is honest in the ways that matter: a held-out main benchmark, a fresh
confirmation benchmark used exactly once, equal-budget comparison, and tuning confined to a disjoint set. The
28-of-28 sweep is a strong result and the budget-efficiency finding (beating `--slow` at one-eighth its bits)
is the single most quotable number in the methods case.

The honest caveat, which the report itself states, is that **the comparison is not entirely fair to skani**:
skani was designed for genome-scale comparison, and its contig mode uses neither its learned ANI model nor its
database screening. Beating a tool outside its design envelope is a weaker claim than it looks, and a reviewer
will say so. The real defence is that the *contig* problem is the one that matters for MAGs and metagenomes —
but the report could make that argument more forcefully.

Second: contigs are simulated from four genomes with a single reference each. The evolutionary model
(substitutions ± indels) is simpler than real divergence, which is mosaic, repeat-laden and varies along the
genome. The report acknowledges this and the real-genome report answers it — correctly sequenced.

Third: aif is **asymmetric** — it needs the query's raw sequence, while skani compares sketch to sketch. For
all-vs-all use this is a genuine architectural disadvantage; the theory recommends *b*-bit FracMinHash, not
implemented.

Fourth: the indel bias is real and understated by the headline. aif counts an indel as ~one substitution, so
ANI is biased low by about the indel rate (−0.5 pp at 10% indel fraction, −1.0 pp at 20%); skani is less
affected (−0.2, −0.6). At 20% indels aif's advantage nearly vanishes (0.98 vs 1.09 pp). Reference anchors would
fix it. This is the one condition class where the 28-of-28 claim is technically true but thin.

---

### 3. `aif_real_genomes_report.pdf` — aif on real genomes
*Draft assemblies and MAGs from the skani benchmark data* (`report_real/`)

**Purpose.** Test whether the simulation result survives real assemblies, whose divergence varies along the
genome and which contain mosaic segments, repeats, mobile elements, uneven contig lengths, and (for MAGs)
fragmentation and contamination. This is the largest report (39 tables) and the project's workhorse.

**Setup.** Sets follow the skani paper's benchmark data (Shaw & Yu, *Nature Methods* 2023). **B. cereus group
(D2):** 80 draft assemblies stratified by published ANIm (18 each in 85–90, 90–95, 95–98%; all 8 in 98–99.5%;
18 at ≥99.5%) against *B. anthracis* 52-G. **E. coli (D3):** 48 random drafts against K-12 MG1655. **MAG bin
2328:** 48 random MAGs from Pasolli et al., reference = the most contiguous MAG (N50 597 kb), excluded from
queries. **GC extremes:** 24 *P. aeruginosa* (66% GC) vs PAO1, 24 *S. aureus* (33% GC) vs NCTC 8325.
**Negative controls:** 8 *E. coli* vs *B. anthracis*, 8 *B. cereus* vs *E. coli*. Contigs <500 bp removed;
selection deterministic (seed 20261121). Truth is MUMmer, blastn-audited.

**Results.**
- **Contig ANI.** Lowest error on every set. Pooled **0.50 pp** vs 0.68 (skani) and 0.61 (`--slow`), while
  reporting more contigs. On contigs every configuration reports: 0.39 vs 0.68 pp.
- **Contig AF.** **2.6 pp** vs 9.4 (skani) and 4.3 (`--slow`).
- **Short contigs (0.5–1 kb).** skani reports 23% of homologous contigs; aif reports **95%**. AF error 39 vs
  4.3 pp; paired ANI error 0.92 vs 0.49 pp. This is the most decisive result in the report.
- **Genome level.** aif aggregated matches ANIm best (0.190 pp MAE over 224 genomes) vs skani 0.237 and fastANI
  0.247. But skani `--slow` has the best genome AF.
- **Speed.** v1.4 single-threaded: 2.92 s vs skani 3.27 s across the five sets; at 8 threads 0.86 s vs 2.72 s.
  (v1.1 was 20–55% slower and did not scale with threads — a real engineering arc.)
- **Uncertainty.** Calibrated intervals cover held-out real contigs at nominal rate (94.4% ANI, 94.2% AF at
  95%). skani reports no uncertainty at all.
- **Database mode (v1.5–1.6).** Against 2,005 genomes, then GTDB scale: contig classification, contamination
  screening, identity maps, held-out confirmation with frozen defaults, and comparison with Kraken2, CheckM2
  and GUNC.

**Critical analysis.** The short-contig result is the project's strongest single empirical finding and the one
with the clearest practical consequence: on 0.5–1 kb contigs skani reports under a quarter of homologous
contigs and aif reports nearly all. The accompanying "9× lower AF error" should **not** be quoted bare: it is
the pooled AF MAE, which scores an unreported contig as AF = 0, so it mostly measures the coverage gap twice.
On the 438 contigs both tools report, aif's AF error is 0.96 pp against skani's 2.21 and its ANI error 0.49
against 0.92 — a real but 2–2.3× advantage, not 9×. Metagenomic assemblies are full of such contigs.
This is where aif is not merely competitive but categorically better.

The report is unusually candid, and three admissions deserve weight. First, **aif over-estimates ANI by ~2.6 pp
below 90% identity** and sometimes over-calls AF — the absorption problem the theory predicted, now measured on
real data. Positional anchors would fix it; they remain unimplemented. Second, **no tested correction improves
both contig AF and genome-level ANI** — a local identity prior cuts held-out contig AF error 13% but raises
genome ANI error, so the defaults were left unchanged. That is an honest report of a genuine tension, not a
failure, but it means a known defect persists by choice. Third, **interval coverage drops to 92% on GTDB's
diverse taxa** because calibration used five bacterial species; exchangeability is assumed, not demonstrated.

The scaling caveat is the most consequential for the project's future: at 200,000 references each screening key
reads ~1,200 random cache lines, affordable at ≤128 keys per contig but **growing linearly with database
size**. Beyond GTDB an inverted index or reference clusters would be needed. The current design has a ceiling,
and it is roughly where the project is now operating.

The truth itself is uncertain at 85–90% identity, where tools and aligners disagree by several points. The
blastn audit is the right response, but it bounds the problem rather than removing it. Finally, the bin
comparison uses simulated bins whose host species are all in the database, which favours reference-based
methods (aif, skani) over gene-based ones (CheckM2, GUNC) — the report says so, which is correct, but the
comparison should not be quoted without that qualifier.

---

### 4. `aif_viral_clustering_report.pdf` — aif for viral genome clustering
*vOTU-level ANI and AF of phage genomes against BLAST, skani and vclust* (`report_viral/`)

**Purpose.** Test aif outside bacteria, on a task with an established community standard (vOTU clustering at
95% ANI / 85% AF), against a purpose-built competitor (vclust).

**Setup.** **INPHARED** (release 14 April 2025): all complete phage genomes from GenBank excluding RefSeq
duplicates — 28,665 genomes, 10,000 drawn at random (seed 31), not dereplicated, so pairs occur at every
identity. **GPD** (Gut Phage Database): 142,809 viral contigs ≥10 kb from gut metagenomes, 71% genome fragments
by CheckV; 10,000 drawn at random. GPD was dereplicated at 95%, so the sample is rich in near-threshold
rejections and partial overlaps. **Tuning set:** 3,000 further INPHARED genomes, disjoint (seed 32), used only
to choose `--af-min-ident`. **Truth:** all-vs-all `blastn -task megablast -evalue 1e-5`, with ANI/AF computed
as CheckV's `anicalc.py` (bitscore-sorted, >10% query-overlap dropped; ANI = length-weighted identity of kept
alignments; AF = merged aligned fraction of the shorter sequence). A vOTU edge is ANI ≥95% and AF ≥85%.

**Results.**
- **ANI near thresholds.** aif 0.57 pp (INPHARED), 0.63 pp (GPD); skani 0.99 / 1.10 (`--small-genomes` 0.89 /
  0.94); vclust 0.34 / 0.55. At 95–98% true identity aif has the **lowest error of all four tools** on INPHARED
  (0.48 pp vs vclust 0.80). At 80–90% it has the **highest** — its detection floor.
- **AF definition.** Default AF over-estimates BLAST's by 5–12 pp on partially aligned pairs, because the model
  counts divergent homologous stretches megablast's 28-mer seeds do not align. `--af-min-ident 0.88` (chosen on
  the disjoint tuning set) cuts near-threshold AF error from 6.3 → 2.5 pp (INPHARED) and 7.2 → 3.2 pp (GPD).
- **vOTUs.** aif edge F1 0.938 / 0.902, cluster ARI 0.896 / 0.807. Beats skani (0.915 / 0.833; 0.888 / 0.723)
  and `--small-genomes`. **vclust is best** (F1 0.970 / 0.948; ARI 0.937 / 0.893).
- **Cost.** All-vs-all of 10,000 genomes at 16 threads: aif 5–8 s (database build included), skani 2–4 s,
  vclust 35–74 s. Peak memory ~2 GB (aif), 0.1–0.4 GB (skani), 4–4.6 GB (vclust). BLAST truth: 39–139 s at 56
  threads.

**Critical analysis.** This is the most intellectually honest report in the set, and the only one where aif
**loses its headline comparison**: vclust is better on every clustering metric. The report states this plainly
and positions aif as 5–10× faster at second-best accuracy. That is the correct framing and it costs nothing —
reporting a loss here buys credibility for the wins elsewhere.

The AF-definition finding is the most transferable insight in the whole project: **"AF" is not one quantity.**
aif measures homology down to its ~84% detection floor; BLAST measures what megablast's 28-mer seeds align.
These differ by 5–12 pp on partially aligned pairs, and the gap is a definitional choice, not an error. That
insight recurs — it is exactly the issue now at the centre of the HGT criterion problem (see
`criterion_plan.md`), where the same mismatch between local and extended alignment definitions produced an
apparent 40% error rate that was really a criterion disagreement.

The weakness is scale and generality. Both samples are 10,000 sequences; **IMG/VR-scale clustering (millions)
was not attempted**, and at that scale aif's per-reference estimators and screening would dominate memory,
where vclust's sparse design is the benchmark to beat. `T = 0.88` was tuned on INPHARED alone; GPD confirms the
*direction* of the gain, but the optimum may differ by data source — a tuned constant generalising across two
datasets is suggestive, not established. And aif's intervals were calibrated on bacterial contigs against
MUMmer, never recalibrated against BLAST on viral pairs, so uncertainty here is uncalibrated. Finally, all
tools were scored with the same greedy centroid clustering, but vclust also offers Leiden and others that were
not evaluated — so vclust's margin may be understated.

---

### 5. `aif_uhgg_contamination_report.pdf` — aif on the human gut genome catalogue
*Cross-genus shared sequence and core-anchored contamination in 286,621 UHGG v3.0 genomes* (`report_uhgg/`)

**Purpose.** Apply aif to a real biological question at catalogue scale: how much of the human gut genome
catalogue is shared between genera, and how much of that is contamination rather than transfer?

**Setup.** 286,621 UHGG v3.0 genomes (55.7 million contigs, 707 Gbp) screened against the GTDB R232 database
with aif v1.7 (frozen v1.6 defaults plus the v1.7 AF fix). Search ran 128 parts one at a time on 48 threads
with the 82.5 GB database in page cache. Contamination is called **only when the foreign contigs of a source
species carry a core gene** — a deliberately conservative anchor. Independent checks: Kraken2 on the same
references, MGnify CheckM2 bins, fragmentation strata, recurrence in other strains of the species, GC, and
same-sample controls.

**Results.**
- **Cost.** Each part 56–76 s; **8,082 s total** for 55.7 M contigs / 707 Gbp = 6,900 contigs or 35 genomes per
  second, 88 Mbp/s. Peak memory 89 GB, mostly the memory-mapped database.
- **Shared sequence is common and mostly not contamination.** 64% of MAGs and 74% of isolates have ≥1 contig at
  ANI ≥95%, AF ≥0.5 to another genus. Non-mobile ones in MAGs carry 0.29–0.70× the core-gene density of
  unflagged contigs of the same length, and 71–74% of their genes are hypothetical. Mobile-element hallmarks
  mark another 212,503 contigs.
- **A mixture of two kinds.** Isolates show what transferred DNA looks like (flagged contigs carry almost no
  core genes). Measured against isolates and unflagged MAG contigs, **45% (44–46%) of non-mobile flagged MAG
  bases look like misbinned genome fragments** — 68% for contigs <2 kb, 25% for ≥20 kb.
- **Core-anchored contamination.** 9.6% of MAGs have some, 2.7% ≥1%, 0.20% ≥5%. Isolates: 1.5%, 0.47%, 0.02%.
  Within species MAGs exceed isolates by 7.8 pp, in 207 of 228 species that differ.
- **Independent agreement.** Rate rises 3.9% → 32.6% across MGnify CheckM2 contamination bins, and 0.55% → 4.9%
  (at ≥1%) with fragmentation. Kraken2 puts 95.0% of anchored MAG contigs in the source genus (2.0% in the host
  genus) and 83.6% of length-matched controls in the host genus. 94% of anchored MAG contigs were found in no
  other genome of the species, vs 76% of accessory and ~50% of isolate contigs.
- **Sources.** Mostly abundant gut genera: *Bacteroides* 17%, *Phocaeicola* 9%, *Roseburia* 5%; 889 source
  genera. 549 MAGs are ≥5% contaminated at a median CheckM2 contamination of 3.2% — and **143 of them have
  CheckM2 below 2%**, i.e. aif finds contamination CheckM2 misses.
- **Accuracy vs other tools.** minimap2 most accurate (top-hit ANI error 0.32 pp vs aif 0.75; AF 2.73 vs 3.58;
  foreign-call F1 0.881 vs 0.871). LexicMap has lowest AF error (1.4 pp) and highest weighted precision (0.95)
  at lower recall (0.81). aif finds the best reference for **89.5% of contigs, more than any other tool**.
  sourmash F1 0.844; skani reports a hit for only 66.5% of contigs (F1 0.578); Kraken2 0.609 (flags 5.4% vs a
  true 3.1%); CAT 0.411 (assigns a genus to only 37%).

**Critical analysis.** The scientific finding here is genuinely useful and under-appreciated: **45% of
non-mobile cross-genus sequence in gut MAGs is misbinned, not transferred**, with the share strongly
length-dependent (68% under 2 kb, 25% over 20 kb). Anyone inferring HGT from MAGs without that correction is
inflating their estimate, and the 143 MAGs flagged by aif but passed by CheckM2 (<2%) is a concrete, checkable
claim about a widely used tool.

The methodology is careful in the right place. Core-gene anchoring is a conservative call rule, and the
convergence of four independent lines of evidence (CheckM2 gradient, fragmentation gradient, Kraken2 agreement,
recurrence) is the correct way to argue without a truth set.

But **there is no truth set**, and that is the report's defining limitation. Every contamination call rests on
indirect evidence; the screen sees only sources with a GTDB relative; and it misses roughly half of 1%
contaminations that carry no core gene. The rate estimates are therefore lower bounds of unknown tightness.

Two design exposures deserve naming. First, the strata come from **aif's own screen calls** and the foreign
rule was fixed on aif's pilot — weights correct the sampling, but the benchmark is partly self-selected, which
favours aif. The report says so; it should be quoted with that qualifier. Second, the **reference-label
problem** is a cautionary tale worth preserving: the pre-specified rule judged "another genus" by GTDB labels,
and because GTDB R232 files five *E. coli*/*Shigella* assemblies under other genera, isolates initially looked
*more* contaminated than MAGs (20.7% vs 9.8%) — an artefact that reversed the headline finding until caught.
That is a good catch and a standing warning about taxonomy-label-derived criteria.

Finally, the accuracy comparison concedes that **minimap2 is more accurate** on every metric that matters here.
aif's defence is cost (2 h vs 10 days for the catalogue) and that it finds the best reference more often than
anything else. That defence is sound but it is a cost argument, not an accuracy argument, and the report is
right not to blur them.

---

### 6. `aif_hgt_atlas_report.pdf` — Recent gene exchange across the bacterial tree
*An aif atlas of DNA shared at ≥99% identity among 199,923 GTDB R232 species representatives* (`report_hgt/`)

**Purpose.** The project's flagship application: replicate and extend Smillie et al. (2011), who were limited
to 2,235 genomes by all-vs-all alignment, at ~90× the scale.

**Setup.** Every genome is cut into 5 kb windows and searched against all 199,923 GTDB R232 species
representatives. **Complete-genome tier:** 10,296 complete isolate genomes (44.5 Gbp, 8.9 M windows) — both
sides complete, so contamination cannot mimic transfer. **Full atlas:** all 199,923 representatives (655 Gbp,
141 M windows); since 80% are metagenome-assembled, a shared block counts only if its contig extends beyond it
and both genomes carry it. Habitat labels come from free text (half the complete genomes have none). Ecology is
tested against phylogeny by Mantel–Haenszel odds ratios stratified by taxonomic distance, with bootstrap CIs.
Validation: 400 random cross-genus calls aligned with MUMmer and BLAST; recall measured by megablast over all
windows of 60 random complete genomes against a 2,000-genome universe.

**Results.**
- **Cost.** Complete-genome tier **39 minutes on 48 threads**; full atlas **8 hours**. minimap2 and LexicMap on
  the same collection would need 3–9 days (minimap2's GTDB index is 2.08 TB, searched in 27 parts).
- **Precision.** MUMmer confirms 342/400 (85.5%) at the strict criterion; BLAST 345 (86.3%). Of the rest, 39
  align at 98–99% (below threshold but clearly shared) and one does not align. aif's identity differs from
  MUMmer's by 0.23 pp.
- **Recall.** At the level the analyses use (genome pairs sharing ≥1 kb between genera), aif with 128
  candidates finds **76% of BLAST's pairs at 98% precision**; at window level 52% at 94%.
- **Extent.** Among complete genomes, **22% share ≥1 kb at ≥99% with another genus, 14% with another family,
  5.6% with another phylum**, linking 1,116 genera in 6,528 genus pairs. Full atlas: 23% with another genus,
  7.5% with another phylum; reduced-genome symbionts (Patescibacteriota, Nanobdellota) share least.
- **What moves.** Shared blocks are enriched for metal resistance (OR 6.4 vs background windows of the same
  genomes), transposases (4.6), integrases (4.1), AMR (2.6), conjugation (1.9), and depleted for housekeeping
  (ribosome 0.21). Resistance genes are **8.2% of genes on blocks shared across phyla**.
- **Ecology.** At fixed taxonomic distance, same-habitat genomes are twice as likely to share DNA (MH OR 2.0,
  95% CI 1.5–2.5), concentrated in one connected group: gut, other host sites, food, engineered systems.
  Between orders, gut genomes share 14× the expected rate and engineered 20×, while soil, plant and freshwater
  exchange 5–17× *less*. Among 14,881 habitat-labelled isolates the effect is stronger (OR 4.8, 4.1–5.6; gut
  28×).
- **MAG artefact.** Among MAGs the same-habitat excess *grows* with taxonomic distance — the opposite of
  transfer. Tracing 59,700 MAGs to source samples explains it: MAGs of one sample share DNA at rates that
  barely fall with distance, and MAGs from other studies of the same habitat share **3× the housekeeping genes**
  of isolate transfers, as fragments of co-occurring organisms would.
- **What a catalogue loses (Section 8).** Unbinned SPIRE contigs carry transferred DNA at **3.34× (2.47–4.16)**
  the length-matched binned rate, and are mobile-rich (4.6% vs 1.7%) and ribosome-poor (1.3% vs 4.0%). Binning
  discards transfer DNA.
- **Pathogen resistance (Section 9).** 5,941 UHGG pathogen isolates: 70% of pathogens share AMR genes across
  genera vs 0.8% of random DNA; 42% cross phyla.

**Critical analysis.** This is the report with the highest ceiling and the most exposure.

**What is solid.** The cost result is real and large (39 min vs 3–9 days; 8 h for the full atlas). The
validation is properly two-sided — precision by independent alignment, recall by exhaustive megablast — which
most tool papers skip. The ecology result has survived an unusual number of controls: same-project exclusion,
mobile-gene filtering, alignment-based truth (OR 2.03 vs 2.00 — essentially unchanged), equal recall across
habitats (61% same-habitat vs 63% different), lineage stratification, and removal of pathogen lineages and
clinical isolates. Each of those was a way the result could have died, and it did not.

**The MAG finding is the most original contribution.** It is a *two-sided* bias, which is what makes it
interesting: MAGs simultaneously **add** spurious sharing (co-occurring fragments, detected by the
grows-with-distance signature and the 3× housekeeping enrichment) and **lose** real sharing (binning discards
unbinned contigs that carry 3.34× the transfer DNA). Either alone would be a caveat; together they are a
methods finding that affects everyone inferring HGT from metagenomes.

**The principal exposure is the habitat headline.** "Human-made habitats are the hubs of recent exchange" is
the claim most likely to be attacked, and the attack is not about analysis but about data: natural environments
are under-sampled and vastly more diverse, so a transfer partner is simply less likely to have been sequenced.
The report's defence — taxonomic stratification removes composition effects, and recall does not depend on
habitat — addresses *detection* bias but not *diversity* bias. A measured diversity normalisation has not been
done, and until it is, the correct reading is "in the sequenced record", which the abstract does say. The
conclusion should not be stated more strongly than that.

**The biology is a replication.** Smillie et al. 2011 found the habitat effect; this finds it at 90× the scale
with better controls. Scale and rigour are a real contribution but they are not a new idea, and a high-impact
reviewer will say the headline conclusion was already known.

**Three technical caveats are material.** (1) Counts are lower bounds: ~a quarter of BLAST's exchanging pairs
are missed, and widely shared elements can exceed 128 candidates per window. (2) One genome per species, so
within-species exchange is invisible; ≥99% means recent but is not dated; direction of transfer is not
inferred. (3) Most importantly, the mosaic-window issue — "a short stretch at ≥99% within a longer alignment at
lower identity, for which aif reports the identity of the whole aligned part" — was described here as "a
definitional difference rather than missed homology". **That judgement has since been confirmed and quantified
** (2026-12-01): all 144 such disputed calls re-verify at block level, 81 as embedded blocks and 47 lost below
megablast's reporting floor. The report was right, but it treated as an aside what is in fact the central
criterion question for the whole atlas. That is what `criterion_plan.md` now addresses.

---

### 7. `aif_method_and_results.pdf` — aif: method and results
*From pairwise queries to GTDB scale* (`report_overview/`)

**Purpose.** Synthesise the method and every result into one document — the closest thing the project has to a
manuscript.

**Setup.** No new experiments; it restates method (sketch, containment and ANI, segmentation and AF,
confidence intervals, database mode, identity maps, implementation) and results across all applications
(simulated contigs, real genomes pairwise, calibrated intervals, size/accuracy/time Pareto, 2,005-genome
database search, GTDB scale, held-out confirmation with frozen defaults, contamination screening, identity
maps, viral clustering, Kraken2/CheckM2/GUNC, the gut catalogue, and gut-contig comparison at v1.7).

**Results.** Consolidated; the substantive numbers appear in reports 1–6.

**Critical analysis.** Its value is the **"Limitations and open items"** section, which is the most useful page
in the project — a single consolidated statement of what aif cannot do:

- Below ~90% identity aif misses pairs, over-estimates ANI by ~2.6 pp, sometimes over-calls AF. Positional
  anchors would allow colinearity checks. *(Unimplemented, named in four reports.)*
- AF measures homology to the ~84% detection floor; matching an alignment convention is a **choice**, made
  explicit by `--af-min-ident`. v1.7 removes most of the over-call, but gut contigs still read 2 pp high,
  heterogeneous simulated contigs lose ~5 pp, and `--segments` maps still show absorbed stretches as aligned.
- **Alignment is more accurate.** minimap2 on bacterial contigs and vclust on viral genomes beat aif, at a much
  larger index or run time (on gut contigs minimap2 halves aif's ANI and AF error but would take 10 days for
  the catalogue against 2 h). aif's niche is stated precisely: *accuracy per stored bit, uncertainty, and
  segmentation at database scale.*
- Baselines incomplete: Kraken2 at one size, CAT on gut contigs only, MMseqs2 not run; bin comparison favours
  aif.
- Biology rests on indirect evidence with no truth set.
- Engineering: AVX-512 required, one host for timings, **no packaging yet**, search memory ≈ database size.
- Calibration scope limited; GTDB coverage 92–93% and not re-measured at v1.7.

That the project can state its own limits this crisply is a strength. The weakness is structural, not
intellectual: **this document is a synthesis, not a story.** It is organised by method and by experiment rather
than around a claim, so it reads as a catalogue. Converting it into a manuscript means choosing one argument —
most plausibly "recent exchange concentrates in human-associated and human-made habitats, measured by a search
that makes all-vs-all a database query" — and subordinating everything else to it. That choice has not been
made, and it is the main thing standing between the project and a submission.

One further note: the limitation "alignment is more accurate" was briefly marked out of date on the strength of
the two-stage result. **That reversal did not survive** the criterion fix and the uncapped LexicMap run
(2026-12-01), and the concession stands — with its shape corrected. aif does not out-recall an uncapped
alignment-based search and should not claim to; its ceiling is its ANI detection floor (~0.88), which no candidate
budget lifts. What it does is reach 100% precision at 75.4% recall from a candidate list cheap enough to
confirm exhaustively. The overview should be revised to say that, rather than to withdraw the concession.

---

## Part III — Cross-cutting assessment

### What is established

| Claim | Evidence | Strength |
|---|---|---|
| Accuracy per stored bit beats sketching competitors | 28/28 conditions; beats skani `--slow` at 1/8 the bits | strong |
| Short contigs are the decisive advantage | 0.5–1 kb: 95.3% of homologous contigs reported vs skani 23.5%; on the contigs both report, AF error 0.96 vs 2.21 pp and ANI 0.49 vs 0.92 pp. On SPIRE metagenome contigs 92.8% vs 4.9% | strong, two independent benchmarks |
| Theory predicts the error | Theorem 1 within 0–17%, median 4% | strong |
| Domain-scale search on one node | 199,923 genomes, 655 Gbp, 8 h; 77–82.5 GB index in memory | strong |
| Two-stage reaches alignment-grade precision cheaply | 75.4% recall at 100% precision against a 75.6% search ceiling; 83.5% at ≥ 1 kb | strong; **not** a recall win over LexicMap |
| MAG-based HGT inference is biased two ways | adds (3× housekeeping, grows-with-distance) and loses (3.34× unbinned) | strong, original |
| 45% of non-mobile cross-genus gut MAG sequence is misbinned | four independent lines; no truth set | moderate |
| Shared habitat predicts recent exchange | MH OR 2.0–4.8, survives six controls | strong as replication |
| Human-made habitats are hubs | engineered 20×, gut 14–28×; soil/plant/freshwater 5–17× below | exposed to diversity/sampling |
| Uncertainty quantification | calibrated intervals at nominal rate; no competitor offers any | strong, under-sold |

### The recurring weakness

One defect runs through every report: **below ~90% identity, aif over-estimates ANI by ~2.6 pp and over-calls
AF**, because the HMM's lowest identity levels absorb unaligned stretches. The theory derives it, the
simulation benchmark shows it, the real-genome report measures it, the viral report hits it at 80–90%, and the
overview concedes it. The theory also specifies two fixes — a prior on identity for level switches (quantified:
break-even 1.5 kb → 0.8 kb) and positional anchors on the reference. **Neither is implemented.** v1.7's
local-identity AF is a partial remedy. This is the highest-value unexecuted engineering item in the project.

### The definitional thread

A second thread, only recently recognised as one: **"alignment fraction" and "identity over a region" are not
single quantities**, and tools that appear to disagree often use different definitions. It appeared first in
the viral report (aif's AF vs BLAST's AF differ 5–12 pp; `--af-min-ident` makes the choice explicit), was
noted as an aside in the HGT atlas (mosaic windows as "a definitional difference rather than missed homology"),
and has now been quantified as the dominant term in the two-stage precision measurement — 144 of 144 disputed
calls were criterion disagreements, not errors. Recognising this as one recurring phenomenon rather than three
local caveats is a genuine insight and is worth foregrounding in any manuscript.

### What would a high-impact reviewer say

1. The main biology replicates Smillie et al. 2011; scale and controls are the contribution, not the idea.
2. Natural environments are under-sampled and far more diverse, so low per-pair exchange may reflect diversity,
   not less transfer. The "human-made hubs" headline is exposed here.
3. The accuracy benchmark is thin: 227 cross-genus truth windows, 60 query genomes, a 2,000-genome universe.
4. Recall is 52–89% depending on configuration; counts are lower bounds.
5. Seven reports, no single story.
6. No released tool. *(Deliberately deferred until the applications are certain — a sequencing decision.)*

### Venue

1. **Nature Microbiology / PNAS** — biology-first, atlas as resource. Best fit for what exists.
2. **Nature Methods** — moved up; the two-stage result supplies the capability claim it needed.
3. **Genome Research / Genome Biology** — safest acceptance.
4. ~~Nature Biotechnology~~ — drop. It published LexicMap in September 2025, and needs packaging plus a
   translational demo.

---

## Part IV — Open work

**Immediate (queued):** the criterion tasks in `report_hgt/criterion_plan.md` — C1 (score the truth with the
caller's criterion) and C3 (permutation null) first, roughly a day together. They convert the criterion from an
exposed judgement call into a measured result, and they gate the headline numbers of the atlas.

**Then:** C2/C4/C5 follow nearly for free; C6 (widen the benchmark) is compute-bound and can run alongside.

**Deferred by decision:** packaging, release and the translational demo — to be taken up once the applications
are established.

**Known and unexecuted:** the identity-prior fix and positional anchors (both specified in the theory);
diversity normalisation for the habitat headline; a single manuscript.
