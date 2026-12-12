# HGT atlas: impact plan

Living list of the analyses that decide what kind of paper the aif HGT atlas becomes. Update the status column and
the log at the bottom as items are done. Report: `aif_hgt_atlas_report.pdf` (source `report_hgt/main.ms`); branch
`hgt-atlas`.

## Re-evaluation (2026-11-30, after steps 1-2 and the recall check)

Now a credible candidate for a top microbiology / ecology venue (Nature Microbiology, Nature Ecology & Evolution,
PNAS, Nature Communications) as a biology paper with the atlas as resource. Nature / Science / Cell remain a stretch:
the result says WHERE recent exchange happens, robustly, but not yet WHY. As a pure methods paper the LexicMap result
caps it (LexicMap is more accurate; aif wins on cost by 150-200x), so Genome Research / Genome Biology are the
realistic methods venues, Nature Methods only if framed as enabling atlas-scale analyses.

| objection | status |
|---|---|
| repeats Smillie 2011 | partly answered: 90x scale, controls, engineered systems as a hub, natural habitats depleted within lineages |
| recall could differ by habitat | closed: alignment truth gives the same odds ratio (2.03 vs 2.00); recall 61% vs 63% |
| lineage composition / pathogen sampling | closed: odds ratio 4.2 within lineages without pathogens; contrast 3-14x vs 0.15-0.33x |
| engineered = gut bacteria in sewage | closed (2026-11-30): 82% of the 514 engineered isolates are in non-host genera (Acinetobacter, Aquipseudomonas, Flavobacterium, Thauera, ...); 381 from wastewater/sludge, 102 from bioreactors/compost |
| diversity of natural communities | argued from literature only (engineered systems are species-rich yet top-ranked) |
| habitat labels coarse, half missing | open |
| speed vs newest competitor | closed, honestly (**restated 2026-12-02**): uncapped, LexicMap finds 100% of truth partners; at an equal candidate budget of 128 the two are indistinguishable (aif 32.1-34.7% vs LexicMap 29.0-35.8%). aif's ceiling is its ANI detection floor (~0.88; the k = 20 level grid stops at 0.8645). The claim is cost and shape - a median of 10 candidates per window in 42 s, confirmable exhaustively to 100% precision - not "finds more". See the correction below. |
| why human-made habitats? | open, and narrowed (**2026-12-02**): not cargo. Item A finds the gene content of transferred DNA indistinguishable between host/engineered and natural habitats once matched on lineage and scored against each genome's own background (AMR 1.11, 0.89-1.35; metal 0.80; engineered flat on every class at 325 families). The mobile-and-resistance signature is universal, so the habitat effect is contact rate, not selection on what moves. See "Item A done" below |

Revised next steps (ranked):
| # | step | effort | buys |
|---|---|---|---|
| 0 | **What the catalogue loses** (`hgt_unbinned.py`): 120 SPIRE metagenomes, 8 habitats, binned vs unbinned contigs of the same assemblies searched against GTDB | 1-2 days | the mirror of Section 7.5 | **done**: unbinned contigs carry multi-family blocks 3.3x as often (2.5-4.2), length-matched, and their shared DNA is mobile-rich / ribosome-poor; report Section 8, Tables 19-20 |
| A | Gene content by habitat: are the genes moving in engineered and host habitats the ones selected there (metal, biocide, antibiotic resistance, mobile elements), against natural-habitat pairs? Uses the existing annotation of shared blocks | 0.5 day | a mechanism-level "why" (selection): the strongest lift toward a top-tier story | **done, negative** (2026-12-02): the cargo is the same everywhere; the habitat effect is contact rate, not content. Report Section 10, Tables 24-25, Figure 5 |
| B | Habitat labels from BioSample attributes / environment ontology for the half without labels | 1 day | power and credibility of every habitat result |
| C | Measured diversity: per-habitat richness from data (EMP supplementary, MAG catalogues) instead of literature | 0.5-1 day | closes the last ecology objection |
| D | Release (atlas tables, browser; package aif) | 1-2 days | resource value, citations |
| E | Barriers (GC, envelope, defence) | 1-1.5 days+ | possible second biology result |
| F | One manuscript (biology-first, method + atlas as resource) | several days | required |

## Correction to the re-evaluation above (2026-12-02)

Two things in the 2026-11-30 block no longer hold. Read them as superseded, not as current guidance.

**"LexicMap is more accurate" is not the right statement.** The window/pair counts it rested on were scored
with the whole-HSP rule, which discards embedded high-identity cores on both sides (`criterion_plan.md`, C5).
Rescored with the segment criterion applied to truth and caller alike, the two-stage pipeline reaches **75.4%
cross-genus recall at 100% precision** (83.5% at >= 1 kb) against a 75.6% search ceiling. Separately, the
uncapped LexicMap run shows its search is not the limiting factor - its reporting cap is - and at an equal
budget of 128 candidates the two tools are indistinguishable. So neither "LexicMap is more accurate" nor the
later "aif covers 76.7% vs LexicMap 35.8%" should be quoted. The defensible claim is cost and shape.

**The methods venue read is unchanged, and C7/C7b did not lift it.** The second application (recruiting the
short contigs binning discards; `criterion_plan.md`, C7 and C7b) is strong validation - 40.5 Gbp searched,
binning 33.8% -> 56.3% of assembled bases, 95.8% recall against a megablast truth, 88.9% alignment-confirmed
precision - and it contains the project's single strongest head-to-head: **92.8% vs skani's 4.9% at 0.5-1 kb**,
19x, on real metagenomic contigs. But Kraken2 matches or beats aif on that same task (99.9% any-call, 93.1%
genus), so "recruiting short contigs to references" is not a capability gap aif uniquely fills. What is unique
is the *output*: a named genome with ANI and AF that alignment can confirm, where Kraken2 returns an LCA taxon.
Biology-first venues for the atlas; Genome Research / Genome Biology for a methods paper; Nature Methods a
reach without a released tool.

## LexicMap as the confirmer (2026-11-30): screening does not help it either

Asked whether LexicMap could be the second stage. Run: aif screen at ANI >= 95% -> 19,763 candidate genomes ->
LexicMap index of those (1,826 s, 71 GB) -> search (3,290 s).

| method | cross-genus recall | precision | seconds |
|---|---|---|---|
| LexicMap, whole GTDB | 0.709 | 0.982 | 4,436 |
| aif screen + LexicMap on 19,763 candidates | **0.709** | 0.976 | 5,158 (42 + 1,826 + 3,290) |
| LexicMap on the 2,000-genome truth universe | 0.969 | 0.909 | 960 |

**Identical recall, slightly worse precision, 16% slower.** Screening is strictly worse than running LexicMap on
everything.

**Why, and a correction.** On seeing 0.969 on the 2,000-genome universe I said LexicMap's recall was limited by
database size. That was wrong. LexicMap keeps the top 128 genomes per window; 6,800 of the 19,763 candidates (34%)
are same-genus relatives of the 60 query genomes, and they fill that list whatever the database size. A screen
cannot remove them - they are the highest-identity candidates, so any screen keeps them. The 2,000-genome universe
scored well only because it is an artificially thin database holding 728 of the candidates and few of the queries'
relatives; it is not a fair baseline. The lever on LexicMap's recall is its top-N parameter, not the size of the
database: at -n 0 it was projected at ~17 h for these queries on full GTDB.

**Conclusion for the two-stage idea.** Dead with both confirmers tested. minimap2 contributes its own 59% precision;
LexicMap contributes its own 70.9% recall, which the screen cannot lift. What survives is the screen itself:
95.6% of BLAST's cross-genus windows retained while 90% of the database is discarded, in 42 s. That is a useful
property, but no confirmer tested turns it into a better accuracy-per-cost than LexicMap alone.

## Two-stage benchmark outcome (2026-11-30): the screen works, the claim does not

`bench_real/hgt_twostage.py`, `results_hgt/twostage.json`. Tested the proposal below (screen with aif, confirm with
an aligner). **It does not deliver "alignment-grade accuracy at sketch-tool cost".** Reported as measured.

What is established, and is useful:
- **aif's search is far better than aif's calls.** Its raw candidate list at 512 candidates per window contains
  95.6% of BLAST's cross-genus windows (89.5% at 128), against 51.5% for its calls at ANI >= 99%. The sketch's
  identity estimate, not the search, is what discards them. 42 s for 52,055 windows against all of GTDB.
- **The screen removes 90% of the database**: candidates at ANI >= 95% span 19,763 genomes (9.9% of GTDB,
  14.3% of its bases).

What fails: **accuracy is set by the confirmer, and minimap2 is a poor one.** Against the BLAST truth of Table 1:

| method | cross-genus recall | precision | time |
|---|---|---|---|
| aif alone (512 cand., ANI >= 99%) | 56.4% | 93.4% | 42 s |
| screen >= 95% + minimap2 (union >= 500 bp) | 77.1% | 58.9% | 260 s |
| screen >= 95% + minimap2 (single block >= 1 kb) | 63.9% | 73.2% | 260 s |
| screen >= 95% + minimap2 (single block >= 2 kb) | 30.4% | 87.3% | 260 s |
| LexicMap, whole GTDB | 70.9% | 98.2% | 4,436 s |
| exhaustive minimap2, 2,000-genome universe only | 86.8% | 58.8% | 390 s |

LexicMap dominates both tightened points on BOTH axes. Only the loose point exceeds its recall, and there precision
is 39 points worse. The two-stage pipeline inherits minimap2's own precision against BLAST (58.8%), which the report
already explains: its assembly preset cuts divergent regions into identical fragments. Tightening to a single >= 1 kb
block raises precision to 73% but costs 13 points of recall - the over-calls and the true calls are not separable
this way.

Not run, because it would be circular: confirming with BLAST against this truth set reports ~100% precision by
construction. Projected cost only: confirming the candidates with BLAST would take ~57 min against 6.7 h for
exhaustive BLAST on the same queries (7x), at the screen's 95.6% recall ceiling.

**Consequence for venue.** The methods claim stays "a screen that removes 90% of the database while keeping 96% of
the answer, in 42 s", not "alignment-grade accuracy at sketch cost". That is honest infrastructure, not a
dominance result, and it does not close the accuracy gap with LexicMap. The Nature Biotechnology case below is
therefore weaker than written, not stronger: its first prerequisite failed. Biology-first venues remain the best fit.

## Venue assessment (2026-11-30): Nature Biotechnology

Asked specifically about Nature Biotechnology. Verdict: a stretch, and the weakest fit of the realistic options.

**The argument that works.** Projected to full-atlas scale the LexicMap benchmark crosses from "slower" to "not
feasible": 141.3 M windows would take LexicMap 103-139 days (its two measured rates) against aif's measured 8.0 h,
a factor of 308. The complete-genome atlas is 39 min against 6.5 days. A capability claim - domain-scale all-vs-all
in hours rather than months - is the right shape for this venue, which has precedent for scalable search
infrastructure (MMseqs2 2017; BIGSI 2019). aif's 77 GB index is memory-resident on one node; LexicMap's 505 GB is
not, hence its ~560x degradation on spinning disk.

**What sinks it as the paper stands.**
1. We documented our own accuracy deficit (LexicMap 71/98 vs 52/94 on windows, 84/100 vs 76/98 on pairs). For
   anything but the largest analyses, "use the more accurate tool" is the obvious reviewer response.
2. No released tool. This venue expects installable, documented, tested software with an adoption path.
3. The strongest results are biological, and this venue does not publish microbial ecology. Targeting it means
   discarding the best material to compete where we place second.

**What would make it viable, in order of value.**
- Build and benchmark the TWO-STAGE pipeline (aif screens, an aligner confirms). If it reaches LexicMap-level
  recall at a fraction of the cost, the claim becomes "alignment-grade accuracy at sketch-tool cost", which is far
  stronger than "fast but less accurate". All the data to test it already exists (~half a day). Bound to check
  first: aif's recall as a SCREEN at ANI >= 0.97, not at >= 0.99 - stage 2 cannot recover what stage 1 never proposed.
- Package and release (bioconda, docs, tests, versioning).
- Turn the AMR section into a translational demonstration (screen a new clinical isolate against all 200k
  representatives in seconds to find its resistance reservoirs). Today it is a figure, not a product.

**Venue ranking as of now.**
1. Nature Microbiology / PNAS - biology-first, atlas as resource. Best fit for what exists today.
2. Genome Research / Genome Biology - methods plus application; safest acceptance.
3. Nature Methods - needs packaging and the capability framing.
4. Nature Biotechnology - needs all of the above plus the translational demo.

The two-stage benchmark is worth doing regardless of venue: it converts a documented weakness into a design
argument and is required for options 3 and 4.

## Verdict (2026-11-29)

Not yet a Nature/Science/Cell paper. Now a strong paper for Genome Biology, Genome Research, Nature Communications
or NAR. Nature Methods or Nature Microbiology is within reach with the steps below. The work is rigorous; what is
missing is one finding that changes what people think, or a head-to-head showing the method beats the newest
competitors.

## What is established

| Claim | Evidence | New? |
|---|---|---|
| Recent-transfer search over all of GTDB on one machine | 8 h for 655 Gbp; complete genomes 39 min vs 3-5 days for minimap2 (110-190x) | yes |
| Accurate calls | 98% genome-pair precision vs BLAST; 92% confirmed by minimap2 alignment | supports the method |
| Shared habitat predicts recent exchange | MH odds ratio 2.0 (complete), 4.8 (isolates); survives same-project exclusion, mobile-gene filter, alignment truth (2.03); recall equal across habitats (61% vs 63%) | replication of Smillie et al. 2011 at 90x scale |
| Human-made habitats are hubs | engineered 20x, food x engineered 20x; soil, plant, freshwater 5-17x below expectation | partly new; open to the sampling/diversity objection |
| MAG-based transfer inference is inflated | same-habitat MAG pairs carry 3x the housekeeping genes of isolate pairs | new methods finding |
| Pathogens' resistance genes cross genera | 70% vs 0.8% of random DNA (complete-genome partners); 42% cross phyla; bridge genera | mostly known qualitatively |

## What a high-impact reviewer would say

1. The main biology repeats Smillie et al. 2011 (scale and controls are the contribution).
2. Natural environments are under-sampled and far more diverse, so their low per-pair exchange may reflect diversity
   or sampling, not less transfer (the "human-made hubs" headline is exposed).
3. The speed claim lacks the newest competitors (LexicMap; minimap2 on phylogenetically compressed collections).
4. Recall is 62-76% (shown not to bias the habitat comparison; counts are lower bounds).
5. Seven reports, no single story.

## Next steps, ranked by impact per effort

| # | Step | Effort | What it buys | Status |
|---|---|---|---|---|
| 1 | Sampling-effort / diversity control of the habitat result (within-study pairs; excluding pathogen and clinical isolates; diversity normalisation, e.g. engineered vs soil) | 0.5-1 day | decides whether "human-made habitats are the hubs of recent exchange" is a headline or a caveat | **done**: survives (see log); report Section 7.6, Table 18 |
| 2 | Head-to-head with LexicMap on atlas windows (GTDB index on disk from the gut benchmark, data/compare/lexicmap) | ~1 day | methods claim against the newest competitor (needed for Nature Methods / Nature Biotechnology) | **done**: LexicMap more accurate, aif 150-200x faster (see below); report Section 3 |
| 3 | Release: atlas tables + simple browser; package aif | 1-2 days | citations, reuse; resource value | todo |
| 4 | Barriers to exchange (GC difference, cell envelope, defence systems) | 1-1.5 days (+2-6 days compute if defence systems are called on all genomes) | possible new biology; uncertain | todo |
| 5 | One manuscript around a single story | several days | required for the higher tiers | todo |

Decision rule after step 1:
- habitat effect survives the sampling/diversity controls -> biology paper (Nature Microbiology / PNAS level):
  "Recent gene exchange across the bacterial tree is concentrated in human-associated and human-made habitats",
  atlas as resource, MAG artifact and resistance genes as supporting results.
- it does not -> methods paper (Nature Methods level after step 2, Genome Biology without): aif + atlas showcase,
  MAG artifact as a methods finding.

## Step 1 outcome (2026-11-29): biology-paper direction

`bench_real/hgt_sampling.py`, `results_hgt/sampling_controls.json`. Within-study pairs were too few (only 1,035 of
14,881 isolates carry a non-umbrella BioProject), so the controls are lineage strata (each lowest common taxon its own
stratum) and removal of priority-pathogen lineages and clinical isolates; diversity argued from literature richness.

| | rank strata, all | lineage strata, no pathogens |
|---|---|---|
| MH odds ratio, isolates | 4.77 (4.04-5.63) | 4.16 (3.45-4.94) |
| MH odds ratio, complete | 2.00 | 2.30 (1.73-3.23) |
| gut, between orders (isolates) | 27.8 | 3.3 (2.9-4.0) |
| engineered | 13.3 | 6.1 (3.3-11.6) |
| other host sites | 12.9 | 14.4 (5.5-25.1) |
| soil | 0.16 | 0.33 (0.15-0.57) |
| plant / freshwater / sediment | 0.05 / 0.11 / 0.27 | 0.15 / 0.26 / 0.19 (upper bounds < 1) |
| food x engineered | 20.4 (complete) | 0.6-3.5, n.s. within lineages |

Survives -> biology paper. Revised headline: recent exchange is concentrated in host-associated and engineered
habitats (3-14x within lineages, without pathogens) and depleted in soil, plant, freshwater and sediment (0.15-0.33x).
Drop the food-engineered claim (pathogen-driven). Lineage strata are conservative (single-habitat lineages give no
contrast). Remaining open: richness is argued from literature, not measured; habitat labels for half the genomes.

## Step 2 outcome (2026-11-30): LexicMap is more accurate; aif is 150-200x faster — SUPERSEDED

> **Superseded 2026-12-01/02.** Scored with the whole-HSP rule, which discards embedded high-identity cores on
> both sides. The accuracy comparison does not survive the criterion fix and the uncapped LexicMap run; see
> "Correction to the re-evaluation above" and `criterion_plan.md` (C5, LexicMap uncapped). The timing holds.


`bench_real/hgt_lexicmap.py`, `results_hgt/lexicmap_bench.json`. LexicMap 0.10.1, top 128 genomes (aif's budget), on
the 52,055 BLAST-set windows against all of GTDB R232, scored exactly as Table 1. Whole LexicMap index (505 GB) on the
NVMe SSD (user allowed ~505 GiB on /home; copies deleted afterwards).

| | aif (128 cand.) | LexicMap (top 128, SSD) |
|---|---|---|
| windows between genera, recall / precision | 52 / 94 | 71 / 98 |
| genome pairs, recall / precision | 76 / 98 | 84 / 100 |
| search time, same windows | 21.9 s (+ 4.5 min one-off load of 77 GB) | 3,265 s; 4,436 s on a busier node |
| CPU | 859 s | ~105,000 s |
| hard drive instead of SSD | unchanged (index in memory) | ~560x slower (384 windows in the 4.5 h cap) |
| all genomes (LexicMap default) | - | ~17 h projected |
| complete-genome atlas | 39 min (measured) | 6.5-9 days projected |

aif with 256 candidates matches LexicMap's pair recall (84/96). LexicMap's index does not fit in 503 GB RAM (-w took
400 GB and was OOM-killed). Positioning for a methods paper: aif is the scalable screen (atlas-scale in hours on one
node, index in memory, high precision); aligners are more sensitive per window but 100-200x the cost. A two-stage
design (aif screen, aligner confirmation) is the natural recommendation. Operator error: the first full LexicMap SSD
run's output was deleted by mistake and the run repeated for scoring (identical calls).

## Done (impact items from the first assessment)

| Item | Result | Commit |
|---|---|---|
| minimap2 cost claim fixed | measured against the whole 2.08 TB GTDB index: 3-5 days, 110-190x aif (was "12 days", linear scaling) | 075edd5 |
| MAG sample provenance + gene content | co-sample pairs nearly all same-project; co-habitat fragment artifact found by content | c4838ff |
| Resistance genes of pathogens (Section 8) | 5,941 UHGG pathogen isolates; 70% vs 0.8%; bridges; habitat pattern = general ecology | 0512a25 |
| Recall-by-habitat check | ecology from minimap2 alignment: MH 2.03 vs 2.00; recall 61% vs 63% | cbac333 |

## Log

- 2026-11-29: plan written; step 1 started.
- 2026-11-29: step 1 done: habitat effect survives lineage strata and pathogen removal; report Section 7.6 (21 pages).
- 2026-11-30: step 2 done: LexicMap head-to-head (more accurate; aif 150-200x faster, index fits in memory); report Section 3.
- 2026-11-30: re-evaluation written; engineered isolates checked (not gut taxa).
- 2026-11-30: step 0 done (SPIRE unbinned contigs): MH 3.34 (2.47-4.16) length-matched; overlap test RAISED it (2.44 -> 2.53 -> 3.34) and cut binned links 43% vs unbinned 13%, so not a chimera artifact; content 4.6% mobile / 1.3% ribosomal vs 1.7% / 4.0% background. Genus-pair counts censored at the 128-candidate cap and combinatorially inflated - not headlined. Report Section 8 (23 pages).
- 2026-12-02: item A done, **negative**: gene content of transferred DNA does not differ by habitat once lineage-matched and scored against each genome's own background; the habitat result is contact rate, not cargo. Report Section 10, Tables 24-25, Figure 5.
- 2026-12-07 (branch `unbinned-recovery`): assessed a proposal to pick coassembly groups from recurring unbinned fragments (against Bin Chicken and metadata pooling). **Not for this paper**: it is a genome-recovery study and belongs in meta-co-assembler. Pilot on the 120 SPIRE assemblies (`bench_real/hgt_recur.py`, `results_hgt/recur/`):
  - only 4.4% of the 6.96 Gbp of unexplained unbinned DNA recurs as a whole fragment within its habitat (1.3% across studies);
  - 69% of the never-binned DNA that sample pairs share is within one study;
  - "match spans both fragments" selects mobile DNA (2.8% mobile vs 1.4%, ribosomal 1.1% vs 2.2%, circular 5x);
  - aif finds 98-99% of minimap2's recurring fragments in a seventh of the time.

  At most a Section 8 paragraph. See `report_hgt/recovery_assessment.md`.

## Item A done (2026-12-02): the cargo is the same everywhere. The habitat result is contact rate, not content

`bench_real/hgt_gene_habitat.py`, `results_hgt/all_flankcontig_reciprocal/gene_habitat.json`,
`scripts/summary_gene_habitat.py`. Report Section 10, Tables 24-25, Figure 5. No new sequence analysis: the
Section 7.3 annotation re-keyed by habitat, 1,502,115 shared genes against 1,537,056 background genes of the same
46,467 genomes, the same class rules on both sides. A region counts for habitat *h* when its genome has habitat
*h* and at least one cross-genus partner on that region does too (16,153 genomes, 441,122 shared genes).

**The answer to the item's question is no.** Lineage-matched on GTDB family (276 families holding both groups;
9,940 host/engineered against 4,548 natural genomes), as a ratio of two odds ratios - the class's excess on
*shared* DNA over its excess on *background* DNA, so composition is controlled explicitly:

| class | interaction | 95% CI | q (BH) |
|---|---|---|---|
| antimicrobial resistance | 1.11 | 0.89-1.35 | 0.50 |
| metal resistance | 0.80 | 0.61-1.01 | 0.16 |
| conjugation / T4SS | 0.91 | 0.68-1.23 | 0.69 |
| integrase/recombinase | 1.15 | 0.83-1.60 | 0.50 |
| transposase | 1.28 | 1.01-1.68 | 0.10 |
| no KEGG ortholog | 1.15 | 1.09-1.23 | **0.004** |
| transporters | 0.84 | 0.74-0.93 | **0.004** |
| other KEGG ortholog | 0.86 | 0.79-0.91 | **0.004** |
| DNA replication / repair | 1.20 | 1.05-1.38 | **0.026** |

This is a bounded null, not an underpowered one: the AMR interval excludes anything above 1.35. Per habitat,
**engineered systems are the best-powered habitat in the atlas** (325 families carry both engineered and
non-engineered genomes) and are flat on every named class - transposases 1.14, integrases 1.22, conjugation 1.00,
AMR 0.94, metal 0.92, none near significance. Of 143 habitat-by-class tests, seven survive BH; the largest is
**marine** metal resistance (1.61, 1.25-2.11, q = 0.03), a natural habitat.

What *is* universal: in every habitat, shared DNA is enriched for transposases (1.8-8.1x), integrases
(1.7-11.6x), conjugation (2.1-8.9x), metal resistance (1.4-12.9x) and depleted in ribosomal genes (0.08-0.59x).

Controls that hold: pathogen/clinical exclusion (AMR 1.04, metal 0.89), isolates and MAGs separately, genus
instead of family strata, and cross-habitat regions (same enrichments, so this is a property of transferred DNA,
not of same-habitat pairs). Transposases are the one survivor worth a second look - 1.55 (p = 0.011) at genus
strata and 1.73 (p = 0.032) among MAGs, but 1.18 n.s. among isolates and q = 0.10 overall.

**What this changes.** Table 5's raw per-habitat shares (resistance 4.4% of gut shared genes against 1.6% for
soil) do not survive: part is the genomes' own content, the rest is lineage. "Selection in human-made habitats
shapes which genes move" must not be written. The objection row "why human-made habitats?" stays open, and the
answer is now constrained: not cargo. The next mechanism test should be of **contact rate** - what brings
lineages into physical proximity in these habitats - not of gene content. Item E (barriers: GC, envelope,
defence) is the closest remaining candidate and should be re-read in that light.

Limits: biocide/QAC resistance is not a separate class under the Section 7.3 rules (it falls into AMR and
transporters), habitat labels cover 48% of the genomes carrying shared regions, and the permutation p-value
floor is 1/1001 so q values at the floor are upper bounds.

## Two-stage diagnosis (2026-12-01): the screen is fine, the confirm stage is wrong

Steps 1 and 2 were rescorings of files already on disk (`results_hgt/twostage_rescore.json`); both proposed fixes
failed, but the diagnostics located the real defect.

**Step 1 - rethresholding aif does not work.** There is no operating point on (ANI, aligned bp):

| rule | calls | xg recall | xg prec |
|---|---|---|---|
| ANI >= 0.99, >= 500 bp (current) | 462 | 56.4% | 93.4% |
| ANI >= 0.97, >= 500 bp | 4,326 | 70.9% | 13.9% |
| ANI >= 0.95, >= 500 bp | 13,335 | 81.5% | 5.5% |
| no ANI gate, >= 500 bp | 99,834 | 95.2% | 0.9% |

The ANI gate is the only source of precision. The candidate list holds 95.2% of the truth, but below ANI 0.99 the
sketch score carries almost no ranking signal, so there is nothing to tune. The two-stage structure is necessary.
Note also that the 512-candidate cap is NOT the limit: only 495 of 52,055 windows (0.95%) saturate it, median
candidates per window is 5. Close-relative crowding limits LexicMap's top-128 genome list, not aif's.

**Step 2 - matching the truth's own criterion is worth 1.7 points.** Truth requires a single HSP >= 500 bp at
>= 99%; the table scored union coverage. Single block >= 500 bp gives 76.7% / 60.6% against 77.1% / 58.9%.

**The truth set is clean.** Its megablast never approached `-max_target_seqs 5000` (max 448 distinct subjects per
window, p99 = 50); U.fa holds every partner's complete assembly (3,438 contigs, 2,000 genomes, none missing); there
are no split-HSP artifacts; and low-complexity masking is ruled out - FP windows have HIGHER dinucleotide entropy
than true positives (3.96 vs 3.90 median).

**Where the 40% of wrong calls come from.** Of 113 cross-genus false positives (287 calls, 174 agreeing):

| class | n | mm2 block | BLAST HSP | BLAST identity |
|---|---|---|---|---|
| true positives | 174 | 1,640 bp | 1,732 bp | 99.90% |
| FP, BLAST hit but < 99% | 72 | 862 bp | 2,396 bp | 96.04% |
| FP, no BLAST hit at all | 41 | 775 bp | - | - |

In 65 of those 72 (90%) BLAST's HSP is longer than minimap2's block, median ratio 2.03x: minimap2 is reporting a
short high-identity piece carved out of a longer, more diverged alignment - conservation inside a diverged gene, not
recent transfer. The remaining 41 are alignments megablast does not see at all at >= 95%; the confirm runs
`-N 50 -p 0.0 --secondary=yes`, which keeps every repeat mapping minimap2 can produce.

**Next (step 3, revised):** fix the confirm stage, not the screen. Require a >= 99% block to survive extension
(re-check identity over the merged span, or reject a block a longer overlapping alignment contradicts) and stop
keeping every secondary alignment. Those 113 FPs separate 76.7% / 60.6% from roughly 77% / 90%+, which would beat
LexicMap's recall (70.9%) at 17x less time (260 s vs 4,436 s) and turn the two-stage negative into a positive.

## Confirming every candidate (2026-12-01): 89% cross-genus recall at a third of LexicMap's cost — SUPERSEDED

> **Superseded, same day.** The 89.4% / 58.5% pair was measured with the whole-HSP rule on both sides. Against a
> consistent segment criterion the pipeline gives **75.4% recall at 100% precision**, and the recall comparison
> with LexicMap does not stand at all. Kept as the record of how the error was found; do not quote its numbers.


Rather than making the confirm stage stricter, the whole candidate list was confirmed once
(`hgt_twostage.py confirm 0.0`, 2,052,291 pairs over 51,868 genomes, 25,208 calls in 1,367 s on 40 processes).
Results are keyed by (window, partner), so every screen threshold is a subset - no re-running
(`bench_real/hgt_sweep.py`, `results_hgt/twostage_sweep.json`).

| screen ANI | genomes aligned | calls | xg recall | xg prec | seconds |
|---|---|---|---|---|---|
| 0.99 | 2,469 | 390 | 55.5% | 93.3% | 107 |
| 0.97 | 10,258 | 881 | 68.7% | 70.9% | 313 |
| 0.95 | 19,763 | 1,194 | 76.7% | 60.6% | 563 |
| 0.93 | 30,331 | 1,358 | 85.0% | 59.6% | 841 |
| 0.90 | 43,620 | 1,508 | **89.0%** | 58.6% | 1,192 |
| no gate (ANI floor ~0.88) | 51,868 | 1,523 | 89.4% | 58.5% | 1,409 |
| LexicMap, top 128, whole GTDB | - | 626 | 70.9% | 98.2% | 4,436 |

Recall against the published truth beats LexicMap by 18 points at 3.7x less time. Precision against that truth is
58.5%, but that number does not mean what it appears to.

**Every disputed call is a real alignment.** All 144 cross-genus calls the published truth rejects were
re-adjudicated (`bench_real/hgt_adjudicate.py`): minimap2's own >= 99% block was cut out and megablast run on it
alone, with the truth's settings. 144 of 144 confirmed at >= 99% over >= 500 bp. None is an alignment error. The
breakdown of why the truth misses them:

| mechanism | n | share |
|---|---|---|
| block embedded in a longer, more diverged HSP | 81 | 56.2% |
| no megablast HSP at all - extended below the `-perc_identity 95` floor | 47 | 32.6% |
| HSP ~= the block, just under 500 bp or just under 99% | 16 | 11.1% |

Both of the first two are one mechanism: megablast extends a high-identity core into diverged flanks and emits a
single HSP, whose identity then falls below 99% (81) or below the 95% reporting floor and vanishes (47). HSP
containment cleanup means the core is never reported separately. Proven on one pair - for
`GCA_019316985.1|0|390000` vs `GCF_900636535.1` megablast emits exactly one HSP, 5,015 bp at 95.733%, while
minimap2 reports 3,306 bp at 99.43% inside it.

For the 81 embedded blocks the boundary is sharp, which is what a transferred block with diverged flanks looks
like: median block 811 bp at 99.19% inside an HSP of 2,418 bp at 96.01%, a 6.1 pp median discontinuity
(98% >= 3 pp, 63% >= 5 pp, 23% >= 10 pp).

**What is NOT established:** that precision is ~100%. Adding the disputed calls to the truth makes precision
trivially 100% and is circular. The honest statement is that no call is an alignment error, and that whether an
embedded >= 99% / >= 500 bp block counts as HGT is a criterion choice - a recent transfer with diverged flanks and
a conserved core in a vertically inherited gene both produce one. The 16 borderline cases and the lower-
discontinuity tail are genuinely ambiguous. The paper should state the criterion explicitly rather than inherit
whole-window megablast's.

**Consequence for the manuscript:** the two-stage pipeline finds transfers that a whole-window BLAST criterion
structurally cannot report. That is a positive result and a methodological point, not just a speed claim.
