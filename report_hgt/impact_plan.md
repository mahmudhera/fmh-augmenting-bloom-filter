# HGT atlas: impact plan

Living list of the analyses that decide what kind of paper the aif HGT atlas becomes. Update the status column and
the log at the bottom as items are done. Report: `aif_hgt_atlas_report.pdf` (source `report_hgt/main.ms`); branch
`hgt-atlas`.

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

## Step 2 outcome (2026-11-30): LexicMap is more accurate; aif is 150-200x faster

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
