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
| 1 | Sampling-effort / diversity control of the habitat result (within-study pairs; excluding pathogen and clinical isolates; diversity normalisation, e.g. engineered vs soil) | 0.5-1 day | decides whether "human-made habitats are the hubs of recent exchange" is a headline or a caveat | in progress |
| 2 | Head-to-head with LexicMap on atlas windows (GTDB index on disk from the gut benchmark, data/compare/lexicmap) | ~1 day | methods claim against the newest competitor (needed for Nature Methods / Nature Biotechnology) | todo |
| 3 | Release: atlas tables + simple browser; package aif | 1-2 days | citations, reuse; resource value | todo |
| 4 | Barriers to exchange (GC difference, cell envelope, defence systems) | 1-1.5 days (+2-6 days compute if defence systems are called on all genomes) | possible new biology; uncertain | todo |
| 5 | One manuscript around a single story | several days | required for the higher tiers | todo |

Decision rule after step 1:
- habitat effect survives the sampling/diversity controls -> biology paper (Nature Microbiology / PNAS level):
  "Recent gene exchange across the bacterial tree is concentrated in human-associated and human-made habitats",
  atlas as resource, MAG artifact and resistance genes as supporting results.
- it does not -> methods paper (Nature Methods level after step 2, Genome Biology without): aif + atlas showcase,
  MAG artifact as a methods finding.

## Done (impact items from the first assessment)

| Item | Result | Commit |
|---|---|---|
| minimap2 cost claim fixed | measured against the whole 2.08 TB GTDB index: 3-5 days, 110-190x aif (was "12 days", linear scaling) | 075edd5 |
| MAG sample provenance + gene content | co-sample pairs nearly all same-project; co-habitat fragment artifact found by content | c4838ff |
| Resistance genes of pathogens (Section 8) | 5,941 UHGG pathogen isolates; 70% vs 0.8%; bridges; habitat pattern = general ecology | 0512a25 |
| Recall-by-habitat check | ecology from minimap2 alignment: MH 2.03 vs 2.00; recall 61% vs 63% | cbac333 |

## Log

- 2026-11-29: plan written; step 1 started.
