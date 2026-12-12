# Fragment-guided coassembly of what binning misses: assessment

Branch `unbinned-recovery`, started 2026-12-07. Question from the owner: study the proposal below and say whether
it would add anything to our paper.

> Which organisms repeatedly escape genome reconstruction, and can we recover them? Within one well-sampled
> habitat, find groups of samples that share multiple unbinned contig matches, give more weight to matches spanning
> most of both fragments, then coassemble the selected samples. At a fixed compute budget, compare against Bin
> Chicken and pooling by environmental similarity. The strongest result would be a newly recovered genome that
> explains the original fragment matches and predicts where else the organism occurs in held-out samples.

## Verdict

**It does not belong in the atlas paper.** The proposal is a genome-recovery study, a different paper from "where
recent exchange happens". It needs reads, coassemblies, binning and a Bin Chicken comparison: weeks of compute with
an uncertain payoff. It would also add a second, unrelated headline to a manuscript whose standing weakness is
"seven reports, no single story" (impact plan). At most one paragraph from the pilot below fits Section 8, as a
cross-sample view of what binning loses.

**The pilot weakens its premise.** On the 120 SPIRE assemblies already on disk:
- **Novel unbinned DNA rarely recurs.** Of 6.96 Gbp of unbinned contigs >= 1 kb that GTDB does not explain, 4.4%
  reappears as a whole fragment in another sample of the same habitat. 1.3% does so across studies, and 2.4%
  recurs while never being binned in any of the 15 samples. Unbinned DNA that GTDB *does* explain recurs five times
  as often (23.6%).
- **Recurrence follows studies.** 69% of the never-binned DNA that sample pairs share lies within one study, though
  only 7.3% of sample pairs are within one study. Fragment-guided groups would mostly be a study's own samples,
  which pooling by environmental similarity already picks.
- **The weighting picks mobile DNA.** "Spans most of both fragments" selects the least organism-like class:
  - mobile genes 2.8%, against 1.4% on fragments found in no other sample;
  - ribosomal genes 1.1%, against 2.2%;
  - circular contigs five times as common (1.1% against 0.22%).

  Contained matches (the whole fragment inside a longer one) look like the rest of the genome. Containment of the
  shorter fragment is the better weight.
- **Where the signal is strong, it is concrete.** The best-linked sample pairs share 4-9 Mbp of never-binned,
  unexplained DNA. Apart from one plant-associated pair, whose shared DNA looks like host DNA, it is:
  - prokaryote-like, with coding density 0.92-0.97;
  - at 7-13x depth;
  - in short fragments (median 1.3-1.6 kb) that binners skip because of their length.

  One pair crosses studies (two marine samples, 8.4 Mbp), and one crosses countries within a study (Swedish and
  Irish sewage, 5.3 Mbp). Each is a testable target for a single coassembly.

**aif would be the right engine if the study goes ahead.** With one reference per sample, aif finds 98-99% of the
recurring fragments that minimap2 finds, in about a seventh of the time. Precision is 60% (gut) and 46% (marine)
against a single-block alignment truth, mostly from AF over-called on partial matches (the Phase 14 bias), so a
confirmation step is needed. That is the atlas's screen-and-confirm shape, applied to assemblies instead of
genomes.

**Home: meta-co-assembler.** It fits there as a milestone after M15, starting with the one-coassembly test below.

## What the two cited works did

**The census** (Prasoodanan, Maistrenko et al., "Unbinned contigs expand known diversity in the global
microbiome", *Nat Microbiol* 2026; preprint "Hidden but discoverable diversity in the global microbiome",
bioRxiv 2025.06.26.661807; open access, read in full from PMC13171631).

- Data: SPIRE v1.1, 92,187 metagenomes (6,959 removed from SPIRE v1.0 for data type or assembly size),
  23.3 Tbp of contigs, 1,158,468 medium- or high-quality MAGs. Only 2.36 Tbp (10%) of SPIRE's assembly sits in
  those MAGs.
- The "130 marker genes" are GTDB's bac120 and ar53 sets after filtering: 102 bacterial and 28 archaeal markers
  whose species estimates agree within 20% of the median. Marker sequences were clustered with MMseqs2 at 96.5%
  identity, which converts close to one cluster per species.
- Result: about 705,000 bacterial and 27,000 archaeal species-level clusters, of which genomes (isolates, GTDB,
  SPIRE MAGs) capture 17.8% and 24.6%. Counting only clusters seen in at least two independent sequences, the
  lower bound is 249,000 and 12,800. Unbinned species are enriched in uncultivated phyla and in high-GC lineages.
  Soils, wetlands, rhizosphere, freshwater and non-mammalian guts show no slowdown in discovery.
- What it does **not** do: no genome recovery, no coassembly, no sample selection, and no analysis of which
  samples share a hidden lineage. It names Bin Chicken as the tool that makes these genomes accessible.
  "Unbinned" means outside a medium- or high-quality MAG. The Zenodo release (17482698) holds derived tables
  (rarefactions, clade sizes, trees), not a per-sample occurrence matrix of the marker clusters.

**Bin Chicken** (Aroney, Newell, Tyson, Woodcroft, *Nat Methods* 2025, doi 10.1038/s41592-025-02901-1). The
paper is paywalled and bioRxiv refuses automated access, so the points below come from its documentation
(aroneys.github.io/binchicken) and from our own use of it in meta-co-assembler M15.

- Selection: SingleM marker-gene windows from reads; a target is a window that does not match the reference genomes
  at >= 96% (`--appraise-sequence-identity`). Windows must match *identically* across samples ("to reduce the risk
  of forming chimeric bins"), and a target needs >= 10x combined coverage. Groups are pairs by default, ranked by
  the number of feasibly recovered targets. Targets found in more than 100 samples do not seed candidate groups
  (`--max-sample-combinations`, to bound the combinatorics); they are credited only to groups that other targets
  form (`cluster_graph.py`, Bin Chicken 0.15.0 as installed here).
- Global run: 800 coassemblies, 17.8 Tbp, 77,562 genomes, 24,028 novel species, first genomes for 6 phyla. 39%
  more species-level bins than single-sample assembly of the same data (49% in the preprint).
- Baselines: single-sample assembly and 30 random coassemblies. The documentation shows no comparison with pooling
  by metadata, none at equal compute, and no test of whether a recovered genome explains the windows that
  selected its group.
- Our own result (meta-co-assembler M15): on the real 4-sample demo, Bin Chicken recovered the most MAGs (88 + 57)
  at 3.8x our flow's CPU. On CAMI and the hard benchmark its two-sample groups missed genomes that are thin in
  every sample, which only large pools recover.

## Is the proposal new?

The parts all have precedents. The combination is new as far as this search reaches.

| Part of the proposal | Precedent |
|---|---|
| Recurrence across samples reveals organisms that single samples cannot | differential-coverage binning (Albertsen et al. 2013); co-abundance gene groups and metagenomic species (Nielsen et al. 2014; MSPminer 2019); multi-sample binners (VAMB, SemiBin2, COMEBin); Fairy (Shaw & Yu 2024) makes multi-sample coverage cheap |
| Choose samples to pool from shared sequence | Bin Chicken (marker windows); meta-co-assembler M8 (FracMinHash sketches of the reads no catalogue explains, similarity over hashes shared by >= 2 samples); Mash-based grouping in practice |
| Unbinned contigs hold most hidden diversity | the census above; SPIRE |
| Binning loses mobile DNA | Maguire et al. 2020 (82-94% of chromosomes binned, 38-44% of genomic islands, 1-29% of plasmids); our Section 8 (unbinned contigs carry multi-family blocks 3.3x as often) |
| Predict occurrence elsewhere | sourmash branchwater and Logan-Search (k-mer search over most of the SRA); read mapping, sylph |

What would be new: per-sample assemblies' **unbinned fragments** as the pooling signal instead of marker windows or
read sketches, a **both-fragments** weighting, and **held-out occurrence** as the independent test of a recovered
genome.

Three gaps in the proposal as written:

1. **A missing baseline.** Multi-sample binning of the existing single-sample assemblies uses the same recurrence
   (a fragment's coverage across samples) without any coassembly. If it rescues the recurring fragments, pooling
   is unnecessary. It must be an arm at the same compute.
2. **A detection floor.** A fragment exists only where a single sample assembled the organism (roughly >= 3-5x).
   SingleM sees marker reads far below that. The organisms pooling helps most, thin in every sample (M7, M15), are
   invisible to fragment matching by construction. So "organisms marker-guided pooling misses" can only be
   organisms that assemble into fragments in single samples yet stay unbinned. Then the question is why they stay
   unbinned (strain mixtures, short contigs, mobile DNA), not whether pooling would help.
3. **The bar for "newly recovered".** Bin Chicken's global run already harvested public metagenomes (77,562
   genomes). A new genome must be absent from GTDB, the SPIRE species representatives, Bin Chicken's genomes, and
   the habitat's own catalogue (for example GWMC for wastewater), not only from GTDB.

## Pilot: do unbinned fragments recur, and what are they?

`bench_real/hgt_recur.py` (stages extract, align, analyze, annotate, pairs, aifcmp); results in `results_hgt/recur/`
(`summary.json`, `content.json`, `pairs.json`, `aifcmp.json`, per-query `queries.tsv.gz`). The whole pilot took
about half an hour on 16 threads, while another SPAdes job held 26 cores.

**Design.**
- **Samples.** The 120 SPIRE assemblies of Section 8 and C7: 8 habitats x 15 samples, 7-12 studies per habitat.
- **Contig classes**, from C7's recruitment tables:
  - binned: in any SPIRE MetaBAT 2 bin;
  - recruited: a GTDB representative at >= 95% ANI over >= 50% of the contig;
  - relative: the same at >= 90%;
  - unexplained: everything else.
- **Queries.** Every unexplained unbinned contig of >= 1 kb: 3.76 million fragments, 6.96 Gbp. For comparison, one
  in four recruited and relative unbinned contigs is added.
- **Targets.** Every contig of >= 1 kb of the same habitat's 15 samples, binned ones included, so a match to a bin
  in another sample shows that the organism was binned there.
- **Alignment.** minimap2 2.31, `-x asm20 -c` with up to 200 secondary alignments, 13 minutes over all habitats. A
  block counts at >= 95% identity over >= 500 bp in another sample.
- **Recurrence definitions:**
  - whole fragment: a block covering >= 80% of the query;
  - mutual: >= 80% of both fragments;
  - strain level: >= 99% identity;
  - cross-study: a partner sample from another study.

**Recurrence of unexplained unbinned DNA** (% of bases; the last row is recruited unbinned DNA, for comparison):

| habitat | Mbp | any shared segment | whole fragment | mutual | strain level | cross-study | binned elsewhere | never binned |
|---|---|---|---|---|---|---|---|---|
| gut | 448 | 9.6 | 4.2 | 0.7 | 2.5 | 1.5 | 2.0 | 2.2 |
| other host sites | 96 | 34.2 | 19.2 | 5.4 | 11.6 | 10.2 | 8.0 | 11.2 |
| engineered | 609 | 19.8 | 10.1 | 1.9 | 6.5 | 2.8 | 5.3 | 4.8 |
| marine | 1,569 | 7.3 | 3.0 | 0.6 | 1.2 | 1.8 | 1.1 | 1.9 |
| freshwater | 893 | 8.6 | 3.8 | 0.9 | 2.7 | 1.8 | 1.2 | 2.5 |
| soil | 930 | 3.7 | 1.6 | 0.4 | 1.1 | 0.5 | 0.7 | 0.9 |
| sediment | 1,613 | 5.2 | 2.5 | 0.7 | 1.5 | 0.2 | 0.9 | 1.6 |
| plant | 807 | 15.2 | 9.1 | 2.1 | 4.7 | 0.1 | 5.3 | 3.8 |
| **all, unexplained** | 6,964 | 9.0 | 4.4 | 1.0 | 2.5 | 1.3 | 2.0 | 2.4 |
| all, recruited (1 in 4) | 1,470 | 37.6 | 23.6 | 4.1 | 9.9 | 14.9 | 16.9 | 6.7 |

- 95.6% of unexplained unbinned DNA has no whole-fragment match anywhere else in its habitat. Recurrence is
  highest where samples share a host or a study (other host sites, plants, engineered) and lowest in soil and
  sediment. The census names soils and aquatic habitats as the reservoirs of hidden diversity, and soil is where
  recurrence is lowest here, so the method would be weakest where much of the hidden diversity is.
- Half of the recurring DNA (2.0 of 4.4 points) matches a contig binned in another sample. That organism is
  recoverable by ordinary binning there, or by multi-sample binning, without pooling.
- 0.4% (29 Mbp) recurs in three or more samples. The proposal's "groups of samples sharing multiple matches" are
  mostly pairs.
- The robust finding is the study effect: 69% of the never-binned DNA shared between sample pairs is within a study,
  against 7.3% of ordered pairs (9.5-fold).

**What recurring fragments are** (3,000 fragments per class; prodigal and DIAMOND against KEGG, Section 8's classes):

| class | mobile genes | transposase | phage | ribosomal genes | no KEGG ortholog | coding density < 0.6 |
|---|---|---|---|---|---|---|
| unexplained, mutual match | **2.76%** | 1.66% | 0.38% | **1.09%** | 68.8% | 10.4% |
| unexplained, contained match | 1.61% | 0.87% | 0.47% | 2.07% | 65.4% | 6.7% |
| unexplained, partial match only | 2.23% | 1.24% | 0.33% | 1.50% | 69.6% | 8.3% |
| unexplained, no match | 1.43% | 0.72% | 0.35% | 2.22% | 64.2% | 8.6% |
| recruited, recurring | 1.09% | 0.50% | 0.19% | 5.83% | 39.6% | 3.1% |
| recruited, no match | 1.11% | 0.58% | 0.18% | 4.20% | 45.4% | 4.0% |

Circular contigs (exact suffix-prefix overlap of >= 50 bp, counted over all fragments of a class): 1.09% of the
29,581 fragments with a mutual match, 0.10% of the 142,193 with only a contained match, and 0.22% of all 3.76 million
unexplained fragments. The overlaps sit at exactly 141 or 119 bp, the assembler's final k, which is how MEGAHIT
writes a circular contig, so the proxy measures circularity rather than chance repeats.

- **Mutual matches are the most mobile class.** Matches that span both fragments are 1.9 times as mobile as
  fragments that recur nowhere, carry half their ribosomal genes, and are five times as often circular (ten times
  as often as contained matches). A discrete element (a plasmid, phage or transposon) assembles to the same ends in
  every sample. Two pieces of one chromosome from two assemblies almost never do; they give contained or dovetail
  matches.
- **These are lower bounds.** KEGG misses most phage and plasmid genes (64-70% of genes on unexplained fragments
  have no ortholog), so the true mobile share is higher.
- **Markers are rare on these fragments.** Only 3-4% of unexplained fragments carry any ribosomal-protein gene, so
  nearly all recurring fragments are "outside the markers" by default. That says nothing about whether their
  organisms are visible to marker-guided pooling, which reads markers from the reads of the whole organism.

**The best-linked sample pairs** (never-binned unexplained DNA shared as whole fragments; `pairs.json`):

| habitat | pair | Mbp | fragments | median length | depth (median) | GC (10-90%) | coding density |
|---|---|---|---|---|---|---|---|
| plant | JGI_animal_misc, same study | 8.8 | 5,100 | 1.4 kb | 10.6x | 0.38-0.74 | 0.77 (31% < 0.6: host DNA) |
| marine | Raes 2018 SPO -> JGI NSPO (Pacific), cross-study | 8.4 | 5,787 | 1.3 kb | 9.7x | 0.31-0.55 | 0.96 |
| freshwater | Probst 2017 -> Probst 2018 aquifer, same site | 6.6 | 3,815 | 1.4 kb | 6.9x | 0.36-0.61 | 0.92 |
| marine | Nowinski 2019 algal bloom, same study | 6.5 | 3,218 | 1.4 kb | 6.8x | 0.29-0.51 | 0.97 |
| sediment | Peacock 2013 hot spring, same study | 5.7 | 2,521 | 1.6 kb | 13.2x | 0.34-0.56 | 0.93 |
| engineered | Hendriksen 2019 sewage, Sweden -> Ireland | 5.3 | 2,961 | 1.4 kb | 7.2x | 0.31-0.61 | 0.93 |

- **These pairs are the opposite of the dominant pattern.** Each shares Mbp of prokaryote-like DNA at depths that
  assemble but in fragments too short to bin (binners keep >= 1.5-2.5 kb).
- **Several genomes per pair.** The broad GC ranges suggest several genomes in each pair, not one.
- **These are the coassembly targets.** If pooling two samples doubles depth and lengthens these fragments into
  binnable contigs, new genomes should appear. That is the one-coassembly test.

**aif against minimap2 on the same task** (one reference per sample; a pair recurs for aif at ANI >= 0.95 and
AF >= 0.8):

| habitat | minimap2 (index + map) | aif (build + search) | recall | precision (single-block truth) |
|---|---|---|---|---|
| gut, 0.71 Gbp of queries | 100 s | 11.7 + 1.8 s | 98.9% | 60.4% (66.9% against union coverage) |
| marine, 1.87 Gbp of queries | 159 s | 17.9 + 2.9 s | 98.2% | 46.2% |

Of aif's extra calls on gut, 68% are pairs that minimap2 aligns at >= 95% identity but over less than 80% of the
query: AF over-called on partial matches, as in Phase 14. 21% align at 90-95% identity. Raising the ANI gate to
0.97 gives 94% recall at 79% precision (against union coverage). At SPIRE scale, with thousands of samples per
habitat, minimap2's index (28 GB for gut's 3.2 Gbp) no longer fits in memory, but aif's database (1.1 GB for the
same 3.2 Gbp) does.

**Limits of the pilot.**
- **Sparse sampling.** 15 samples from 7-12 studies per habitat bound cross-study recurrence; a habitat sampled
  hundreds of times would show more. The study effect is the robust finding; the absolute rates are lower bounds
  for a dense habitat.
- **A strict "unbinned".** Here it means outside any SPIRE bin, stricter than the census's "outside a medium- or
  high-quality MAG".
- **Only assembled partners count.** Recurrence needs a >= 1 kb contig in the partner sample, so organisms present
  but unassembled there are missed, which is the detection floor above.
- **The truth uses one block per pair.** Counting the union of blocks raises recurring pairs by about 10% (gut
  12,458 to 13,801).

## If it is pursued: a decisive experiment

**Home.** The coassembly study is meta-co-assembler work, not atlas work. That project already has the grouping
machinery (M5 metadata groups; M8 FracMinHash sketches of the reads no catalogue explains), the Bin Chicken
environment and its comparison harness (M15: `bin --contigs` and `assess-bins` score every method's bins the same
way), and the binning ensemble. aif would supply the fragment matching. At SPIRE scale (hundreds to thousands of
samples per habitat, 0.1-1 Tbp of contigs) all-against-all alignment is impractical; aif's database mode, with
one reference per sample, is the atlas-proven way to do it (Pilot, last table).

**Habitat.** Wastewater and activated sludge:
- the atlas's main ecological result (engineered systems as a hub of recent exchange) is there;
- it is sampled across many cities and studies;
- habitat catalogues for the novelty test are already on disk (GWMC, 67 GB; DWGC for drinking water).

In the pilot, engineered samples recur more than any habitat except other host sites (10.1% as whole fragments).
Soils and sediments hold more hidden diversity, but their recurrence is lowest (1.6-2.5%) and their coassemblies
are the hardest.

**Arms, at the same CPU budget** (for example 1,000 CPU-h each, 32 threads). Every arm uses one recovery recipe
(MEGAHIT; MetaBAT 2 + SemiBin2 + DAS Tool; CheckM2; skani dereplication):

| Arm | Groups chosen by |
|---|---|
| A | the proposal: whole-fragment matches of never-binned, unexplained unbinned contigs, mobile-flagged fragments down-weighted |
| B | Bin Chicken 0.15 defaults, with GTDB + SPIRE + GWMC genomes as references |
| C | environmental similarity: study, site and date metadata, groups of the same sizes as A |
| D | no pooling: multi-sample binning of the existing single-sample assemblies, coverage from up to 20 samples (strobealign `--aemb` or Fairy) |
| E | random groups of A's sizes (control) |

**Measures, fixed in advance.**
1. Medium- and high-quality genomes of species absent from GTDB r232, the SPIRE species representatives, Bin
   Chicken's 77,562 genomes and GWMC, per CPU-hour.
2. Target explanation: the share of the fragments (A) or windows (B) that selected a group which land in one of its
   recovered genomes.
3. Held-out prediction: for each new genome, where the selection signal predicts it occurs, against where it is
   found in samples not used for selection (aif containment in their assemblies, or sylph on reads). Reported as AUC.

**Decision rule.** A is worth a paper only if it beats B and D on measure 1 at equal CPU, or recovers a class of
genomes both miss (at least ten novel species unique to A). If A equals C, fragments add nothing over metadata.

**Cost.**
- Compute: 4,000-5,000 CPU-h, about a week of 32-thread time on this host.
- Reads: about 50-100 samples of 3-10 GB each, 0.3-1 TB on /usr1.
- Bin Chicken's SingleM profiles of every candidate sample, unless Sandpiper's precomputed profiles fit its input.
- Wall time with set-up: two to three weeks.

**Cheaper first step (1-2 days).** Take the strongest pair or group from the pilot. Download its reads, coassemble
and bin it, and ask whether a new medium-or-better genome contains the matched never-binned fragments. Run Bin
Chicken and multi-sample binning on the same samples. If no genome emerges, stop there.
