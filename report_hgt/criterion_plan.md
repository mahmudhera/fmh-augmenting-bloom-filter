# What counts as a recent transfer: criterion tasks

Status: **queued, not started** (2026-12-01). Each task names the experiment it is trying to make better, what
is wrong with that experiment today, what to do, and how we will know it worked.

## The problem in one paragraph

A recent transfer is recognised by DNA that is *anomalously identical* relative to the genomic background of the
pair. Every number in the atlas depends on how "anomalously identical" is operationalised, and right now the
project uses **three different operationalisations in three places**:

| where | criterion | consequence |
|---|---|---|
| `report_hgt` prose / Smillie et al. | >= 99% identity over >= 1 kb | the stated criterion |
| `hgt_twostage.py` (`BP_MIN`) | >= 99% over >= 500 bp | the benchmarked criterion |
| atlas filter | ANI >= 0.97, >= 500 aligned bp | the criterion that produced the atlas |

Worse, the **caller and the truth do not use the same one**. The caller takes the best *local* >= 99% block; the
BLAST truth takes HSP-level `pident` over a whole-window HSP. Measured on 2026-12-01: all 144 cross-genus calls
the truth rejects re-confirm at >= 99% over >= 500 bp when megablast is handed the block alone. That is a
criterion mismatch, not an accuracy result, and it is currently reported as 58.5% precision.

## C1. Score the truth with the same criterion as the caller

**Experiment it improves:** the two-stage benchmark (`bench_real/hgt_twostage.py`, `hgt_sweep.py`) and Table 1
of `report_hgt` (precision/recall against BLAST). This is the single most load-bearing fix: it makes every
accuracy number in the methods claim mean what it says.

**What is wrong now.** `hgt_validate.py:blast_chunk` runs megablast with `-outfmt "6 qseqid sseqid pident
length qstart qend"`, and `hgt_twostage.py:truth_set` accepts a pair when some HSP line has `pident >= 99` and
`length >= 500`. megablast extends a high-identity core into diverged flanks, emits one HSP, and HSP containment
cleanup means the core is never emitted separately. So the truth cannot represent a transfer with diverged
flanks. Proven on `GCA_019316985.1|0|390000` vs `GCF_900636535.1`: megablast emits exactly one HSP, 5,015 bp at
95.733%, while the core is 3,306 bp at 99.43%. Of the 144 disputed calls, 81 are embedded blocks, 47 vanish
below the `-perc_identity 95` reporting floor, 16 are borderline.

**Do.** Re-run `blast_truth` with the alignment itself in the output (`-outfmt "6 ... btop"`, or `-outfmt 5` /
`cs`-style), parse each HSP's mismatch positions, and extract **maximal segments at >= 99% identity**. Define the
truth on those segments. Keep the old truth alongside so both can be reported.

**Done when.** Precision and recall are both computed against a segment-level truth, and the 144 disputed calls
are either confirmed (expected) or rejected on the same footing as every other call. Cost: the all-vs-all
megablast re-run plus a parser. Note `-perc_identity 95` must be lowered or removed, or the 47 floor-loss cases
stay invisible.

## C2. Adopt the local maximal-segment criterion as primary

**Experiment it improves:** every call count in `report_hgt` - the 22% / 14% / 5.6% cross-genus/family/phylum
figures, the 6,528 genus pairs, the full-atlas 23% / 7.5%.

**Do.** Primary criterion: **>= 99% identity over >= 1 kb, between genomes of different genera, measured on the
best local alignment segment.** Local, not whole-window. >= 1 kb rather than >= 500 bp because it is what Smillie
et al. used, what the report already claims, and the conservative choice - which matters when the criterion is
doing this much work. The cross-genus requirement remains the genome-level background control.

**Done when.** One criterion is stated once in the methods and applied in the code, the report and the atlas.

## C3. Permutation null: are embedded blocks real discontinuities?

**Experiment it improves:** the adjudication (`bench_real/hgt_adjudicate.py`) and, through it, the defence of
C2. This converts "we think these 144 are transfers" into a measured false-discovery rate.

**What is wrong now.** The adjudication shows the 144 disputed calls are *real alignments*, but a >= 99% block
inside a 96% alignment could also be a conserved core in a vertically inherited gene. The flank-discontinuity
evidence is suggestive, not decisive: median 6.1 pp jump, 98% >= 3 pp, 63% >= 5 pp, 23% >= 10 pp.

**Do.** For each alignment of L columns with M mismatches, permute the mismatch positions uniformly and record
the longest segment at >= 99% over >= 1 kb. Repeat ~1,000 times to get a null distribution; compare the observed
block. Report the fraction of calls whose observed block exceeds the null - that is an empirical FDR for the
embedded-block criterion. **Run a codon-aware variant too** (permute within codon position) for coding regions,
since third-position clustering produces some high-identity stretches without transfer.

**Done when.** We can state "X% of embedded >= 99%/>= 1 kb blocks exceed what mismatch clustering alone
produces", with the codon-aware figure as the conservative bound.

## C4. Report the pair's background identity with every call

**Experiment it improves:** `report_hgt` call tables and the ecology analysis.

**Do.** For each call, record the pair's genome-wide ANI (or the flanking identity of the containing alignment)
beside the block identity. A transfer shows a large gap; a conserved core does not. We already measured this for
the disputed set (block 811 bp at 99.19% inside 2,418 bp at 96.01%); make it a routine output.

**Done when.** The distribution of (block identity - background identity) is a figure, and reviewers asking
"how do you know this is not conservation?" are answered with data rather than argument.

## C5. Publish the criterion sensitivity, do not hide it

**Experiment it improves:** the headline numbers of `report_hgt` and the two-stage table.

**Why.** Cross-genus recall moves **55.5% -> 89.4%** across screen thresholds, and the criterion choice moves
precision from 58.5% to near-total agreement. A reader cannot calibrate the claim without seeing this.

**Do.** One table: >= 500 bp vs >= 1 kb, whole-window vs local segment, with and without a discontinuity
requirement, each with recall/precision and the resulting atlas-level percentage.

## C6. Widen the benchmark

**Experiment it improves:** the entire accuracy claim of `report_hgt` Section 3 and the two-stage result.

**What is wrong now.** The truth is 629 windows / **227 cross-genus** from 60 query genomes against a
2,000-genome universe. That is a slender basis for a headline accuracy claim against a competitor published in
Nature Biotechnology. It is also cheap to fix - the cost is megablast time, not design.

**Do.** Scale the query set and the universe (more query genomes, a universe in the tens of thousands), and
re-run C1's segment-level truth on it.

**Done when.** The cross-genus truth is in the thousands, and the recall/precision figures carry a CI.

## Order

C1 and C3 first - together roughly a day, and they turn the criterion from an exposed judgement call into a
measured result. C2, C4, C5 follow from them almost for free. C6 is compute-bound and can run alongside. The
sub-window screen experiment (previously "step 3") ranks **below all of these**: the screen is not the
bottleneck (95.2% of the truth is already in the candidate list), the criterion is.
