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

---

# C1 and C3 outcome (2026-12-01)

## C1 done. The criterion error was symmetric, and fixing both sides changes the result

`bench_real/hgt_truth_segments.py` (stages `blast`, `segments`, `confirm_seg`, `score`, `null`).

**The new truth.** megablast re-run with `btop` (the per-column alignment trace) and the reporting floor dropped
from `-perc_identity 95` to 80: 423 s, 2.4 GB, 4,534,945 HSP lines, **0 malformed, 0 column-count mismatches**.
The maximal >= 99% segment of each HSP is found by weighting an identity +1 and a non-identity -99 and taking
the longest window summing to >= 0 - an intrinsic property of the alignment, independent of where BLAST chose
to stop extending. The result is a strict SUPERSET of the published truth (all 227 cross-genus entries present):

| truth | cross-genus pairs |
|---|---|
| published (whole-HSP, >= 99% over >= 500 bp) | 227 |
| segment, >= 500 bp | **2,352** |
| segment, >= 1 kb | 637 |

Of the 2,352, only 8.7% sit in an HSP the old rule could have accepted; 34.6% are in HSPs at 95-99% (reported
but rejected) and **56.7% in HSPs at 80-95%, below the old reporting floor entirely**. Sampled pairwise, 8/8
floor-loss cases yield a 508-1,132 column >= 99% segment inside a 1.9-5.0 kb HSP at 91.6-94.9%.

**The same error was in the caller.** `hgt_twostage.confirm_one` required the WHOLE minimap2 alignment block to
be >= 99% (`m/blen >= ANI_MIN`), which rejects an embedded near-identical core exactly as megablast did. Scoring
the old caller against the new truth gave 14.8% recall at 100% precision - the precision confirmed the
hypothesis, the recall exposed the second half of it. Diagnosis of the 2,005 missed entries: **72.5% were
candidates aif proposed and minimap2 had aligned, but the whole-block rule discarded**; 27.3% never candidates
(below aif's 0.88 detection floor); 0.1% genuinely short. A looser preset was NOT the cause - asm10/asm20
recovered 0-0.3% of 300 sampled misses - but on 12/12 sampled, minimap2 had produced an alignment of 954-4,107
columns at 92.9-98.5% containing a 502-1,242 column >= 99% segment.

`confirm_seg` re-runs the confirm with `--eqx` CIGARs and applies the segment criterion to the caller too:
2,052,291 pairs over 51,868 genomes, 123,905 calls in **572 s**.

**Scored with the call threshold matched to the truth threshold:**

| caller | segment >= 500 bp | | segment >= 1 kb | |
|---|---|---|---|---|
| | recall | prec | recall | prec |
| two-stage, OLD whole-alignment rule | 14.8% | 100.0% | 35.9% | 100.0% |
| **two-stage, SEGMENT rule (screen 0.0)** | **76.6%** | **100.0%** | **79.6%** | **100.0%** |
| two-stage, SEGMENT rule (screen 0.90) | 75.0% | 100.0% | 79.4% | 100.0% |
| two-stage, SEGMENT rule (screen 0.95) | 56.9% | 100.0% | 65.3% | 100.0% |
| LexicMap raw (its own HSP rule) | 7.0% | 100.0% | 22.3% | 86.1% |

**The search-stage ceiling is the honest head-to-head**, since LexicMap's output carries no alignment trace and
so cannot express an embedded segment at all. Asking only "does the tool ever propose the right partner?":

| search stage | covers, of the segment truth |
|---|---|
| aif candidates, 512 per window | **76.7%** |
| LexicMap, top 128 genomes | 35.8% |

aif's pipeline reaches 76.6% against a screen ceiling of 76.7%: **the confirm stage is now essentially
lossless, and every remaining miss is at the search stage** (the 0.88 detection floor). LexicMap's ceiling is
35.8%, so even paired with the same segment confirm it could not exceed that - its 7.0% is its raw output and
should NOT be quoted as its final capability.

**What this retires.** The previously reported "89.4% recall vs LexicMap 70.9%, precision 58.5%" was measured
with the whole-HSP rule on both sides and is superseded. Precision was never 58.5%; recall was never 89.4%
against a consistent criterion.

## C3 done. The embedded segments are real discontinuities

Each entry's own alignment is its null: permute the mismatch positions and ask how often a segment that long
appears. The codon-aware variant permutes within columns sharing an index mod 3, preserving the 3-periodicity
coding sequence produces without any transfer. 200 permutations, 250 sampled per band.

| HSP identity | n | median segment | median alignment | beats uniform null | beats codon null |
|---|---|---|---|---|---|
| >= 99% | 204 | 1,574 | 1,574 | 0.0% | 0.0% |
| 95-99% | 250 | 728 | 2,337 | 93.2% | **92.4%** |
| 80-95% | 250 | 623 | 3,066 | 100.0% | **100.0%** |

The >= 99% row is vacuous by construction - the segment IS the whole alignment, so no permutation shortens it.
The two informative rows say the embedded blocks are overwhelmingly not explicable by mismatch clustering, and
the lower the surrounding identity the more anomalous the block.

**Residual caveat, not yet closed.** The codon-aware null preserves codon-scale clustering but not
domain-scale rate heterogeneity: a strongly conserved protein domain inside a diverged gene would still beat
it. Closing that needs annotation of the segments (are they conserved domains, or mobile/accessory genes?) -
the gene-class machinery from Section 5 of the atlas already exists and should be pointed at this set.

## What C2/C4/C5 now inherit

- **C2** (local maximal segment as primary criterion) is now supported by measurement, not argument.
- **C4** (report background identity per call) has its figure: median block 811 bp at 99.19% inside 2,418 bp at
  96.01%.
- **C5** (criterion sensitivity) has its table above, and must state that recall moves 14.8% -> 76.6% on the
  caller rule alone, at constant 100% precision.
- **C6** (widen the benchmark) is now more urgent, not less: the segment truth is 2,352 cross-genus pairs from
  367 distinct query windows, and conclusions this sharp deserve a larger base.

---

# C6 outcome (2026-12-01): the benchmark is 5x wider and the result replicates

`R_windows.fa` already held 257,644 windows from 300 genomes, so no regeneration was needed - the 60-genome
benchmark was using 52,055 of them. Running all 300 (stages `c6_prep`, `c6_screen`, `c6_blast`, `c6_segments`,
`c6_confirm`, `c6_score`):

| step | cost |
|---|---|
| megablast + btop, 257,644 windows vs the 2,000-genome universe | 1,402 s, 10.5 GB |
| segment parse | 189 s, 291,547 pairs |
| aif screen (512 candidates) | 628 MB of candidates |
| segment confirm, 9,366,512 pairs over 87,046 genomes | 2,104 s, 477,618 calls |

| | 60 genomes | **300 genomes** |
|---|---|---|
| cross-genus truth, >= 500 bp | 2,352 | **7,838** |
| two-stage recall / precision | 76.6% / 100.0% | **75.4% / 100.0%** |
| aif search ceiling, top 512 | 76.7% | 75.6% |
| aif search ceiling, top 128 | 34.7% | 33.7% |
| cross-genus truth, >= 1 kb | 637 | **1,384** |
| two-stage recall / precision | 79.6% / 100.0% | **83.5% / 100.0%** |
| aif search ceiling, top 512 | - | 84.2% |
| aif search ceiling, top 128 | - | 60.2% |

Every figure replicates within a couple of points on a 3.3x larger truth, and **precision stays at exactly
100.0%** in all four cells. The confirm stage remains essentially lossless: 75.4% against a 75.6% ceiling, and
83.5% against 84.2%. The thin-benchmark objection (227, then 2,352, cross-genus pairs) is answered.

Note the truth grew 3.3x rather than 5x because the BLAST universe is still the same 2,000 genomes; only the
query side widened. Widening the universe to all 10,296 complete genomes is the remaining step and costs about
5x the megablast time (~2 h).

# LexicMap, uncapped (2026-12-01): the search-quality claim does not survive

The archived `-n 0` run was **truncated** - killed mid-search, 0-byte `.time`, no completion line in its log -
covering 13,543 of 52,055 windows. Scored on exactly those windows (583 cross-genus truth pairs):

| search stage | coverage of truth |
|---|---|
| **LexicMap `-n 0` (uncapped)** | **100.0%** |
| aif top 512 | 69.5% |
| aif top 256 | 47.9% |
| aif top 128 | 32.1% |
| LexicMap top 128 | 29.0% |

**Uncapped, LexicMap finds every truth partner.** Its search is not the limiting factor; its reporting cap is.
aif's ceiling of ~70-76% is set by the 0.88 detection floor, which no candidate budget lifts. At equal budget
(128) the two are indistinguishable: aif 32.1% vs 29.0% here, 34.7% vs 35.8% on the full set.

**Retract:** the earlier "aif covers 76.7%, LexicMap 35.8%" compared aif at 512 candidates against LexicMap at
128 and should not be quoted.

What survives is a cost-and-shape claim. LexicMap at `-n 0` emitted 120 M rows for 13,543 windows (~8,900
candidate genomes per window) and did not finish; scored at its own HSP rule that output gives 15.6% recall at
4.0% precision. aif's screen gives a median of **10** candidates per window in 42 s, small enough to confirm
exhaustively, and the full pipeline then reaches 75.4% recall at 100% precision. The claim is "a tight, cheap,
confirmable candidate list", not "finds more".

**Untested and untestable here:** LexicMap at n ~ 512. The SSD index is gone; the 504 GB copy on /usr1 is on
spinning disk where LexicMap degrades ~560x. If LexicMap reaches ~75% at 512 candidates, only throughput
remains.
