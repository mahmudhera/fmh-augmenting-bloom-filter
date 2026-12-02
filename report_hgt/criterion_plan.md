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
(below aif's ANI detection floor, ~0.88 here; the k = 20 level grid stops at 0.8645); 0.1% genuinely short. A looser preset was NOT the cause - asm10/asm20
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
lossless, and every remaining miss is at the search stage** (aif's ANI detection floor, ~0.88). LexicMap's ceiling is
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
aif's ceiling of ~70-76% is set by its ANI detection floor (~0.88; k = 20 levels stop at 0.8645), which no
candidate budget lifts. At equal budget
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

## C7 (proposed). What binning throws away: reference recruitment of short metagenomic contigs

**The experiment it improves:** none of the existing seven. It adds a second application, of a different query
shape from the atlas's 5 kb windows, to answer the reviewer question the atlas alone cannot: is this a
general-purpose search index or a one-trick pipeline?

**The routine analysis.** Assemble a metagenome, bin it, report what fraction of the assembly ended up in bins,
assign taxonomy to the bins. The acknowledged loss is that binners refuse short contigs by construction.

**The loss, measured in the 133 SPIRE assemblies already on disk** (27.8 Gbp of contigs >= 1 kb):

| length | contigs | Gbp | share | binned |
|---|---|---|---|---|
| 1-2 kb | 6.00 M | 8.12 | 29.2% | **0** |
| 2-5 kb | 2.36 M | 6.98 | 25.1% | 45% of bp |
| 5-10 kb | 0.54 M | 3.70 | 13.3% | 78% |
| >= 10 kb | 0.34 M | 8.98 | 32.3% | 85% |

Binning assigns 49.2% of bases >= 1 kb. SPIRE's binner never kept a contig under 2 kb, so the 1-2 kb band -
29% of all assembled DNA - is discarded entirely. Contigs of 0.5-1 kb, which SPIRE's table excludes, carry
another ~20% of assembled bases.

**Why aif.** Report 3's decisive finding is the short-contig regime: on 0.5-1 kb contigs skani reports 23% of
homologous contigs and aif 95%. (The "9x lower AF error" written here scores silence as AF = 0 and so counts
the coverage gap a second time; on contigs both report it is 0.96 vs 2.21 pp. Corrected 2026-12-02.)
Kraken2 on the GTDB database collapses the same way
(species accuracy 44% at 0.5-1 kb, 59% at 1-2 kb, 92% at >= 20 kb) - and that is on simulated contigs from
genomes that are in the database. Short contigs are where every routine tool degrades and where binning gives
up, and they are a third to a half of a real assembly.

### Pilot (done): `bench_real/hgt_recruit_pilot.py`, `results_hgt/recruit_pilot.json`

One sample each from gut, soil, marine, engineered; all contigs >= 500 bp, cut into 5 kb windows; 1.84 Gbp
searched against all 199,923 GTDB representatives in **108 s** (17 Mbp/s). Recruited = some window at >= 95%
ANI with AF >= 0.5.

| length | unbinned contigs | Mbp | recruited (bp) | >= 90% ANI |
|---|---|---|---|---|
| 500 bp-1 kb | 1,159,485 | 775.1 | **43.2%** | 49.1% |
| 1-2 kb | 315,235 | 423.7 | **50.4%** | 59.1% |
| 2-5 kb | 64,036 | 163.0 | 53.0% | 64.1% |
| 5-10 kb | 3,078 | 20.1 | 55.7% | 64.6% |
| >= 10 kb | 713 | 13.0 | 68.8% | 73.8% |

By habitat, share of unbinned bases recruited: gut 83.7%, engineered 63.2%, marine 45.7%, soil 23.2%. At
matched length, binned contigs recruit better than unbinned (>= 10 kb: 83.6% vs 68.8%) - binning keeps the
abundant, well-represented organisms.

Across the four samples, binning assigns 21.7% of assembled bases >= 500 bp; binning plus recruitment assigns
58.4%.

### Confirmation (done): `bench_real/hgt_recruit_confirm.py`

aif's identity estimate is the project's known weak link, so the claims were aligned. 1,000 recruited contigs
sampled across the three short bands, each aligned with minimap2 (asm10, --eqx) to its claimed GTDB
representative; confirmed at >= 95% identity over >= 50% of the contig.

| length | sampled | confirmed | precision | median aif - minimap2 ANI |
|---|---|---|---|---|
| 500 bp-1 kb | 400 | 358 | 89.5% | 0.00 pp |
| 1-2 kb | 400 | 358 | 89.5% | 0.10 pp |
| 2-5 kb | 200 | 185 | 92.5% | 0.09 pp |
| all | 1,000 | 901 | **90.1%** | |

The identity estimate is **unbiased to 0.1 pp on real metagenome contigs** in the regime recruitment uses -
the documented over-estimation is below 90% identity and does not bite here. This is an independent check of
report 3's ANI caveat on data that is neither simulated nor from the calibration species.

Precision is 90% because the pilot quotes aif's call directly. The full experiment confirms every recruitment
by alignment, as C1/C6 do, so the delivered figure is the confirmed one (~39% of 0.5-1 kb mass, ~45% of 1-2 kb)
at 100% precision by construction. Applying the per-band precision, binning 21.7% -> binning + confirmed
recruitment ~54.8%, a 2.5x increase.

### Full run, if approved

1. All contigs >= 500 bp of the 133 assemblies vs all GTDB representatives (~1 h at the measured rate).
2. Confirm every recruitment with minimap2, grouped by reference so each reference is indexed once
   (comparable to C6's confirm stage: 2,104 s for 9.37 M pairs). A few hours.
3. Report per assembly: binned / newly recruited to a species / recruited but matching multiple genera
   (mobile) / unrecruited, by habitat and length. The multi-genus split matters: Phase 25 showed unbinned
   contigs carry multi-family blocks 3.3x as often, so the recovered mass is disproportionately mobile DNA -
   valuable, and not safely binnable either.
4. Comparators already on disk: Kraken2 with the GTDB database (built; 83 GB RAM, ~74 s per contig set - same
   reference set, so the comparison is clean), mash, fastANI, sourmash. skani would need a `cargo install`.

**Honest caveats.** (a) minimap2 may fail to align genuinely homologous short contigs - 14 of 400 in the
0.5-1 kb band produced no alignment at all - so 90.1% is a lower bound on precision. (b) Soil recruits at 23%;
that is the result, not a failure, but it means the "recovered mass" headline is habitat-dependent and must be
reported per habitat. (c) Recruiting a contig to a species is not the same as binning it safely; the
multi-genus flag is required, not optional.

## C7 done. Binning discards half the assembly; recruitment returns most of what GTDB covers

`bench_real/hgt_recruit.py`, `results_hgt/recruit/summary.json`, `results_hgt/recruit/confirm.json`.
120 SPIRE assemblies, every contig >= 500 bp cut into 5 kb windows and searched against all 199,923 GTDB
representatives: **40.52 Gbp, 28.1 M contigs, 3,904 s** (65 min). Recruitment is counted in BASES (window
lengths), not contigs, so a long contig with one matching window cannot inflate the mass.

### Recruitment by contig length

| length | binned | contigs | Gbp | rec >= 95% | >= 90% | multi-genus |
|---|---|---|---|---|---|---|
| 500 bp-1 kb | no | 18.87 M | 12.74 | 34.6% | 40.3% | 5.2% |
| 1-2 kb | no | 6.00 M | 8.12 | 42.1% | 50.5% | 5.0% |
| 2-5 kb | no | 1.46 M | 3.85 | 43.5% | 53.6% | 5.9% |
| 2-5 kb | yes | 0.90 M | 3.13 | 50.6% | 61.9% | 2.5% |
| 5-10 kb | no | 0.12 M | 0.80 | 38.1% | 46.7% | 13.9% |
| 5-10 kb | yes | 0.42 M | 2.90 | 55.3% | 65.0% | 3.5% |
| >= 10 kb | no | 0.06 M | 1.32 | 36.1% | 43.7% | 19.8% |
| >= 10 kb | yes | 0.28 M | 7.65 | 62.5% | 70.5% | 11.3% |

**The pilot was optimistic.** It drew gut, soil, marine and engineered; gut is among the most recruitable
habitats there is. Adding sediment, freshwater and plant takes 0.5-1 kb from 43.2% to 34.6% and 1-2 kb from
50.4% to 42.1%. Quote the full-run numbers.

### By habitat, share of unbinned bases recruited

host_other 83.5%, gut 57.3%, engineered 54.1%, plant 36.0%, freshwater 31.8%, soil 30.7%, marine 29.2%,
sediment 19.9%.

The informative quantity is the gap between binned and unbinned within a habitat: small in host-associated
samples (gut 77.9 vs 57.3), large in environmental ones (sediment 46.9 vs 19.9, freshwater 60.4 vs 31.8).
In those habitats binning is not merely dropping short contigs, it is dropping the part of the community GTDB
does not cover.

### An inversion worth reporting

For BINNED contigs recruitment rises with length (50.6% -> 62.5%). For UNBINNED contigs it does not: it peaks
at 2-5 kb (43.5%) and falls to 36.1% at >= 10 kb, while the multi-genus share of recruited mass climbs from
5.2% to 19.8%. Long unbinned contigs are a different population from short unbinned ones - not fragments a
binner happened to drop, but sequences it could not place because they are compositionally mixed, matching
several genera for the same reason. This is Phase 25's multi-family result arriving from an independent
measurement.

### Alignment confirmation

19,200 recruitments - 600 per (length band x habitat x binned) cell, contigs < 5 kb - aligned with minimap2
(asm10, --eqx) to their claimed representative; confirmed at >= 95% identity over >= 50% of the contig.

| length | sampled | confirmed | precision |
|---|---|---|---|
| 500 bp-1 kb, unbinned | 4,800 | 4,275 | 89.1% |
| 1-2 kb, unbinned | 4,800 | 4,259 | 88.7% |
| 2-5 kb, unbinned | 4,800 | 4,267 | 88.9% |
| 2-5 kb, binned | 4,800 | 4,343 | 90.5% |

**Precision does not decay with contig length.** A species-level call on a 525-byte contig is as reliable as
one on a 4 kb contig (89.1% vs 88.9%). It is also uniform across habitats - 85.7% (sediment, 0.5-1 kb) to
94.2% (marine, 2-5 kb) - so the habitat gradient in recruitment rate is a property of GTDB's coverage, not of
differential error. Sediment's 19.9% is real.

Median aif - minimap2 ANI: **0.03, 0.08, 0.06 pp** across the three bands. The identity estimate is unbiased
on 40 Gbp of real metagenomic contigs; report 3's documented over-estimation lies below 90% identity and does
not reach the regime recruitment uses.

### The accounting, confirmation-corrected

| | share of 40.52 Gbp |
|---|---|
| binned | 33.8% |
| + unbinned recruited, raw | 59.1% |
| + unbinned recruited, confirmation-corrected | **56.3%** |

**+9.15 Gbp of newly assigned DNA, a 1.67x increase over binning alone, and 76% of it lies in contigs under
2 kb** - the band binning never considers. Those two bands hold 20.9 Gbp, 51.5% of everything assembled.

**Caveats.** (a) The confirmation sampled contigs < 5 kb, so the >= 5 kb unbinned bands carry the 2-5 kb rate
as a proxy; they are ~8% of the recovered mass. (b) minimap2 failed to align 141 of 14,400 short contigs at
all, so these precisions are lower bounds. (c) The pipeline as shipped would confirm every recruitment, making
precision 100% by construction and the recovered mass the corrected figure; exhaustive confirmation of ~15-18 M
recruitments was not run - a stratified 19,200 gives each cell's rate to well under a point at minutes rather
than hours. (d) Recruiting a contig to a species is not binning it: 6.2% of recruited unbinned mass matches two
or more genera and carries that flag.

## C7b done. Recall is high, skani collapses on short contigs, and Kraken2 is a peer

`bench_real/hgt_recruit_bench.py`, `results_hgt/recruit/bench.json`. 240,000 contigs < 5 kb (10,000 per
habitat x length band) against one truth: megablast vs a uniform random universe of 15,000 GTDB
representatives (49.08 Gbp, built in 1,064 s; megablast 2,886 s, 16.4 M HSPs). A contig is truth-positive when a universe genome carries a
>= 95% identity segment covering >= 50% of it, found with C1's maximal-segment algorithm at a
`-perc_identity 80` floor. **20,970 truth-positive contigs.** Recall counts a tool as succeeding if it calls
the contig at all, and aif may satisfy it with ANY representative, so the top-128 candidate cap cannot
manufacture a miss. All three tools are judged at the same rank.

| cell | tool | truth | any call | genus ok |
|---|---|---|---|---|
| all | aif | 20,970 | 95.8% | 90.4% |
| all | kraken2 | 20,970 | **99.9%** | **93.1%** |
| all | skani | 20,970 | 32.3% | 30.4% |
| 500 bp-1 kb | aif | 6,959 | **92.8%** | 87.0% |
| 500 bp-1 kb | kraken2 | 6,959 | 99.8% | 91.9% |
| 500 bp-1 kb | skani | 6,959 | **4.9%** | 4.7% |
| 1-2 kb | aif | 7,158 | 97.3% | 92.0% |
| 1-2 kb | kraken2 | 7,158 | 100.0% | 93.6% |
| 1-2 kb | skani | 7,158 | 27.7% | 26.0% |
| 2-5 kb | aif | 6,853 | 97.4% | 92.0% |
| 2-5 kb | kraken2 | 6,853 | 100.0% | 93.9% |
| 2-5 kb | skani | 6,853 | 65.1% | 61.1% |

### The recall gap is closed, and it closes in our favour

aif recruits **95.8%** of the contigs that are findable, and 91-98% in every habitat (sediment 91.2%, soil
91.7%, marine 91.7%). So C7's recruitment rates measure **GTDB's coverage, not aif's search**: the 34.6% of
0.5-1 kb mass and sediment's 19.9% are properties of the reference database. The habitat gradient stands, and
the claim "sediment's 19.9% is real" - which C7 justified only on the precision axis - is now supported on the
recall axis too.

### skani collapses exactly where the claim lives

At 0.5-1 kb skani calls **4.9%** of contigs that genuinely have a >= 95% relative; aif calls 92.8%. That is
19x, head-to-head, on real metagenomic contigs against one truth - the strongest single comparison in the
project, and the real-data version of report 3's simulated short-contig result (23% vs 95%). skani recovers to
65.1% only at 2-5 kb. For anyone who needs ANI and AF to a named genome rather than a taxon label, skani does
not function below 1 kb and aif does.

### Kraken2 is a peer on this task, and that must be said

**Kraken2 beats aif on both columns: 99.9% vs 95.8% any-call, 93.1% vs 90.4% genus.** It classified the
240,000 contigs in 1.6 s of compute (398 s including the database load). The prediction that it would collapse
on short contigs - from its 44% species accuracy at 0.5-1 kb in `data/gtdb/kraken2_eval.json` - did not
transfer: that figure was measured over all contigs at species rank, while this is genus rank on contigs that
have a close relative.

So "recruiting short contigs to references" is **not** a capability gap that aif uniquely fills. What survives
the comparison is narrower and should be stated that way:
- Kraken2 returns an LCA taxon. aif returns a specific genome with ANI and AF, which can be - and in C7 was -
  confirmed by alignment. "Classified as genus X" is not ">= 95% ANI to this named genome over >= 50% of the
  contig", and only the latter supports extending a bin or measuring assembly mass at a stated identity.
- Kraken2 cannot produce pairwise genome-level evidence at all, which is what the atlas needs.

### Caveats, and one that bites

**The universe is a uniform random 7.5% of GTDB, so a truth-positive contig is one whose taxon is densely
represented** - these are the well-covered, abundant organisms. That is the easy subset, and it is the subset
Kraken2 is strongest on. Recall on sparsely covered taxa is unmeasured and the ordering there could differ.
Species-level agreement is low for every tool (aif 37.0%, Kraken2 35.6%, skani 12.6%) because the actual source
organism is usually absent from a 7.5% sample, so the truth species set holds relatives rather than the source;
genus is the meaningful rank here. Timing was not measured head-to-head on equal input.

### Cost and memory, as measured (recorded 2026-12-02 from the run logs)

All three GTDB indexes are the same size, which is not a coincidence: **Kraken2's was deliberately capped at
aif's footprint** (`max_db_size` 82.5 GB, about 8% of its minimizers; uncapped it would need 990 GB,
`data/gtdb/kraken2_db/build.json`). So the recall table is a comparison at matched index size.

| index, all 199,923 GTDB R232 representatives | on disk |
|---|---|
| aif `gtdb_0.88.aifd` | 82.5 GB |
| skani `sketches.db2` + `markers.bin2` (0.4.0, c = 125) | 82.7 GB |
| Kraken2 `hash.k2d` + `taxo.k2d` (capped) | 82.5 GB |

**C7b stages**, 240,000 query contigs (0.41 Gbp), 48 threads except where noted:

| stage | wall | note |
|---|---|---|
| universe build (15,000 reps -> 49.08 Gbp) + `makeblastdb` | 1,064 s | truth construction, not a tool cost |
| megablast truth | 2,886 s | 16.4 M HSPs |
| truth segment scoring | 561 s | single process |
| Kraken2 classify | 398 s | ~1.6 s compute; the rest is the 82.5 GB database load. 83.1 GB peak RSS measured on the same database (`kraken2_db/classify_time.json`) |
| skani search | 681 s | ~107 s of it marker-hash build at startup (`-t 8`) |
| aif | **not measured on this input** | its calls are read from the C7 run |

**The honest statement on aif's cost here is C7's, not C7b's.** C7 searched 40.52 Gbp / 28.1 M contigs against
all 199,923 representatives in 3,904 s on 48 threads - 10.4 Mbp/s - and the 240,000 C7b queries are a subset of
that input. Peak RSS for `aif db search` at GTDB scale is **88.9 GB** (82.5 GB mapped index plus working
memory), measured in the LexicMap benchmark (`results_hgt/lexicmap_bench.json`, `aif_ssd`/`aif_hdd`).
Projecting 10.4 Mbp/s onto 0.41 Gbp gives ~40 s plus index load, but that is arithmetic, not a measurement, and
should be labelled as such wherever it is quoted. A head-to-head timing on the 240,000 contigs has not been run.
