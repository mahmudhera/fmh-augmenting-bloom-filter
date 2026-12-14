# The habitat effect on an independently curated label set, and what physiology adds

Branch `bacdive-habitats`, 2026-12-14. Plan and pre-registered hypotheses: `report_hgt/bacdive_plan.md`.
Figures: `report_hgt/bacdive_results.pdf`. Everything below is contrasted against the GTDB baseline frozen in
Section 11 of the plan before any BacDive data was fetched.

## Verdict

**The headline survives, and the mechanism question gets a partial answer.**

1. The habitat effect **replicates on an independently curated label set** with 47% more labelled genomes, and
   it survives the cross-study control. Our keyword rules are not inventing it.
2. Holding the genome set fixed, BacDive's curated labels give a **slightly larger** effect than our keyword
   labels, so label noise was costing us signal rather than manufacturing it.
3. Of the mechanisms BacDive can test, **one survives adjustment (temperature-range match) and one is cleanly
   rejected (oxygen tolerance)**. The pre-registered centrepiece hypothesis - that the gut and digester effects
   are really anoxia - is **wrong**.
4. The envelope barrier, the most-cited untested mechanism, **cannot be tested on these data at all**. Gram
   stain is so nearly determined by phylum that it carries almost no variation independent of taxonomic
   distance. This is a real negative about the design, not about the biology.

## 1. What was fetched, and what it cost

BacDive has no bulk dump, so the v2 API's ID space was walked in blocks of 100.

| | |
|---|---|
| strains retrieved | **102,187** |
| API calls | 1,820, **zero failures** |
| wall time | **8 minutes** (4 workers, ~2 requests/second) |
| disk | **120 MB** gzipped |
| CPU | negligible; the whole analysis is counting |

Against the plan's budget of "<= 10 GB and 1-3 hours", this came in at **1.2% of the disk estimate** and well
inside the time. The binding constraint was never storage or compute, exactly as predicted - it was linkage.

## 2. Linkage: the risky key turned out to be unnecessary

Four keys were tried in precedence order. The result settles the question that was deferred:

| key | representatives matched |
|---|---|
| **genome assembly accession** | **15,353 (99.6%)** |
| DSM culture collection number | 36 |
| NCBI strain taxid | 33 |
| type strain by species name | **0** |
| **total** | **15,422** |

The name-matching key - the one with the nomenclature-drift risk - contributed **nothing**, because the
assembly-accession key had already claimed every strain it would have matched. **Headline numbers therefore rest
on exact assembly-accession identity alone**, and no sensitivity arm is needed. That is a stronger position than
the plan anticipated.

Of the 15,422 linked representatives, 10,839 carry the curated isolation vocabulary and **7,272 of those had no
usable habitat class before**. 297 (2.7%) carried categories that the crosswalk could not map, and were left
unlabelled rather than forced.

| label set | habitat-labelled isolate representatives |
|---|---|
| NCBI keyword rules (baseline) | 14,881 |
| BacDive curated vocabulary | 10,540 |
| **union, BacDive taking precedence** | **21,912 (+47%)** |

## 3. Do the two labellings agree?

On the 3,509 representatives that carry both:

- **fine classes: 69.0% agree**
- **coarse split that the headline actually rests on (host-associated + engineered vs natural): 91.2% agree**

The disagreements are concentrated inside the natural group, at boundaries that are genuinely ambiguous rather
than wrong:

| NCBI class | BacDive class | n |
|---|---|---|
| marine | sediment | 182 |
| soil | plant | 122 |
| soil | engineered | 66 |
| freshwater | sediment | 60 |
| marine | extreme | 56 |

Marine sediment is both marine and sediment; a rhizosphere sample is both soil and plant. The two schemes cut
the same material differently. **The host/engineered-versus-natural contrast, which is what the paper claims,
is 91% stable across two independently constructed vocabularies.** The fine per-habitat ranking is the part
that should be quoted with care.

## 4. The headline odds ratio

Same estimator, same pair table, same code - only the habitat column changes.

| label set | genomes | exchanging pairs | MH odds ratio, cross-genus | 95% CI |
|---|---|---|---|---|
| **NCBI (frozen baseline)** | 14,881 | 41,593 | **4.77** | 4.09-5.62 |
| BacDive only | 10,540 | 14,636 | **2.97** | 2.51-3.65 |
| **Union** | 21,912 | 72,931 | **4.23** | 3.75-4.97 |
| Union, cross-study control | 21,912 | 72,113 | **4.13** | 3.67-4.83 |

Two things matter here.

**The effect replicates.** An independently curated vocabulary, applied to a partly different set of genomes,
gives an odds ratio of 2.97 with an interval nowhere near 1. The union estimate of 4.23 sits just below the
baseline 4.77 with overlapping intervals, on 47% more genomes and 75% more exchanging pairs.

**The cross-study control barely moves it** (4.23 -> 4.13). Same-habitat genomes deposited by the same project
are not what drives the result.

### Is BacDive's lower figure a label effect or a sample effect?

Restricting *both* labellings to the same 3,509 genomes separates these:

| labelling, identical genomes and identical pairs | MH odds ratio | 95% CI |
|---|---|---|
| NCBI keyword rules | 2.80 | 2.03-3.91 |
| **BacDive curated** | **3.34** | 2.40-4.42 |

With the sample held fixed, **the curated labels give the larger estimate**. The lower BacDive-only figure in
the table above is therefore a property of *which genomes BacDive covers*, not of label quality. If anything,
keyword noise has been attenuating the effect.

## 5. Physiology: marginal odds ratios

Each feature on its own, same-value versus different-value at fixed taxonomic distance.

| feature | genomes | MH cross-genus | 95% CI | reading |
|---|---|---|---|---|
| same habitat | 21,912 | **4.23** | 3.70-4.79 | strong |
| same sporulation | 3,822 | 3.09 | 1.75-5.74 | strong, but see Section 7 |
| same temperature class | 13,294 | **2.48** | 1.76-3.53 | strong |
| same oxygen tolerance | 8,851 | 1.56 | 1.28-1.86 | weak |
| same motility | 7,613 | 1.24 | 1.05-1.48 | very weak |
| same risk group | 9,754 | 0.83 | 0.68-1.03 | null |
| same Gram stain | 8,136 | 0.75 | 0.52-1.15 | null |
| same GC bin | 38,398 | 0.80 | 0.75-0.84 | inverted |

Marginal values are not the answer - they are what the plan warned would be uninterpretable, because these
traits correlate with each other, with habitat, and above all with phylogeny.

## 6. The joint model

All features in one conditional logistic regression, stratum fixed effects for taxonomic distance, every
coefficient adjusted for the others. 6,795 complete-case genomes, 478,938 contingency cells, 7,476 exchanging
pairs, 60 genome-level bootstrap replicates.

| term | adjusted odds ratio | 95% CI | pre-registered outcome |
|---|---|---|---|
| **same habitat** | **2.52** | **2.13-2.94** | survives adjustment |
| **same temperature class** | **2.11** | **1.30-3.82** | **F3 confirmed** |
| same oxygen tolerance | 1.18 | 0.92-1.49 | **F2 rejected** |
| same Gram stain (envelope) | 0.69 | 0.52-0.99 | **F1 untestable** - Section 7 |
| per-bin \|delta GC\| | **0.885** | **0.83-0.94** | **F6 confirmed** |
| habitat x oxygen interaction | 1.04 | 0.75-1.38 | **F2 rejected again** |

**The habitat effect is not explained away by physiology.** It falls from 4.23 marginal to 2.52 adjusted and
stays far from 1.

**The gut-is-anoxia hypothesis is dead.** Oxygen tolerance looked real marginally (1.56) and collapses to 1.18
once habitat and temperature are in the model - it was a proxy for habitat. The interaction term is flat at
1.04, so oxygen does not even help *within* habitat strata. The pre-registered centrepiece hypothesis is
rejected about as cleanly as such a thing can be.

**Temperature-range match is a second, independent opportunity variable** at 2.11 - nearly as strong as habitat
and only weakly correlated with it. Two organisms must not only occupy the same kind of place, they must grow
at the same temperatures.

**Composition matters, modestly.** Each 5-percentage-point step of GC difference multiplies the odds of recent
exchange by 0.885. Across the full range that is a substantial cumulative effect, and it is in the direction
F6 predicted.

### What this does to the decomposition

The plan proposed three families. The data sort them:

| family | verdict |
|---|---|
| **Opportunity** (habitat 2.52, temperature 2.11) | **carries the effect** |
| **Mechanism** (envelope untestable, motility 1.24 marginal only) | **no support** |
| **Persistence** (delta GC 0.885 real but modest; oxygen null) | **weak, partial** |

Combined with Item A's finding that the *cargo* is invariant across habitats, the statement the atlas can now
make is:

> Recent transfer between distant lineages is governed mainly by whether the organisms meet - the same place and
> the same growth temperature - rather than by what moves, or by whether the recipient's genome composition
> suits it, which matters only modestly.

That is a mechanism-level claim, and it is the "why" the manuscript was missing. It is **not** a complete
answer: contact rate itself is still unmeasured, and the mechanism family is untested rather than excluded.

## 7. The envelope result must not be quoted at face value

Pooled over cross-genus strata, same-envelope pairs exchange **14.6 times more often** than mixed-envelope
pairs (0.0372% vs 0.0025%). That number is **phylogeny in disguise and should never be published as a barrier
estimate.**

| lowest common taxon | pairs sharing an envelope | same-envelope rate | different-envelope rate | ratio |
|---|---|---|---|---|
| same genus | 97.7% | 4.338% | 3.430% | 1.26 |
| same family | 97.4% | 0.690% | 0.425% | 1.62 |
| same order | 96.7% | 0.138% | 0.248% | 0.56 |
| same class | 95.9% | 0.041% | 0.045% | 0.92 |
| same phylum | 93.7% | 0.015% | 0.042% | 0.36 |
| same domain | 35.4% | 0.0009% | 0.0014% | 0.64 |

Gram stain is nearly determined by phylum, so in every stratum except the deepest, **94-98% of pairs share an
envelope type**. There is almost no independent variation to measure. The adjusted estimate of 0.69 is carried
by the "same domain" stratum, where only 292 exchanging pairs exist in total. Its interval touches 1.

The same pattern appears for sporulation (mixed pairs 0.0036% against 0.026-0.032% for matched pairs) and for
oxygen tolerance. **Any deeply conserved trait will produce a large pooled "match effect" that rank strata
cannot remove.** That is a methodological finding worth stating in the manuscript: it is why habitat - which is
phylogenetically labile - is the cleanest exposure in the whole atlas, and it is a caution against the obvious
analysis for anyone who repeats this.

Testing the envelope barrier properly needs a design this data cannot supply: matched pairs at equal
phylogenetic distance that differ in envelope, which in practice means cross-phylum comparisons with far more
exchanging pairs than 292.

## 8. What was not done

- **F7 (salinity and pH optima) was not tested.** The halophily field was parsed into the strain table but not
  carried into the feature table. Coverage was ~19% of strains, so it would likely have been underpowered, but
  it is untested, not null.
- **F4 (sporulation) and F5 (motility)** have marginal estimates only; both suffer the Section 7 confounding,
  and sporulation did not enter the joint model because adding it cut complete cases to 2,199.
- **Two of the three pre-registered interactions** (sporulation x same-habitat, envelope x distance) were not
  fitted. The envelope-by-distance question is answered descriptively by the table in Section 7.
- **Holm correction across the confirmatory set** has not been applied; the intervals above are raw. Habitat,
  temperature and GC would survive any reasonable correction; Gram at 0.52-0.99 would not.
- **MAGs gain nothing.** 4 of 160,761 MAG representatives linked to BacDive. This extension touches the isolate
  arm only, exactly as the plan warned.

## 9. Standing limitations, unchanged

More labels is not less bias. BacDive covers what has been **cultured**, which is itself habitat-skewed, so the
diversity and sampling objection to the "human-made habitats are hubs" headline survives this work untouched.
"Isolation source of the type strain" remains one historical observation of where one strain was once found,
not a description of a species' habitat range - true of our NCBI labels too, but a curated source invites the
question. And none of this addresses the Sheinman et al. (eLife 2021) novelty threat, which is about the
atlas's core descriptive claim rather than its labels.

## 10. Reproduction

```
/usr/bin/python3 -I bench_real/hgt_bacdive.py fetch     # 1,820 calls, 8 min, 120 MB
/usr/bin/python3 -I bench_real/hgt_bacdive.py index
/usr/bin/python3 -I bench_real/hgt_bacdive.py link
/usr/bin/python3 -I bench_real/hgt_bacdive.py labels
HGT_ECO_GENOMES=data/hgt/genomes_union.tsv HGT_ECO_SUFFIX=_union \
  /usr/bin/python3 -I bench_real/hgt_ecology.py all_flankcontig_reciprocal all isolate
/usr/bin/python3 -I bench_real/hgt_features.py table
/usr/bin/python3 -I bench_real/hgt_features.py marginal
/usr/bin/python3 -I bench_real/hgt_features.py joint --boot 60
/usr/bin/python3 -I bench_real/hgt_bacdive_figs.py
```

`hgt_ecology.py` carries no logic change: `HGT_ECO_GENOMES` swaps the genome table and `HGT_ECO_SUFFIX` keeps
the output separate, so the GTDB and BacDive odds ratios are produced by identical code.
