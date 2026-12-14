# Extending the habitat / odds-ratio analysis to BacDive

Branch `bacdive-habitats`, off `hgt-atlas`, started 2026-12-12. **Planning only — nothing downloaded, nothing run.**

## 1. Why this is worth doing

The atlas's standing open objection (`impact_plan.md`) is *"habitat labels coarse, half missing"*, and its standing
weakness is that it says WHERE recent exchange happens, not WHY. BacDive attacks both, and it is the cheapest
remaining way to do so, because **no new sequence data is involved**. The genomes, the aif index and the call
tables all already exist; this is a relabelling of the rows we already have, plus a new set of covariates.

Two distinct prizes, in increasing order of value:

- **(P1) More and better labels.** Our habitat classes come from keyword rules over NCBI's free-text
  `ncbi_isolation_source`. BacDive supplies a curated, three-level controlled vocabulary (Cat1/Cat2/Cat3) taken
  from the original species descriptions. That is a replication of the headline on an independently curated
  label set, and an expansion of the labelled isolate arm.
- **(P2) Physiology as a predictor — a candidate WHY.** BacDive carries oxygen tolerance, growth temperature,
  pH and salinity range, Gram stain / cell-wall type, spore formation, motility, and risk group, measured in
  culture. The same Mantel–Haenszel machinery can ask whether pairs matched on *physiology* exchange more at a
  fixed taxonomic distance, independently of habitat label. This is impact-plan item E ("barriers: GC, envelope,
  defence") with measured data instead of inferred proxies.

## 2. What BacDive is, as of December 2026

From the public documentation only (not yet accessed programmatically):

| | |
|---|---|
| Scale | ~97,334 strains, of which ~20,060 type strains; ~2.6 M data points |
| Isolation source | controlled vocabulary, three nested levels. Cat1 tags include Environmental, Engineered, Host, Host Body-Site, Host Body Product, Infection, Condition, Climate. Example nesting: `#Environmental` / `#Aquatic` / `#Marine` |
| API | `api.bacdive.dsmz.de`, **v2** since the December 2025 release; new data is v2-only |
| Registration | **no longer required from February 2026** — free, no account |
| Request limits | 100 strain IDs per call; search results paginated 100/page. No documented per-minute or daily quota |
| Endpoints | lookup by culture collection number, by taxon name, and **by genome assembly accession** |
| Licence | CC BY 4.0 |
| Bulk dump | none documented. Downloads go through the search interface's "Download selection" (CSV) |

Two things to verify before writing code, both cheap: whether a full dump exists behind the DSMZ Digital
Collection pages, and whether the PyPI `bacdive` client speaks v2 (it may target v1; if so, use raw HTTP).

## 3. What we have on our side (counted from local GTDB R232 metadata)

Among the **199,923 species representatives**:

| | bacteria | archaea | total |
|---|---|---|---|
| representatives | 189,801 | 10,122 | **199,923** |
| isolates (not MAG/environmental) | 38,044 | 1,118 | **39,162** |
| MAG / environmental | 151,757 | 9,004 | 160,761 |
| **type strain of species** | 20,410 | 845 | **21,255** (1,408 of them MAGs) |
| has any `ncbi_isolation_source` text | 89,873 | 5,112 | 94,985 |

Within the isolate arm — the arm the habitat result rests on:

| | bacteria | archaea | total |
|---|---|---|---|
| isolate representatives | 38,044 | 1,118 | **39,162** |
| of which type strains | 19,116 | 731 | 19,847 |
| with `ncbi_isolation_source` text | 18,628 | 601 | 19,229 |
| **type strain but NO isolation source** | 9,264 | 343 | **9,607** |
| non-type and no isolation source | 10,152 | 174 | 10,326 |

**The headline feasibility number: ~9,600 type-strain representatives currently carry no NCBI isolation source
at all.** These are exactly the strains BacDive curates best, because their isolation source is stated in the
species description. A further ~10,300 non-type isolates have no source and may be partly covered by BacDive's
~77,000 non-type strains. The atlas currently analyses **14,881 habitat-labelled isolates**; the realistic
ceiling here is roughly doubling that.

GTDB's 21,255 type-strain representatives against BacDive's ~20,060 type strains is a near one-to-one target
set. That is the single most encouraging number in this plan.

## 4. Linkage strategy (the part that decides whether this works)

Three keys, applied in order of precedence, each recording which key fired so the analysis can be repeated on
the high-confidence subset alone:

1. **Genome assembly accession.** BacDive v2 has an assembly-accession endpoint. GTDB representative accessions
   are `GCA_`/`GCF_` with a version suffix. Exact match where possible, then version-stripped match. Highest
   precision; coverage unknown and must be measured first.
2. **Culture collection number.** GTDB's `ncbi_strain_identifiers` holds strings like
   `DSM 20074; ATCC 11842; JCM 1002`; 188,559 bacterial and 10,073 archaeal representatives carry something in
   that field, though most are MAG bin names. Parse out DSM / ATCC / JCM / NBRC / CCUG / LMG / CIP / NCTC /
   KCTC / CECT / NCIMB / BCRC / VKM identifiers, normalise whitespace and punctuation, and hit BacDive's
   culture-collection endpoint. Expected to be the highest-yield key for isolates.
3. **Type strain by species name.** For a *type strain of species* the strain is unique per species, so a
   species-name match is strain-resolved. GTDB names diverge from LPSN/NCBI for reclassified taxa, so match on
   `ncbi_taxid` / NCBI species name first and GTDB name second, and flag every case where the two disagree.

**Precedence matters for honesty:** report the per-key yield separately, and run the main analysis on
key 1 + key 2 only, with key 3 as a sensitivity arm.

## 5. Mapping BacDive Cat1/Cat2/Cat3 onto our 11 classes

Our classes are gut, other host sites, food, engineered, marine, sediment, freshwater, subsurface, extreme,
soil, plant (`bench_real/hgt_atlas.py`). BacDive's Cat1 set (Environmental, Engineered, Host, Host Body-Site,
Host Body Product, Infection, Condition, Climate) is orthogonal in places:

- `Host` + `Host Body-Site` together resolve gut vs other host sites cleanly — better than our keyword rules.
- `Engineered` covers both wastewater/sludge **and** food production, which we separate. Cat2 distinguishes them.
- `Environmental` + Cat2 (Aquatic / Terrestrial / …) + Cat3 (Marine, Freshwater, Soil, Sediment, …) maps onto
  our natural classes.
- `Infection` and `Condition` have no counterpart in our scheme and are a *better* clinical-isolate flag than
  the free-text keyword we use now.
- `Climate` is new and may support a thermophile/psychrophile axis alongside BacDive's growth-temperature field.

Write the crosswalk as an explicit table in code, not inline rules, so that reviewers can see it and so the
reverse direction (our class → BacDive tag) can be audited.

## 6. Analyses, in order

**A1 — Linkage and yield.** Build `results_hgt/bacdive/link.tsv`: representative accession, BacDive ID, key
used, Cat1/2/3, physiology fields. Deliverable: a yield table by key and by genome category. *Decision gate:*
if fewer than ~5,000 previously unlabelled isolates gain a label, stop after A3 and treat this as a robustness
check rather than an extension.

**A2 — Concordance with the existing labels.** For representatives that have *both* an NCBI-derived class and
a BacDive class, cross-tabulate. This is free validation of the keyword rules that the whole ecology section
rests on. High agreement → the labels are sound and the new ones can be trusted. Low agreement → we have found
a real methods caveat, which is itself worth reporting.

**A3 — Re-run the habitat odds ratios.** `bench_real/hgt_ecology.py` over the existing pair tables, with three
label sets: NCBI-only (current), BacDive-only, and union (BacDive taking precedence). Report the
Mantel–Haenszel odds ratio and the per-habitat-pair observed/expected for each, with the same controls already
in place (lineage strata, pathogen and clinical removal, bootstrap over genomes). The target claim is that the
isolate odds ratio of 4.8 (4.16 within lineages, without pathogens) reproduces on an independently curated
label set with roughly twice the labelled genomes.

**A4 — Physiology as a predictor (the ambitious arm).** Same MH machinery, new exposure variables, each as
same-vs-different at fixed taxonomic distance:
- oxygen tolerance (aerobe / anaerobe / facultative / microaerophile)
- growth temperature class (psychro / meso / thermo / hyperthermo)
- Gram stain or cell-wall type — the envelope barrier, long hypothesised and never measured at this scale
- spore formation, motility
- salinity and pH optima

The sharp hypothesis: **anaerobes exchange more.** The gut and anaerobic digesters are the two habitats at the
top of our ranking and both are anoxic. If oxygen tolerance predicts exchange *within* habitat strata, the
habitat effect is partly a physiology effect, and we have a mechanism rather than a correlation — which is
exactly what the atlas is missing. If it does not, that is a clean negative that strengthens the contact-rate
reading. Either outcome is publishable, which is the same property that made Item A worth running.

**A5 — A principled pathogen control.** BacDive's risk group replaces our hand-written list of priority-pathogen
families in `hgt_sampling.py`. Cheap, and it removes a judgement call from the most-contested control.

## 7. Cost

| resource | estimate |
|---|---|
| New sequence data | **none** |
| BacDive JSON, raw | ~97,000 strains × 20–60 KB ≈ 2–6 GB uncompressed, 0.3–0.8 GB gzipped |
| Derived tables | tens of MB |
| **Total new disk** | **≤ 10 GB on /usr1** (6.3 TB free). /home SSD not needed |
| API calls | ~1,000 calls at 100 IDs each, plus retries; at a polite 1–2 requests/second, 1–3 hours wall time, single-threaded, negligible CPU |
| Compute | ~1 CPU-hour: re-running the ecology analysis over pair tables that already exist |
| Effort | ~1 day for A1–A3 and A5; ~1 further day for A4 |

Disk is a non-issue — this is three orders of magnitude smaller than the LexicMap benchmark and does not touch
the home-directory cap. The binding constraints are linkage yield and polite API use, not storage or compute.

## 8. Risks, stated before starting

1. **It only helps the isolate arm.** All 160,761 MAG representatives gain nothing: BacDive is a culture
   collection database. The habitat result's isolate arm is already the one with the strongest effect and the
   strongest sampling objection, so a reviewer can read this as doubling down on the biased arm. Say so first,
   and keep the MAG analysis unchanged as the contrast.
2. **"Isolation source of the type strain" is not "habitat of the species".** It is one historical observation,
   sometimes decades old, of where one strain was first cultured. Our current NCBI labels have exactly the same
   defect, so this is not a regression — but adding a curated label set invites the question, and the answer
   should be in the text rather than discovered by a referee.
3. **Cultivation bias is not sampling bias repaired.** BacDive's coverage reflects what has been cultured, which
   is itself habitat-skewed (clinical and food-associated organisms are over-represented, soil and marine
   under-represented relative to their diversity). More labels is not the same as less bias, and the diversity
   objection to the headline survives this entirely.
4. **Linkage may be thin.** If the assembly-accession endpoint has poor coverage and culture-collection parsing
   is noisy, the yield could land far below the ~9,600 ceiling. A1 is the gate for exactly this reason.
5. **Taxonomic name drift.** GTDB reclassifies; LPSN/BacDive follows nomenclature. Key 3 will mismatch for
   split or renamed species. Flag, do not silently resolve.
6. **A4 can fail for a boring reason.** Physiology fields are sparser than isolation source, and will be
   sparsest for the uncultivated-adjacent lineages where the question is most interesting. Measure field
   coverage in A1 before committing to A4.

## 9. What this does *not* fix

It does not answer the Sheinman et al. (eLife 2021) novelty threat, which is about the atlas's core descriptive
claim, not its labels. It does not measure contact rate. It does not touch the MAG inflation or binning results.
P2 (physiology) is the only part with a path to a genuinely new finding; P1 is a robustness result, and should
be framed as one.

---

# Part II: execution plan (2026-12-14)

## 10. Statistical design: from one odds ratio to a model of transfer

### 10.1 The estimator generalises

What Section 6 of the report runs is a Mantel-Haenszel odds ratio: exposure "same habitat", outcome "exchange",
strata = rank of the lowest common taxon. MH 2x2 is the one-exposure special case of **conditional logistic
regression on pairs**:

```
logit P(exchange) = alpha_stratum
                  + b1 * same_habitat      + b2 * same_oxygen
                  + b3 * same_envelope     + b4 * same_temp_class
                  + b5 * |delta GC|        + b6 * same_sporulation + ...
```

Each coefficient is an adjusted log odds ratio; the stratum intercepts do exactly what the current stratification
does. Interaction terms answer the combination questions. Nothing new is being invented - the current analysis is
this model with one term.

### 10.2 Why marginal odds ratios per feature would be a trap

Run each feature alone and most of them re-measure the habitat effect in costume: anaerobe tracks gut,
thermophile tracks hot spring, Gram-positive tracks Firmicutes - and Firmicutes is a *lineage*, which is the
thing the strata exist to remove. A marginal "same oxygen class, OR 2.5" would be close to uninterpretable.

The question with an answer is the conditional one: does same-oxygen still predict exchange **after** holding
taxonomic distance and habitat fixed? Both outcomes are informative, which is the property that made Item A
worth running.

### 10.3 Three feature families = a decomposition of transfer

| family | question | features |
|---|---|---|
| **Opportunity** - do they ever meet? | contact rate | habitat match (Cat1/Cat2/Cat3), temperature-range overlap, salinity and pH overlap, climate |
| **Mechanism** - can DNA physically pass? | vehicle compatibility | Gram stain / cell-wall type, motility, sporulation, biofilm |
| **Persistence** - does it stay once there? | post-transfer compatibility | delta GC, oxygen-tolerance match, genome size ratio |

This composes with what we already have. Item A showed the **cargo is invariant**, so selection on content is not
the driver. If mechanism and persistence also come out null while opportunity carries the effect, the claim is:

> Recent transfer between distant lineages is governed by whether the organisms meet - not by what moves, not by
> whether the envelopes are compatible, and not by whether the DNA suits the recipient's genome.

That is the mechanism-level statement the manuscript lacks.

### 10.4 Pre-registered features, hypotheses and directions

Fixed before any data is fetched. Each is tested as a match indicator (or a difference, for continuous features),
conditional on taxonomic-distance stratum and on same-habitat.

| # | feature | hypothesis | predicted direction | why it matters |
|---|---|---|---|---|
| F1 | Gram stain / cell-wall type match | conjugation machinery is envelope-specific | same-envelope pairs exchange more | the most-cited untested barrier |
| F2 | oxygen tolerance match | anoxia, not "gut", drives the top habitats | same-oxygen pairs exchange more; gut effect shrinks when oxygen is in the model | a mechanism for the headline |
| F3 | growth temperature class match | organisms must both grow where they meet | same-class pairs exchange more | nearly independent of habitat label |
| F4 | sporulation | spores disperse between habitats | predicts **cross**-habitat exchange specifically | a different signature from F1-F3 |
| F5 | motility | contact and biofilm formation | weak positive | completes the mechanism family |
| F6 | delta GC | compositional compatibility of transferred DNA | exchange falls as delta GC rises | needs no BacDive; anchors the model |
| F7 | salinity / pH optimum overlap | niche overlap beyond the habitat label | same-class pairs exchange more | refines "opportunity" |
| F8 | risk group / pathogenicity | clinical selection and sampling | positive, and partly an artefact | replaces the hand-written pathogen list |

Interactions tested, and only these: F2 x habitat (is the gut effect anoxia?), F4 x same-habitat (do spore-formers
exchange across habitats?), F1 x taxonomic distance (does the envelope barrier bite harder at distance?).

Multiple testing: 8 features + 3 interactions = 11 tests, Holm-corrected within the confirmatory set. Anything
else found along the way is exploratory and labelled as such.

### 10.5 The pair table does not need to be materialised

Every categorical exposure is a **match indicator derived from a categorical attribute**, so pairs collapse into a
contingency table over (stratum x attribute-combination of A x attribute-combination of B). With 11 habitats x 4
oxygen classes x 3 temperature classes x 2 envelope states = 264 combinations, the whole pair universe becomes
6 x 264 x 264 ~ 420,000 cells: exact, no sampling, and fast. Continuous features (F6 delta GC) are either binned
into the same scheme or handled on a case-control sample with an offset.

Consequence: **the ambitious arm costs the same as the simple one.** The cost table in Section 7 stands.

### 10.6 Inference

- CIs by **bootstrap over genomes** (not pairs), 200 replicates, as the current analysis does; pairs share genomes,
  so pair-level intervals would be several times too narrow.
- Report the **feature correlation matrix first**. Adjusted odds ratios from near-collinear predictors are
  unstable and must not be quoted without it.
- Every feature's marginal analysis runs on its own subset (fields are unevenly populated); the joint model needs
  complete cases. **Report both**, with n for each.
- Residual phylogenetic confounding within rank strata is handled as now, by also running lineage strata.

## 11. The GTDB baseline to contrast against (frozen before any BacDive data arrives)

Snapshot of `results_hgt/all_flankcontig_reciprocal/ecology_isolate.json`, the isolate arm the headline rests on:

| quantity | value |
|---|---|
| habitat-labelled isolate representatives | **14,881** |
| exchanging pairs | 41,593 |
| MH odds ratio, cross-genus | **4.77** |
| MH odds ratio, cross-family | 5.23 |
| MH odds ratio, same genus | 2.77 |
| within lineages, no pathogens (Table 18) | **4.16 (3.45-4.94)** |
| gut, between orders | 27.8x raw, 3.3x within lineages without pathogens |
| engineered | 13.3x raw, 6.1x |
| other host sites | 12.9x raw, 14.4x |
| soil | 0.16x raw, 0.33x |
| plant / freshwater / sediment | 0.05 / 0.11 / 0.27 raw |

Per-stratum counts (isolates): same genus 12,505/165,191 vs 7,213/251,334 (ratio 2.64); same family 5,682/334,966
vs 3,204/795,622 (4.21); and so on. Complete-genome arm: 4,014 genomes, MH 2.00 (1.5-2.5).

Label coverage today, the gap BacDive addresses:

| isolate representatives | n |
|---|---|
| total | 38,398 |
| `unknown` (no usable isolation source) | **19,890** |
| `other` (text present, matched no rule) | **3,627** |
| usable habitat class | 14,881 |

So **~23,500 isolate representatives carry no usable habitat class**, against 14,881 that do. If BacDive labels
even half of them the labelled set roughly doubles.

## 12. Stages

Data under `data/bacdive/`, results under `results_hgt/bacdive/`, code in `bench_real/hgt_bacdive.py`.

| stage | what it does | output |
|---|---|---|
| `probe` | 20-50 API calls: confirm v2 endpoints, response shape, field names, whether a bulk dump exists, measure per-call latency | `probe.json`, a decision on the fetch strategy |
| `fetch` | download every BacDive strain record, gzipped in chunks, resumable, polite (1-2 req/s, backoff on 429/5xx) | `data/bacdive/raw/*.json.gz` |
| `link` | three keys in precedence order: assembly accession, culture collection number, type-strain-by-species-name | `results_hgt/bacdive/link.tsv`, yield table by key |
| `labels` | crosswalk BacDive Cat1/Cat2/Cat3 onto our 11 classes; emit `genomes_bacdive.tsv` in the exact shape of `data/hgt/genomes.tsv` | relabelled genome table |
| `concord` | cross-tabulate NCBI-derived class against BacDive class where both exist | concordance matrix |
| `ecology` | re-run `hgt_ecology.py` unchanged against the same pairs table, for three label sets: NCBI-only, BacDive-only, union | three ecology JSONs |
| `features` | build the (stratum x attr-combo x attr-combo) contingency table; marginal and adjusted odds ratios; bootstrap | `features.json` |
| `report` | contrast everything against the Section 11 baseline | `report_hgt/bacdive_results.md` |

**Decision gate after `link`:** if fewer than 5,000 previously unlabelled isolates gain a label, stop after
`concord` and report this as a robustness check rather than an extension.

**Decision gate after `labels`:** measure per-field coverage of F1-F8. Any feature under ~2,000 labelled genomes
is dropped from the confirmatory set and reported as underpowered, not as null.

## 13. Operational rules

- All data to `/usr1` (6.3 TB free); nothing on the `/home` SSD. Expected footprint under 10 GB.
- Downloads land in their own directory and are treated as untrusted data: parsed with `python3 -I`, never
  executed, no interpreter run from inside that directory.
- The API is called with a generic client string and no personal details of any kind.
- Serialise large I/O; this job is tiny but the host is shared.
- `hgt_ecology.py` is **not modified** - the relabelling happens upstream, in the genome table, so that the
  BacDive numbers and the GTDB numbers come out of identical code.
