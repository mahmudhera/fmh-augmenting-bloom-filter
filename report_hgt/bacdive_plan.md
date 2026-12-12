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
