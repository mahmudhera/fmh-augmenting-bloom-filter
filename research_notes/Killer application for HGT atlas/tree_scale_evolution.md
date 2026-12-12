# Tree-scale evolutionary and ecological questions a GTDB-scale recent-HGT atlas could settle

Scope: literature 2018–2026 (classics where load-bearing), surveyed 2026-12-07. Throughout, "the atlas" = the project's own
unpublished result (199,923 GTDB R232 species reps, 5 kb windows, aif FracMinHash+Bloom search, recent transfer = >=99% identity
over >=1 kb between different genera, alignment-confirmed; 46,467 genomes / 23% cross-genus, 14,909 / 7.5% cross-phylum,
1.50M shared genes). Atlas numbers are the user's own data, not literature, and are marked as such.

**The single most important thing in these notes:** the closest prior art is **Sheinman et al. 2021, eLife** — exact-match
detection of recent HGT across 93,481 RefSeq genomes, reporting **32.6% of species cross-family and ~8% cross-phylum**. The
atlas is a 2x-larger, GTDB-taxonomy, alignment-confirmed version of that design. Everything below is written with that novelty
risk in the foreground, and the candidates are ranked by how far they get *past* Sheinman rather than alongside him.

---

## Q1. Tempo and distance: how does recent transfer decay with phylogenetic distance, and are there "highways"?

### Takeaway
Distance decay of HGT is universally reported but never *measured* at tree scale with recent transfers — every large study
either infers ancient transfers by reconciliation (which under-samples recent events ~30-fold) or measures recent transfers on
a database an order of magnitude smaller and without a consistent taxonomy. The genuinely open, high-impact question is not
"does transfer respect phylogeny?" (it does) but **the functional form of the decay and whether a hub/highway term is needed** —
and there is a live, explicit, two-paper quantitative disagreement (8% vs <2% cross-phylum) that the atlas can adjudicate in days.

### Cited Findings

**Closest prior art (highest novelty risk)**
- Sheinman, Arkhipova, Arndt, Dutilh, Hermsen & Massip, *eLife* 10:e62719 (2021): exact matches >300 bp between genomes of
  different genera, MUMmer `-maxmatch`, over **93,481 RefSeq bacterial genomes / 1,343,042 contigs / ~0.4 Tbp**; restricted
  dataset contained **138,273 matches >300 bp** — [eLife via PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/)
- Same paper's headline prevalence: **32.6% of RefSeq species had exchanged DNA with a species of a different family; ~8% with
  a different phylum**, spanning 19 of 34 phyla — [PMC8270642](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/)
- Same paper, distance decay: the effective-rate prefactor *A* spans **10^-16 to 10^-8** across family pairs, and genera within
  the same family have a prefactor **>1,000x higher** than genera from different phyla —
  [PMC8270642](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/)
- Same paper, ecology: effective HGT rate among gut bacteria is **~1,000x higher** than among marine bacteria; rates are higher
  within Gram-positive or within Gram-negative groups than between them, and likewise for GC-poor/GC-rich groups —
  [PMC8270642](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/)
- Same paper, function: AMR genes enriched **36.6x**, ICEs **23.9x**, phage/mobile-element **4.6x**, virulence **3.4x**,
  biocide/metal resistance **3.6x**; exotoxins and small regulatory RNAs **depleted ~100x** —
  [PMC8270642](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/)
- Same paper, cross-domain: bacteria–archaea comparisons yielded only a *few* matches >300 bp, the longest **727 bp** —
  [PMC8270642](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/)
- Same paper, timescale: the method detects events from roughly **the last 1,000 years**; a 19,117 bp match between
  *Enterococcus faecium* and *Atopobium minutum* was estimated at **~60 years old** (large uncertainty) —
  [PMC8270642](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/)

**The power-law / network-topology thread (the theoretical frame the atlas would feed)**
- The match-length distribution (MLD) tail follows a **power law with exponent -3** over 2–4 orders of magnitude; the authors
  derive this from continuous HGT followed by mutational fragmentation of initially exact matches —
  [PMC8270642](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/)
- Sheinman, Stentella, Etheimer, Massip & Arndt, *Genome Biology and Evolution* 2026 (evag099; bioRxiv 2025.11.20.689518):
  single episodic transfer events yield **exponential** MLDs while continuous sustained HGT yields **power-law tails**, and the
  **power-law exponent is analytically linked to the topology of the transfer network, distinguishing intra-clade transfers from
  hub-mediated dissemination** — [Europe PMC record, PMC13148533](https://europepmc.org/article/MED/41999584)
- Same paper: a genus-specific "**transferability**" parameter governing pairwise HGT rates, **plus a single high-transferability
  hub**, reproduces the observed data — [Europe PMC, PMC13148533](https://europepmc.org/article/MED/41999584)
- The "highways of gene sharing" framing originates with Beiko, Harlow & Ragan, *PNAS* 2005, cited for preferential sharing
  among specific prokaryote groups; Kloesges, Popa, Martin & Dagan, *MBE* 2011 built gene-sharing networks across
  **329 proteobacterial genomes** and found the five proteobacterial classes fall into two main modules —
  [Kloesges 2011, PMC3021791](https://pmc.ncbi.nlm.nih.gov/articles/PMC3021791/)
- Dagan, Artzy-Randrup & Martin, *PNAS* 2008 estimated that **at least 81 ± 15%** of genes in each genome studied had been
  involved in lateral transfer at some point — [PNAS](https://www.pnas.org/doi/10.1073/pnas.0800679105)

**The reconciliation-based state of the art (and why it misses recent transfers)**
- Dmitrijeva, Tackmann, Matias Rodrigues, Huerta-Cepas, Coelho & von Mering, *Nature Ecology & Evolution* 8:986–998 (2024):
  **78,315 high-quality genomes / 8,790 species** (proGenomes v2.2), 961,821 gene clusters spanning >5 species, RANGER-DTL
  gene-tree/species-tree reconciliation run 500x per cluster with an **>=80% consistency** and **>=0.5 branch support** filter —
  [PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817/)
- Same paper: **2.4 million** unique well-supported transfer events across **8,756 species and 1.7M species pairs (4.4% of all
  possible pairs)**; >=1 transfer detected in ~66% of 961,821 gene trees; on average **42.5%** of genes per species affected
  (IQR 35.9–50.5%) — [PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817/)
- **Critical gap statement:** in that 2.4M-event set, **only 3.1% of events involved gene pairs at >=99% nucleotide identity**,
  the threshold used by recent-transfer studies — [PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817/)
- Same paper: transfer counts negatively correlate with phylogenetic distance; co-occurrence also declines with distance and is
  modelled with a **power law** and corrected for. AMR-gene enrichment **increases** with species distance —
  [PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817/)
- Same paper, habitat (directly comparable to the atlas's habitat result): for transfers at **>=98% identity**, median
  transferred-gene fractions were **animal 1.32%, plant 0.46%, soil 0.16%, water 0.10%**; across *all* transfer events (any age)
  animal/water/soil showed **no significant difference** — [PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817/)
- Same paper, recent-vs-old function: recent transfers enriched for defence mechanisms, intracellular trafficking, cell-cycle
  control, transcription, replication/repair, mobilome and unknown function, with recent AMR transfers **>3-fold enriched**;
  old transfers enriched for metabolism (amino acid, carbohydrate, energy) —
  [PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817/)

**The live quantitative dispute the atlas can settle**
- Mishra, Weit & Lercher, *Molecular Biology and Evolution* 43(7):msag146 (2026): **33,918 bacterial genomes / 35,439 EggNOG v6
  gene families**; inter-phylum HGT candidates in only **796 families and 4,445 genomes**; identity cutoff 91.75%, "recent" =
  **100% identical** — [MBE](https://academic.oup.com/mbe/article/43/7/msag146/8733634)
- Same paper: **98.16% of genomes (33,294/33,918) have no recent inter-phylum HGT** passing filters, and only **195 genomes
  (0.57%)** have a dated transfer with known direction; **84.51%** of pairs are "older" rather than recent —
  [MBE](https://academic.oup.com/mbe/article/43/7/msag146/8733634)
- Same paper explicitly flags the conflict: it asks why its **under-2%** inter-phylum estimate differs from the **8%** reported
  by Sheinman et al. (2021), and whether most inter-phylum DNA exchanges yield functional genes —
  [MBE](https://academic.oup.com/mbe/article/43/7/msag146/8733634)
- Same paper, two-phase dynamics: a sharp peak at 100% identity indicates **rapid early loss**, while a near-uniform
  distribution at lower identities indicates **few losses afterwards**; survivors are enriched for informational functions and
  have far fewer protein interactions than non-transferred genes (mean PPI 6.81 vs 38.37, p<1e-5) —
  [MBE](https://academic.oup.com/mbe/article/43/7/msag146/8733634)

**Ecology-vs-phylogeny, the other active front**
- Smillie, Smith, Friedman, Cordero, David & Alm, *Nature* 480:241–244 (2011): **2,235 genomes**, **~10,770 recently transferred
  genes at >99% nucleotide identity**; ecology rather than geography or phylogeny principally shapes the network; human-body
  pairs ~25-fold more likely to share transferred DNA; ~60% of transfers among human-associated bacteria included an ARG —
  [Nature](https://www.nature.com/articles/nature10571)
- Douglas, Tromas, Gaudin, Lypaczewski, Bobay, Shapiro & Chaffron, *ISME J* 2026 (wraf275): **15,339 marine prokaryotic genomes**
  (11,833 MAGs, 1,862 SAGs, 1,644 isolates, from Ocean Microbiomics Database v1.0) mapped against **~1,862 ocean metagenomes**;
  the expected negative HGT–distance association holds, but **the co-occurrence/distance association is detectable only for
  closely related taxa**, refining the previously reported general trend —
  [ISME J via Europe PMC, PMC12815264](https://europepmc.org/article/MED/41378915)
- Same paper: the **co-occurrence–HGT association survives controlling for phylogenetic distance and measured environmental
  variables**; HGT is higher among particle-attached prokaryotes, with associations to chlorophyll a and photosynthetically
  available radiation — [PMC12815264](https://europepmc.org/article/MED/41378915)
- Lund, Parras-Moltó, Inda-Díaz, Ebmeyer, Larsson, Johnning & Kristiansson, *Nature Communications* 16 (2025): phylogenetic
  detection of horizontal ARG transfer across **~1 million bacterial genomes** integrated with **>20,000 metagenomes**;
  **genetic incompatibility (nucleotide composition dissimilarity) reduces** transfer likelihood between divergent bacteria,
  while **environmental co-occurrence increases it, especially in humans and wastewater** —
  [Nat Commun](https://www.nature.com/articles/s41467-025-57825-3)
- Zhou, Beltrán & Brito, *Science Advances* 7:eabj5056 (2021): functional content predicts the HGT network with
  **AUROC = 0.983**, rising to **0.990** for ARG transfers — [Sci Adv](https://www.science.org/doi/10.1126/sciadv.abj5056)
- Good, Bhatt & McDonald, *Trends in Microbiology* (2025): review arguing the field's next wave must **quantify HGT rates within
  diverse ecological contexts**, i.e. an explicit call for exactly this kind of measurement —
  [Trends Microbiol](https://www.cell.com/trends/microbiology/fulltext/S0966-842X(25)00100-3)
- Arnold, Huang & Hanage, *Nature Reviews Microbiology* 20:206–218 (2022), the canonical review: HGT is "arguably the most
  conspicuous feature of bacterial evolution", and the review's central caveat is that **not all transfer events are
  biologically significant** — many may be the outcome of an incessant process that only occasionally has a beneficial purpose —
  [Nat Rev Microbiol](https://www.nature.com/articles/s41579-021-00650-4)

**Scale precedent for the exact atlas criterion**
- Evans, Snitkin et al., *eLife* 9:e53886 (2020): nucmer all-by-all on **2,173 genomes**, keeping alignments **>=5 kb at 100%
  identity between different genera**; found shared sequences in 192 genomes across 11 genera in 51 clusters — i.e. **the
  atlas's exact criterion, previously applied only at single-hospital scale** —
  [eLife, PMC7156236](https://pmc.ncbi.nlm.nih.gov/articles/PMC7156236/)
- MetaCHIP (Song et al., *Microbiome* 2019) uses **>99% identity over >500 bp** between distantly related genomes (16S <97%),
  assessed on 2,094 genomes — [Microbiome](https://link.springer.com/article/10.1186/s40168-019-0649-y)

### Inferences
- **Candidate A1 — "The shape of the recent-transfer decay curve, and the hub term."** State of the art: distance decay is
  asserted everywhere but fitted only on *prefactors per taxonomic rank* (Sheinman 2021) or on reconciliation counts
  (Dmitrijeva 2024). The Sheinman 2026 GBE theory paper makes the exponent of the MLD a *readout of network topology* but
  fits it on <100k RefSeq genomes with NCBI taxonomy. **Open gap:** nobody has fitted recent-transfer frequency against a
  continuous, calibrated phylogenetic distance (GTDB RED or patristic distance on bac120/ar53) across the whole tree, nor
  tested power-law vs exponential vs power-law+hub with model selection. **How the atlas answers it in days:** the atlas
  already has every cross-genus pair; join pairs to GTDB patristic distance from the released bac120/ar53 trees (already
  shipped with R232, no download beyond GTDB), bin by distance, fit the three models by AIC, and fit the Sheinman 2026
  genus-transferability + hub model directly. **Extra data:** GTDB reference trees only. **Novelty risk: moderate-high** — the
  theory and the fitting machinery are Sheinman's; the atlas supplies data at 2x scale with a cleaner taxonomy and alignment
  confirmation. The novel part is model *selection* and the identity of the hubs. **Impact: moderate** on its own; high as
  Figure 1 of a paper whose punchline is elsewhere.
- **Candidate A2 — "Adjudicating the inter-phylum rate: 8% (Sheinman) vs <2% (Mishra/Lercher)."** This is the cleanest
  high-impact use of the atlas in the whole survey. Two 2021/2026 papers disagree by a factor of ~4–5 on a headline number, the
  2026 paper names the disagreement in print as an open question, and the disagreement is almost certainly *methodological*:
  Sheinman counts raw DNA matches, Mishra counts gene-family members at 100% amino-acid-level-aligned identity and so counts
  only transfers that became *functional annotated genes*. The atlas measures **7.5% cross-phylum**, with alignment confirmation
  and a 1 kb floor — i.e. it lands on Sheinman's side with a stricter criterion. **How the atlas answers it in days:** stratify
  the atlas's 14,909 cross-phylum genomes by (i) whether the shared block overlaps an annotated CDS, (ii) whether it is a
  transposase/integrase/conjugation gene (mobile-element DNA that is not a functional cargo gene), and (iii) block length, then
  show which definition recovers 8% and which recovers <2%. **Extra data:** none beyond the atlas's existing KEGG annotation.
  **Novelty risk: low** — nobody has reconciled the two. **Impact: high** — it converts a confusing literature contradiction
  into a settled, quantified statement, and it is a result reviewers at MBE/GBE/Nat Commun actively want.
- **Candidate A3 — "Transfer respects phylogeny, but the residuals are the biology."** Because distance decay is a settled
  qualitative fact, the publishable framing is the *residual*: which genus pairs transfer far more than their phylogenetic
  distance predicts. With 199,923 reps there is enough power to rank residual-outlier pairs genome-wide and ask what they share
  (habitat, GC, Gram, oxygen tolerance, MGE repertoire). This is the direct, measured version of Beiko's 2005 "highways," which
  has never been computed on recent transfers at tree scale. **Novelty risk: low-moderate.** **Impact: high** if the outliers
  turn out to be mechanistically interpretable (e.g. a specific conjugative element family).

### Gaps
- I could not find any 2022–2026 study that computes recent HGT across the full GTDB species-representative set. The absence is
  consistent across four differently-phrased searches, but absence of evidence from web search is weak evidence of absence; a
  bioRxiv-specific sweep closer to submission would be prudent.
- I did not find a published estimate of what fraction of 100%-identical cross-genus blocks are assembly/contamination
  artefacts at GTDB scale. Sheinman et al. flag contig misclassification and assembly error as a bias they could not fully
  remove — this is the first thing a reviewer will attack and there is no published benchmark to point to.
- The Sheinman 2026 GBE paper's hub identity (which genera are the high-transferability hub) was not retrievable from the
  abstract; I did not read its full text.

---

## Q2. Species boundaries: gene flow across the ANI gap

### Takeaway
The field has converged on "the 95% ANI gap is real but its *cause* is contested," with three incompatible explanations on the
table (recombination barrier, ecological cohesiveness, sampling artefact) and a 2025 *Nature Communications* paper concluding
species borders are **rarely** fuzzy. Every one of these studies measures gene flow in **core genomes of named species with
>=15 genomes** — a few thousand species at most. The atlas measures a complementary, never-measured quantity: **accessory/
whole-genome recent gene flow across the full ANI spectrum, for all 199,923 species reps including the uncultured majority.**

### Cited Findings
- Jain, Rodriguez-R, Phillippy, Konstantinidis & Aluru, *Nature Communications* 9:5114 (2018): high-throughput ANI across
  **~90,000 prokaryotic genomes** reporting a clear species boundary near 95% ANI —
  [Nat Commun](https://www.nature.com/articles/s41467-018-07641-9)
- Rodriguez-R et al., *mBio* 15(1):e02696-23 (2024): **18,123 complete isolate genomes from 330 species** (>=10 genomes each)
  show a second, *intra-species* discontinuity between **~99.2% and 99.8% ANI, centred near 99.5%**; 99.5% clusters are **~20%
  more accurate** for evolutionary and gene-content relatedness; the authors propose "**genomovar**" for these units, and
  note **many species show more than one gap (multimodal ANI distributions)**. The gap is reproduced in long-read metagenomes
  from human faecal samples — [mBio](https://journals.asm.org/doi/10.1128/mbio.02696-23)
- Bobay & Ochman, *Genome Biology* 23:239 (2022): across **>2,600 bacterial species**, the ~95% identity cutoff does **not**
  reliably mark where gene flow stops; the effective threshold varies **~90% to 98%** across lineages, and the authors propose
  that the availability of identical DNA segments for homologous recombination drives species boundaries —
  [Genome Biol](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-022-02809-5)
- Diop, Douglas & Bobay, *Nature Communications* 16 (2025): **23,853 genomes / 2,044 named species / 50 genera** after
  de-replication at 99.9% ANI; introgression defined as gene flow between the **core genomes** of distinct species, detected by
  non-monophyly in gene trees plus an identity filter (>2 SD above the species' typical core divergence) —
  [PMC12615716](https://pmc.ncbi.nlm.nih.gov/articles/PMC12615716/)
- Same paper, the numbers: mean **2.16%** of core genes introgressed (median 1.2%), **up to 13.98% in *Escherichia–Shigella***
  and 10.78% in *Cronobacter*; **0% in seven genera**; pairwise range 0–29.5% (e.g. *Vibrio*). On an ANI-species basis the mean
  rises to 8.13%, which the authors attribute to imprecise species borders —
  [PMC12615716](https://pmc.ncbi.nlm.nih.gov/articles/PMC12615716/)
- Same paper, the boundary: introgression occurs at appreciable levels **only above ~90% sequence identity**; a 95% ANI cutoff
  is **not universal** (they used 94–96% per genus) and the appropriate threshold is lineage-specific and cannot be predicted
  exactly — [PMC12615716](https://pmc.ncbi.nlm.nih.gov/articles/PMC12615716/)
- Same paper, function and conclusion: only coenzyme metabolism (P=0.0006) and amino-acid transport/metabolism (P=0.02) are
  overrepresented among introgressed genes; translation genes are underrepresented (P<1e-5); the authors conclude
  **introgression is rarely adaptive** and **does not substantially blur species borders** —
  [PMC12615716](https://pmc.ncbi.nlm.nih.gov/articles/PMC12615716/)
- Same paper, ecology: evidence for an ecological driver is **weak** — agricultural isolates of *Campylobacter* and
  *Escherichia–Shigella* and environmental isolates of *Vibrio* each share more introgression within group, but the authors say
  the metadata are limited and "**no conclusive trend emerges**" — [PMC12615716](https://pmc.ncbi.nlm.nih.gov/articles/PMC12615716/)
- Conrad, Brink, Viver, ... & Konstantinidis, *Nature Communications* 15:9906 (2024): species and intraspecies units are
  maintained by **ecological cohesiveness coupled to high homologous recombination**, inferred from greater similarity in
  temporal abundance patterns of same-species genomes, with *Salinibacter ruber* as the case study where recombination is
  frequent and genome-wide enough to serve as the cohesive mechanism — [PMC11568254](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568254/)
- The dissenting position: "There is no evidence of a universal genetic boundary among microbial species" argues the apparent
  universal boundary arises from **uneven genome sampling**, and that intraspecific ANI in well-sampled species often drops
  below 95% — [bioRxiv preprint](https://www.biorxiv.org/content/10.1101/2020.07.27.223511.full.pdf)

### Inferences
- **Candidate B1 — "Recent gene flow as a continuous function of ANI, for all of GTDB."** State of the art measures gene flow
  only in the **core genome** of **named, well-sampled species** (Diop 2025: 50 genera; Bobay 2022: 2,600 species) or only
  within-species (Rodriguez-R 2024: 330 species). **Open gap:** nobody has plotted *recent accessory-genome transfer rate*
  against ANI continuously from 100% down through 95%, 90%, 80% and into cross-phylum, for the whole tree. This is the shape
  that would show whether the 95% gap is a **gene-flow discontinuity** or just a clustering discontinuity in vertical descent.
  **How the atlas answers it in days:** the atlas already has every genome pair sharing a >=1 kb / >=99% block. Compute ANI for
  a stratified sample of pairs with skani or fastANI (minutes per 10k pairs on 64 cores), and plot shared-block rate vs ANI.
  The decisive test: **is there a step at 95% ANI in accessory-block sharing, after conditioning on habitat?** If there is no
  step, the atlas shows the species gap is a barrier to *core-genome* recombination but **not** to accessory gene flow —
  which is a genuinely new and quotable statement. **Extra data:** skani/fastANI (seconds to install), nothing else.
  **Novelty risk: low.** Every existing study is confined to the core genome or to one taxonomic rank. **Impact: high** —
  it speaks directly to "speciation by loss of gene flow" and would be read by the Konstantinidis, Bobay/Shapiro and Polz camps.
- **Candidate B2 — "Does the ANI gap exist in the uncultured majority?"** Rodriguez-R 2024's 330 species are **complete isolate
  genomes**; Diop 2025 uses named species with >=15 genomes. The atlas spans MAGs across CPR, DPANN and the uncultured bulk of
  GTDB, and already reports **complete genomes 30.6% vs MAGs 21.3%** cross-genus sharing (project data). **Open gap:** whether
  gene-flow-based species cohesion is an artefact of studying culturable, high-Ne, host-associated lineages. **Extra data:**
  none beyond GTDB metadata. **Novelty risk: low.** **Impact: high but with a methods burden** — the MAG-vs-isolate difference
  must first be shown not to be a MAG-completeness artefact (see Gaps).
- **Candidate B3 — "Gene flow at the genomovar boundary."** Rodriguez-R 2024's 99.5% intra-species gap is brand new and nobody
  has asked whether recent transfer changes across it. The atlas's >=99% identity criterion unfortunately **straddles** that
  boundary, so this would need a re-run at tiered identity thresholds — cheap, but a re-run. **Novelty risk: low.**
  **Impact: moderate** — of great interest to the Konstantinidis group specifically, less so to a general audience.

### Gaps
- No source I found quantifies **accessory-genome** (as opposed to core-genome) gene flow as a continuous function of ANI across
  many genera. This is the strongest single signal in these notes that B1 is genuinely open — but it is an argument from absence
  and should be double-checked against the Bobay 2022 *Genome Biology* full text, which I read only via search snippets.
- I did not retrieve the Polz-lab position on the species gap. Searches that named Polz and Shapiro returned only the
  Konstantinidis-group work. The report writer should treat the "three camps" framing as my inference, not a sourced claim.

---

## Q3. Ecologically and climatically important traits: is a tree-wide census of recent mobility possible?

### Takeaway
For almost every biogeochemically important trait, the literature consists of **single-lineage case studies** ("this clade
appears to have acquired nif/dsr/mcr by HGT") inferred by reconciliation on tens to hundreds of genomes. **No trait has a
tree-wide census of recent mobility.** This is the largest genuinely open space in the survey — and it is the one place where
the atlas can produce a first-of-its-kind result rather than a better version of something existing. The best trait candidates,
ranked by (open gap x tractability x audience): **anti-phage defence systems > nitrogen fixation > metal/antibiotic resistance
co-selection > sulfur cycling > rhodopsins > methanogenesis > plastic/PFAS degradation.**

### Cited Findings

**Anti-phage defence (strongest candidate)**
- Bernheim & Sorek, *Nature Reviews Microbiology* 18:113–119 (2020), the "pan-immune system" model: a bacterium's effective
  immunity is encoded by its **pan-genome**, not its genome, because strains acquire defences from relatives by HGT; defence
  genes rank as the **second most dynamic class of genes after mobile genetic elements** in rates of gain and loss —
  [Nat Rev Microbiol PDF](https://www.weizmann.ac.il/molgen/Sorek/files/publications/Bernheim_NRmicro_2019.pdf)
- Hochhauser, Millman & Sorek, *PLOS Genetics* 19:e1010694 (2023): across **>1,300 *E. coli* strains**, anti-phage defence
  systems are **almost always carried on mobile genetic elements** (prophages, transposons, conjugative elements), with
  prophages the most abundant carrier; the *E. coli* genome has **4.7 hotspots** occupied by defence-system-containing MGEs —
  [PLoS Genet, PMC10121019](https://pmc.ncbi.nlm.nih.gov/articles/PMC10121019/)
- Kogay et al., *Environmental Microbiology* 26 (2024): across **73 defence systems in 12 species**, only a specific subset in
  certain taxa substantially reduces HGT, and hosts of those systems have **smaller pangenomes and fewer phage-related genes**;
  apparent links between defence systems and higher gene gain may instead reflect movement of the MGEs that carry them —
  [Environ Microbiol](https://enviromicro-journals.onlinelibrary.wiley.com/doi/full/10.1111/1462-2920.16630)
- Dmitrijeva 2024 independently found **defence mechanisms** to be the top-enriched COG category among *recent* transfers —
  [PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817/)
- A 2024 *Cell Host & Microbe* review states that most defence systems are carried by mobile elements and that **the mechanism
  of their mobility remains to be understood** — [Cell Host Microbe](https://www.cell.com/cell-host-microbe/fulltext/S1931-3128(24)00189-6)

**Nitrogen fixation**
- *BMC Genomics* 25 (2024), "Exploring diazotrophic diversity: unveiling Nif core distribution and evolutionary patterns in
  nitrogen-fixing organisms": HGT and gene duplication complicate the use of nifH as a diazotroph marker, and nifH copies occur
  in non-fixing organisms, biasing predictions of new diazotrophs —
  [BMC Genomics](https://link.springer.com/article/10.1186/s12864-024-10994-9)
- Two 2026 bioRxiv preprints report nif-cluster HGT in single lineages: acquisition of a nif cluster by a unicellular
  *Synechocystis* from filamentous cyanobacteria
  ([preprint](https://www.biorxiv.org/content/10.64898/2026.04.18.719408v1.full)), and multiple recombination events spanning
  almost the entire nifH sequence among marine *Thalassolituus*
  ([preprint](https://www.biorxiv.org/content/10.64898/2026.08.28.747955v1.full)). **Both are preprints, not peer reviewed.**

**Nitrification**
- Palomo et al., *ISME J* 12 (2018): reconciliation infers **two separate early amoA transfers from β-proteobacterial ammonia
  oxidisers to an ancestor of comammox *Nitrospira***, followed by losses in some clades; later divergence between clades A1 and
  A2 is also attributed to HGT — [ISME J](https://www.nature.com/articles/s41396-018-0083-3)
- The original comammox discovery paper (van Kessel et al., *Nature* 528, 2015) argued the comammox AMO was phylogenetically
  distinct enough that **recent acquisition by HGT from known ammonia oxidisers was unlikely** — a position the 2018 work
  revised — [Nature](http://www.nature.com/nature/journal/v528/n7583/abs/nature16459.html)

**Sulfur cycling**
- *ISME J* 18:wrae167 (2024), "Evolutionary history and origins of Dsr-mediated sulfur oxidation": found patterns of **both
  vertical and horizontal transfer of dsrAB among SAR324**, analysing 31 SAR324 genomes encoding DsrAB —
  [ISME J](https://academic.oup.com/ismej/article/18/1/wrae167/7744988)
- Earlier work proposed that dsrAB/16S incongruences are "mostly indicative of horizontal gene transfer of dsrAB among major
  SRM taxa" and that a DSR gene cluster may move as a unit —
  [J Bacteriol 2005](https://journals.asm.org/doi/10.1128/jb.187.20.7126-7137.2005)

**Rhodopsins and photosynthesis**
- Frigaard, Martinez, Mincer & DeLong, *Nature* 439:847–850 (2006): proteorhodopsin genes are shared by Archaea and Bacteria via
  lateral transfer in Hawaiian waters — [Nature](https://www.nature.com/articles/nature04435)
- Reviews describe rhodopsin phototrophy as a compact **six-gene "cassette" that can confer phototrophic potential on new hosts
  with relative ease if transferred laterally** — [MMBR](https://journals.asm.org/doi/full/10.1128/mmbr.00003-16) — and a 2023
  *ISME J* study of cultivated Verrucomicrobiota attributes the system's wide taxonomic spread to the simplicity of the proton
  pump gene system and consequent ease of horizontal transfer — [ISME J](https://www.nature.com/articles/s41396-023-01412-1)

**Methanogenesis / methanotrophy**
- McrA evolution in traditional euryarchaeal methanogens **largely follows vertical inheritance**; a 2019 *Nature
  Communications* study inferred frequent horizontal transfer among **alkanotrophs** and a possible transfer between
  Mcr-containing Bathyarchaeia and Methanonezhaarchaeia whose direction could not be resolved —
  [Nat Commun](https://www.nature.com/articles/s41467-019-12574-y)
- Divergent McrA operons in deep-subseafloor Archaeoglobi were concluded to be **horizontally acquired** —
  [ISME J 2019](https://academic.oup.com/ismej/article/13/5/1269/7475219)

**Biosynthetic gene clusters (contested)**
- A 2025 *Essays in Biochemistry* review frames BGC transfer as letting bacteria "acquire entire biosynthetic pathways in a
  single evolutionary event", with phages as one route — [Essays Biochem](https://doi.org/10.1042/ebc20250014)
- **Counterevidence:** a *Salinispora* analysis concluded a majority of BGCs in *Salinispora* genomes are conserved through
  vertical descent — [bioRxiv](https://www.biorxiv.org/content/10.1101/2020.12.19.423547.full.pdf)
- Wu et al., *iMetaOmics* (2025), HTBGC-Finder: systematic characterisation of horizontally transferred BGCs in the human gut
  microbiota — [iMetaOmics, PMC12806405](https://pmc.ncbi.nlm.nih.gov/articles/PMC12806405/)

**Plastic / xenobiotic / PFAS degradation (weakest candidate)**
- A 2026 study of a natural PET-degrading consortium found predicted HGT events linked mainly to survival, biofilm formation and
  metabolic flexibility, **not to PET depolymerisation itself**, and concluded no transferred gene set was sufficient to explain
  PET degradation as a recently acquired pathway — [PMC13595931](https://pmc.ncbi.nlm.nih.gov/articles/PMC13595931)
- PETase-carrying bacteria are widely distributed across the global oceans —
  [ISME J 2025, wraf121](https://academic.oup.com/ismej/article/19/1/wraf121/8159680)
- I found **no** peer-reviewed evidence that PFAS-degradation genes spread by HGT (see Gaps).

**Resistance (metal and antibiotic)**
- Lund et al., *Nat Commun* 16 (2025) is the current state of the art for ARG mobility: ~1M genomes + >20k metagenomes, with
  **nucleotide-composition incompatibility** and **environmental co-occurrence** as the two dominant predictors —
  [Nat Commun](https://www.nature.com/articles/s41467-025-57825-3)
- A 2026 study reports that a fluoroquinolone resistance gene, **qrtA**, originated in environmental *Vagococcus*-related
  bacteria and circulates on linear plasmids moving between *Vagococcus* and hospital-associated *Enterococcus* —
  [PMC13798101](https://pmc.ncbi.nlm.nih.gov/articles/PMC13798101/)

### Inferences
- **Candidate C1 (recommended) — "The first tree-wide census of recent anti-phage defence-system mobility."** State of the art:
  the pan-immune model is a *hypothesis* supported by (i) gain/loss dynamics in reference genomes (Bernheim & Sorek 2020) and
  (ii) one species' MGE carriage (Hochhauser 2023, *E. coli*), plus a 12-species study whose conclusion is that defence systems
  mostly *don't* block HGT (Kogay 2024). **Open gap:** nobody has measured, across the whole tree, **what fraction of defence
  systems are inside recently transferred DNA, how far across the tree each system family travels, and whether a genome's
  defence repertoire predicts how much foreign DNA it has recently acquired.** That last question is the pan-immune model's
  central untested prediction and is also the Kogay 2024 controversy. **How the atlas answers it in days:** run **PADLOC** or
  **DefenseFinder** over the 199,923 reps (both are HMM-based, embarrassingly parallel, hours on 64 cores), intersect
  defence-system coordinates with the atlas's shared-block coordinates, and produce (a) per-system-family recent-mobility rate,
  (b) maximum taxonomic distance travelled per family, (c) regression of per-genome recent foreign-DNA load on defence
  repertoire size, controlling for genome size and habitat. **Extra data:** DefenseFinder/PADLOC databases (<1 GB download).
  **Novelty risk: low** — I found no tree-wide recent-mobility census of defence systems; the closest is a non-peer-reviewed
  BERDL pangenome project page reporting that six of seven defence systems are enriched in the auxiliary and singleton
  pangenome of a 293K-genome pangenome ([project page](https://beril.kbase.us/projects/phage_defense_arsenal)) — a
  presence/absence enrichment, not a measured transfer census. **Impact: high.** The defence-systems field (Sorek, Rocha,
  Bernheim) is one of the fastest-moving in microbiology, publishes in Nature/Science/Cell routinely, and currently lacks
  exactly this number. It also ties straight back to the atlas's own finding that transposases, integrases and conjugation
  machinery are enriched in shared DNA.
- **Candidate C2 — "A tree-wide recent-mobility census of nitrogen fixation."** State of the art is explicitly fragmentary:
  the 2024 *BMC Genomics* survey's own framing is that HGT confounds nifH as a marker. Every recent nif-transfer claim is a
  single-lineage preprint. **Open gap:** how many genera have acquired a *complete, recently transferred* nif cluster, from
  whom, and in which habitats. **How the atlas answers it in days:** map nifHDKENB (KEGG K02588/K02591/K02586 etc., already in
  the atlas's KEGG annotation of 1.50M shared genes) onto shared blocks and count cross-genus nif-bearing blocks, then
  reconstruct donor-recipient genus pairs. **Extra data: none** — this is a database query on data already on disk, possibly
  a half-day of work. **Novelty risk: low-moderate** (risk that the count is small and the result is a null). **Impact: high
  if the count is non-trivial** — nitrogen fixation is the trait a general-audience journal cares about, and "X genera acquired
  nitrogen fixation within the last ~1,000 years" is a headline. **Caveat:** a >=1 kb block will usually capture only part of a
  ~20 kb nif cluster, so the honest claim is "recent transfer of nif-cluster DNA", not "transfer of the whole trait."
- **Candidate C3 — "Metal/antibiotic resistance co-selection across habitats."** The atlas already reports metal **and**
  antibiotic resistance enrichment (project data), matching Sheinman's 36.6x AMR / 3.6x biocide-metal. Lund 2025 owns the ARG
  prediction space at 1M genomes. **The differentiated question** the atlas can answer and Lund cannot: **do metal and
  antibiotic resistance genes travel on the *same* recent blocks, and is co-transfer concentrated in engineered habitats?**
  That is a direct, measured test of the co-selection hypothesis at tree scale. **Novelty risk: moderate** (co-selection is a
  well-worn idea; the tree-scale measurement is not). **Impact: moderate-high**, with a One Health audience.
- **Candidate C4 — rhodopsins.** The "six-gene cassette moves easily" claim is twenty years old and has never been quantified
  at tree scale. A one-day KEGG query on the atlas (K04641 and the carotenoid/retinal genes) would give the first count of
  recent cross-genus rhodopsin-cassette transfers. **Novelty risk: low. Impact: moderate** — likely limited by the atlas's
  depletion in marine/freshwater habitats, which is exactly where rhodopsins live.
- **Candidates C5–C7 (methanogenesis, sulfur, plastic/PFAS): weak.** mcrA is reported as largely vertical in methanogens; dsrAB
  HGT is already well established qualitatively; and the PET literature actively argues *against* recent HGT of the degradative
  function. These would most likely produce nulls, and the atlas's habitat depletion in sediment and soil makes a null hard to
  interpret.

### Gaps
- **PFAS:** I found no peer-reviewed study of horizontal transfer of PFAS-degradation genes. Searches returned only plastic
  degradation. Either the literature does not exist or my queries missed it; the report writer should not assert either way.
- I could not verify from the Kogay 2024 abstract/snippet which 12 species were used, which weakens my characterisation of its
  scope.
- I did not find a published, tree-wide recent-mobility census for **any** trait, which is the basis of the whole Q3 argument.
  This is an argument from absence across five differently-phrased searches; it is suggestive but not proof.

---

## Q4. Uncultured and symbiotic lineages: CPR, DPANN, and cross-domain transfer

### Takeaway
CPR/DPANN HGT is acknowledged as important and explicitly described as under-studied; there is no tree-wide measurement of
recent transfer involving these lineages, and cross-domain (bacteria<->archaea) recent transfer has exactly one quantitative
datapoint in the literature — Sheinman's "only a few matches >300 bp, longest 727 bp." The atlas's CPR 6.6% / DPANN 4.9%
figures (project data) are, as far as I can establish, the first systematic numbers of their kind. This is a **high-novelty,
moderate-impact** area: genuinely open, but with a smaller audience than Q1–Q3.

### Cited Findings
- Sheinman et al. 2021 is the only tree-scale quantification of recent cross-domain transfer I found: bacteria–archaea
  comparisons yielded **only a few matches >300 bp, the longest 727 bp** —
  [PMC8270642](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/)
- A 2020 phylogenomic study (QPD method) argued that gene transfer between archaea and bacteria is generally rare because of a
  barrier between the domains, and that within-domain transfer is more frequent, especially among bacteria —
  [PubMed 32709941](https://pubmed.ncbi.nlm.nih.gov/32709941/)
- A 2025 bioRxiv preprint traces the **archaellum** (archaeal motility machinery) into Chloroflexota bacteria via **two separate
  archaea-to-bacteria transfer events** — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.02.02.636118v1.full).
  **Preprint, not peer reviewed.**
- A 2026 *Nature Communications* phylogenetic-reconciliation study of archaeal evolution reports **significantly higher gene
  loss and transfer rates in DPANN clusters** than in euryarchaeal and thermoproteotal lineages, and suggests ectosymbiosis
  could explain genome expansion in some lineages through frequent transfer —
  [Nat Commun](https://www.nature.com/articles/s41467-026-76386-7)
- *Micrarchaeota* (DPANN) divergent host dependency was driven by HGT and gene loss, with less-host-dependent organisms
  apparently evolving from symbionts by gradually acquiring free-living-associated genes —
  [PubMed 41684701](https://pubmed.ncbi.nlm.nih.gov/41684701/)
- Reported placements of DPANN near Euryarchaeota may stem from **unmodelled HGT between DPANN symbionts and their euryarchaeal
  hosts** — i.e. recent symbiont-host transfer is a live confounder for the archaeal tree itself —
  [search-surfaced; see Nat Commun 2026 above](https://www.nature.com/articles/s41467-026-76386-7)
- A 2024 *Nature Communications* groundwater virome study found small-celled symbionts (CPR bacteria, DPANN archaea) more
  susceptible to viral lysis, with some viruses carrying genes that assist symbiont adhesion to free-living microbes —
  [Nat Commun](https://www.nature.com/articles/s41467-024-51230-y)
- Zhang & Han (2026, Research Square preprint): across **6,411 CPR representative genomes**, a cysteine-protease family occurs
  in only **14.0% of species** and is **entirely absent from Saccharimonadia (1,310 species)**; AU tests reject the GTDB species
  tree (AU=0.000; ΔLogL=1,039) in favour of HGT —
  [Research Square](https://doi.org/10.21203/rs.3.rs-11407101/v1). **Preprint, not peer reviewed; single gene family.**

### Inferences
- **Candidate D1 — "Recent transfer between CPR/DPANN symbionts and their hosts."** **Open gap:** the symbiont-host transfer
  that the archaeal-tree literature now blames for phylogenetic artefacts has never been measured directly on recent,
  near-identical DNA. **How the atlas answers it in days:** take all atlas blocks with one endpoint in CPR (Patescibacteria) or
  DPANN, and tabulate the taxonomy of the partner. If partners are enriched for the known or suspected host lineages
  (*Actinomycetota* for Saccharimonadia; *Thermoplasmatota*/*Methanobacteriales* for various DPANN), that is direct evidence of
  ongoing symbiont-host exchange. **Extra data: none.** **Novelty risk: low.** **Impact: moderate-high** — it would supply the
  empirical basis for a confounder the archaeal phylogenomics community currently only asserts.
- **Candidate D2 — "Is the domain barrier real for recent transfer?"** Sheinman's near-null result (longest bacteria-archaea
  match 727 bp) was obtained on RefSeq, which is heavily biased toward cultured bacteria and contains comparatively few archaeal
  genomes. GTDB R232 contains far more archaeal reps including DPANN. **Open gap:** whether the apparent domain barrier
  survives balanced sampling. **How the atlas answers it in days:** count and alignment-verify every bacteria-archaea block in
  the atlas, then normalise by available genome pairs per domain. Either result publishes: a confirmed barrier at 10x the
  archaeal sampling, or a measured rate where the literature has only an anecdote. **Novelty risk: low.** **Impact: moderate.**
  **Important caveat:** cross-domain near-identical matches are the single most likely class to be **MAG binning artefacts**,
  so this candidate carries the highest false-positive burden of any in these notes.
- Related project asset: the user's own Phase 25/26/27 work on unbinned contigs (binning loses transfer DNA, 3.3x) is directly
  relevant here — it means CPR/DPANN rates in the atlas are likely *underestimates*, which strengthens rather than weakens D1.

### Gaps
- I found **no** peer-reviewed, genome-scale study of recent HGT specifically between CPR/DPANN symbionts and their hosts. The
  only genome-database-scale CPR HGT analysis I located is a single-gene-family preprint.
- I could not find a quantitative, modern estimate of the bacteria<->archaea recent transfer rate beyond Sheinman's anecdote
  and the 2020 QPD modelling study. A PeerJ study claims bacteria-to-archaea transfer may be ~5x larger than the reverse, but
  it is older and based on earlier data — [PeerJ](https://peerj.com/articles/3865/) — and I would not rely on it.

---

## Q5. The mobile gene pool: pangenome openness, selfish vs adaptive, insertion sequences

### Takeaway
The adaptive-vs-neutral pangenome debate is live and was moved substantially by one 2024 *Nature Ecology & Evolution* paper
using pseudogenes as a neutral reference across **668 GTDB species**. That paper measures *standing* accessory gene content;
it cannot measure the **flux**. The atlas measures the flux. Pairing the two — same taxonomy (GTDB), same species set — is a
cheap, well-posed, high-impact analysis that no one has done.

### Cited Findings
- Douglas & Shapiro, *Nature Ecology & Evolution* (2024), "Pseudogenes act as a neutral reference for detecting selection in
  prokaryotic pangenomes": **668 named prokaryotic species, each with >=9 genomes in GTDB**, using a ratio of singleton intact
  genes to singleton pseudogenes (s_i/s_p) as the test statistic; the results favour an **adaptive** model, with rare accessory
  genes often carrying adaptive value — [Nat Ecol Evol](https://www.nature.com/articles/s41559-023-02268-6);
  [preprint full text](https://www.biorxiv.org/content/10.1101/2023.05.17.541134v2.full)
- The accompanying News & Views, "A panoply of pangenomes" (*Nat Ecol Evol* 2024), states plainly that **whether prokaryotic
  pangenomes evolve under adaptive or neutral evolution is a matter of some debate**, because the large accessory complement
  makes a neutral reference hard to define — [Nat Ecol Evol](https://www.nature.com/articles/s41559-024-02421-9)
- The debate remains contested: a 2026 *Bioinformatics Advances* commentary argues the pangenome is "a statistical model, not a
  fixed biological property" and that including pseudogenes in pangenome analyses is itself debated —
  [Bioinform Adv](https://academic.oup.com/bioinformaticsadvances/article/6/1/vbag069/8571883)
- Haudiquet, Moura de Sousa, Touchon & Rocha: genes on MGEs can be **adaptive to the host as a by-product of selection acting on
  the element**, and the associated MGEs may endure fluctuating types of selection — i.e. the selfish/adaptive distinction is
  context-dependent rather than a property of the gene —
  [PLOS Biology (2025)](https://journals.plos.org/plosbiology/article/file?id=10.1371%2Fjournal.pbio.3003489&type=printable)
- Mishra, Weit & Lercher, *MBE* 2026 supplies the **turnover law** the mobile-gene-pool debate needs: a sharp peak at 100%
  identity (rapid early loss) followed by a near-uniform distribution at lower identities (few losses afterwards), with
  survivors enriched for informational functions and having far fewer protein interactions (6.81 vs 38.37 mean PPI) —
  [MBE](https://academic.oup.com/mbe/article/43/7/msag146/8733634)
- Dmitrijeva 2024 provides the complementary standing-content statistic: transferred genes have **2.07x (recipient) and 2.87x
  (donor)** the odds of being cloud (rare) genes and **0.46x / 0.37x** the odds of being extended-core genes, with older
  transfers having a higher extended-core fraction — [PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817/)
- Insertion sequences: Ngan et al. (*mBio* 2025) analysed the Lenski long-term evolution experiment and placed IS movement at
  the centre of large deletions and duplications across three transposase types —
  [PubMed 39636122](https://pubmed.ncbi.nlm.nih.gov/39636122/); a 2025 *Nucleic Acids Research* study from the University of
  Tokyo boosted IS activity in *E. coli* and observed frequent small deletions, rare large duplications and composite transposon
  formation — [U-Tokyo release](https://www.u-tokyo.ac.jp/focus/en/press/z0508_00408.html)
- IS elements drive clinical convergence: insertion sequences toggle capsule-related genes in *Klebsiella pneumoniae*, linking
  them to convergence of multidrug resistance and hypervirulence — [PMC12057282](https://pmc.ncbi.nlm.nih.gov/articles/PMC12057282/)
- *Evolution Letters* 9(5):576–588 (2025), "Horizontal gene transfer, segregation loss, and the speed of microbial adaptation":
  interactions between mobile elements can speed up or slow microbial adaptation depending on element-host conflicts —
  [Evol Lett](https://academic.oup.com/evlett/advance-article-pdf/doi/10.1093/evlett/qraf024/63898536/qraf024.pdf)

### Inferences
- **Candidate E1 (recommended, cheapest high-value analysis in these notes) — "Does recent transfer flux predict pangenome
  openness?"** Douglas & Shapiro's 668 species are **GTDB species** — the same namespace as the atlas. **Open gap:** whether
  pangenome openness (and their adaptive s_i/s_p signal) is driven by *influx* or by *retention*. **How the atlas answers it in
  days:** for each of those 668 species, compute the atlas's per-species cross-genus recent-transfer rate and regress it on
  pangenome openness and on s_i/s_p. A positive relation with openness but *not* with s_i/s_p would say openness is set by
  influx while adaptiveness is set by retention — a clean, quotable decomposition. **Extra data:** the Douglas & Shapiro
  supplementary tables (a few MB; the project also has GTDB genomes to recompute pangenomes if needed). **Novelty risk: low** —
  nobody has joined measured recent flux to a pangenome-openness statistic. **Impact: high**, and it lands in a debate that
  *Nature Ecology & Evolution* has already chosen to platform twice.
- **Candidate E2 — "Selfish vs adaptive, measured."** The atlas's KEGG annotation of 1.50M shared genes already shows
  transposases, integrases and conjugation machinery enriched and ribosomal genes depleted 0.36x (project data), matching
  Sheinman's 23.9x ICE enrichment and ~100x sRNA depletion. **The differentiated question:** what fraction of recently
  transferred DNA is **pure MGE machinery with no cargo** vs **cargo accompanied by machinery** vs **cargo alone**? That is the
  direct, tree-scale measurement of Rocha's selfish/adaptive/by-product trichotomy, and the atlas can compute it by annotating
  block *composition* rather than block *gene content*. **Novelty risk: low-moderate.** **Impact: moderate-high** — Rocha's
  framing is conceptual and has not been given a tree-wide number.
- **Candidate E3 — IS elements.** The IS literature is overwhelmingly experimental-evolution or single-pathogen. A tree-wide
  census of *recently transferred* IS families, and of whether IS load predicts recent foreign-DNA load, is open. **Novelty
  risk: low.** **Impact: moderate** — but risks being read as a methods curiosity, and IS-dense regions are also where
  assembly artefacts concentrate.
- **Candidate E4 — "Measure the turnover law directly."** Mishra 2026 infers a two-phase loss curve from an identity proxy on
  gene families. The atlas's block-length distribution across identity bins gives the same curve from DNA directly, at much
  higher resolution, and can be fitted to the Sheinman MLD theory. This is the most *theoretically* satisfying use of the atlas
  but has the narrowest audience.

### Gaps
- I did not find a Rocha-group tree-scale **census** of MGE cargo genes, which is what E2 would be competing against. The
  searches returned reviews and single-system papers. If such a census exists (e.g. in a 2024–2026 Rocha-lab paper I missed),
  E2's novelty drops sharply — worth one targeted check before committing.
- I could not retrieve per-species pangenome-openness values from the Douglas & Shapiro paper; I only confirmed the species
  count and method. E1's feasibility depends on their supplementary tables being per-species, which I did not verify.

---

## Q6. Big-picture debates where a tree-wide recent-transfer census would be decisive

### Takeaway
Four debates are live, explicitly stated in print by their participants, and quantitatively addressable with the atlas plus
data already on disk. Ranked by decisiveness: (1) the inter-phylum rate (8% vs <2%); (2) ecology vs phylogeny vs genetic
compatibility as the driver; (3) whether species borders are gene-flow borders; (4) adaptive vs neutral pangenomes. Notably,
**no flagship *Nature*/*Science*/*Cell* HGT paper appeared in 2025–2026** in my searches — the action has moved to *Nature
Microbiology*, *Nature Ecology & Evolution*, *Nature Communications*, *ISME J* and *MBE*. That is the realistic target tier.

### Cited Findings
- **Debate 1 (inter-phylum rate), stated in print as open:** Mishra, Weit & Lercher (*MBE* 2026) list among their open questions
  "why their under-2% estimate of inter-phylum transfer differs from the 8% reported by Sheinman et al. (2021), and whether
  most inter-phylum DNA exchanges yield functional genes" — [MBE](https://academic.oup.com/mbe/article/43/7/msag146/8733634)
- **Debate 2 (what drives HGT):** Smillie 2011 concluded **ecology, not geography or phylogeny**
  ([Nature](https://www.nature.com/articles/nature10571)); Dmitrijeva 2024 found co-occurrence effects that **survive**
  phylogenetic correction ([PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817/)); Douglas 2026 found the
  co-occurrence/distance link holds **only for closely related taxa** in the ocean
  ([PMC12815264](https://europepmc.org/article/MED/41378915)); Lund 2025 adds a third axis, **genetic incompatibility by
  nucleotide composition** ([Nat Commun](https://www.nature.com/articles/s41467-025-57825-3)); and a 2026 *Streptomyces* study
  found recombination constrained **primarily by phylogeny rather than geography**
  ([Microbiol Spectr, PMC12889140](https://pmc.ncbi.nlm.nih.gov/articles/PMC12889140/)). These are not reconcilable from the
  published numbers alone.
- **Debate 3 (species borders):** Diop, Douglas & Bobay 2025 conclude introgression "does not substantially blur species
  borders" ([PMC12615716](https://pmc.ncbi.nlm.nih.gov/articles/PMC12615716/)); Bobay & Ochman 2022 conclude the 95% cutoff
  does not reliably mark where gene flow stops and varies 90–98%
  ([Genome Biol](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-022-02809-5)); Conrad et al. 2024 attribute
  cohesion to **ecology plus recombination** ([PMC11568254](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568254/)); and a
  dissenting analysis attributes the boundary to **sampling**
  ([bioRxiv](https://www.biorxiv.org/content/10.1101/2020.07.27.223511.full.pdf)).
- **Debate 4 (adaptive vs neutral pangenomes):** stated as open in *Nature Ecology & Evolution*'s own News & Views —
  [Nat Ecol Evol](https://www.nature.com/articles/s41559-024-02421-9)
- **Debate 5 (continuous vs bursty HGT):** Sheinman et al. 2021 name this explicitly — "whether HGT is continuous or occurs in
  bursts is debated. Bursts could explain some deviations from the -3 law" —
  [PMC8270642](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/) — and the 2026 GBE paper turns the MLD shape into the
  discriminating statistic (exponential = episodic, power law = continuous) —
  [Europe PMC, PMC13148533](https://europepmc.org/article/MED/41999584)
- **The "why not where" problem has an identified mechanism candidate:** gut inflammation raises conjugative transfer by
  increasing donor and recipient **density** (PNAS 2012, mouse model), with the authors also noting an unidentified alternative
  mechanism — [PNAS](https://www.pnas.org/doi/10.1073/pnas.1113246109); a *Cell Host & Microbe* review attributes host-associated
  HGT to high bacterial densities and tight packing favouring conjugation —
  [Cell Host Microbe](https://www.cell.com/cell-host-microbe/fulltext/S1931-3128(23)00122-1); Groussin et al., *Cell* 184:2053–2067
  (2021) found elevated HGT in industrialised human microbiomes and proposed increased population density and diet/sanitation
  perturbation as the explanation, explicitly as a hypothesis —
  [Cell](https://www.cell.com/cell/fulltext/S0092-8674(21)00241-5)
- **A longitudinal benchmark for "recent":** Peng et al., *Nature Communications* 16 (2025): 676 faecal samples from 338
  individuals ~4 years apart; **5,644 high-confidence HGT events within the past ~10,000 years across 116 gut species**;
  species pairs with an HGT relationship were more likely to maintain stable co-abundance; an individual's mobile gene pool is
  highly personalised and stable; proton-pump-inhibitor use is linked to increased transfer of multidrug transporter genes —
  [Nat Commun](https://www.nature.com/articles/s41467-025-66612-z)

### Inferences
- **The strongest overall framing for the paper** is not "where exchange happens" (which repeats Smillie at scale and is the
  weakness the user already identified) but **"the first direct measurement of the recent-transfer flux, used to settle three
  disputes that inference-based methods cannot settle."** The reason this works is structural: reconciliation-based methods
  are *definitionally* bad at recent events — Dmitrijeva's own 2.4M-event dataset contains only **3.1%** of events at >=99%
  identity ([PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817/)). The atlas is 100% recent events. That is a
  complementarity argument, not a competition argument, and it is the honest one.
- **Addressing the "why not where" weakness directly.** The literature's proposed mechanism for habitat differences is
  **density/proximity** (PNAS 2012; Cell Host & Microbe 2023), and it has never been tested comparatively across habitats. The
  atlas's own striking finding — that **the gene content of transferred DNA is identical in every habitat while the rate
  differs ~10x** (project data) — is precisely the signature predicted by a **contact-rate** mechanism and *against* a
  **selection-for-different-functions** mechanism. Stated that way, the habitat result stops being descriptive and becomes a
  mechanistic test: *habitat sets the opportunity, not the content.* This reframing costs nothing, needs no new data, and
  converts the paper's acknowledged weakness into its thesis. **Novelty risk: low** (the mechanism is hypothesised but
  untested at scale). **Impact: high** — it is the sentence an editor would put in the abstract.
- A supporting quantitative test for that reframing, cheap on existing data: if contact rate drives the difference, the
  **functional composition of shared blocks should be statistically indistinguishable across habitats** (already observed) and
  the **habitat effect should be larger for cross-genus than for within-genus pairs** (testable from the atlas in hours), since
  contact opportunity matters more when phylogenetic compatibility is low.
- **Realistic venue read:** given that no flagship *Nature*/*Science*/*Cell* HGT paper surfaced for 2025–2026, and given that
  Dmitrijeva (Nat Ecol Evol), Lund (Nat Commun), Diop (Nat Commun), Douglas & Shapiro (Nat Ecol Evol) and Douglas (ISME J)
  define the current ceiling, the atlas plus **one** of candidates C1 (defence-system census), E1 (flux vs pangenome openness)
  or A2 (inter-phylum adjudication) is a credible *Nature Ecology & Evolution* / *Nature Communications* submission. The atlas
  alone most likely is not, because of Sheinman 2021.

### Gaps
- My conclusion that no flagship *Nature*/*Science*/*Cell* HGT paper appeared in 2025–2026 rests on two general searches and
  one targeted Europe PMC journal-restricted query that returned nothing. This is a weak negative and should not be stated as
  fact in the report without a further check.
- I did not read the Groussin et al. 2021 *Cell* full text; my numbers for it come from press coverage and the publisher
  listing, so the "60% of transfers included an ARG" figure (from Smillie 2011 coverage) and the Groussin claims should be
  verified against the primary papers before being quoted.
- I did not establish whether anyone has already published the specific pairing in candidate E1 (recent flux vs pangenome
  openness on the Douglas & Shapiro 668-species set). I found no such paper, but I did not search for it by that exact framing.

---

## Cross-cutting: the two methodological objections that will decide whether any of this publishes

Not a key question in the assignment, but it affects every candidate above, so recorded here with sources.

- **MAG artefacts.** The atlas's MAG-vs-isolate contrast (complete genomes 30.6% vs MAGs 21.3%, project data) runs opposite to
  the naive artefact expectation (MAGs should show *more* spurious cross-genus sharing through mis-binning), which is a useful
  defence. But the user's own Phase 25/27 results (binning loses transfer DNA, 3.3x; recruitment of short contigs raises
  assembled-base coverage from 33.8% to 56.3%) mean the MAG numbers are depressed by *loss*, not inflated by contamination.
  Douglas et al. 2026 handled the same risk by using completeness >75% / contamination <5% and noting explicitly that
  "false positive HGT events would be driven primarily by contaminated, rather than incomplete, genomes" —
  [PMC12815264](https://europepmc.org/article/MED/41378915). Adopting that framing and threshold is the cheapest defence.
- **Direction and indirect transfer.** Sheinman et al. 2021 flag that matches may have reached both lineages independently, for
  example via a shared mobile element, rather than moving directly between them —
  [PMC8270642](https://pmc.ncbi.nlm.nih.gov/articles/PMC8270642/) — and the 2026 GBE paper exists specifically to separate
  direct from indirect ("hub-mediated") transfers — [Europe PMC, PMC13148533](https://europepmc.org/article/MED/41999584).
  Any atlas claim about *who transferred to whom* (candidates C2, D1) must address this; the honest version of those claims is
  about **shared blocks**, not directed donor-recipient events, unless the hub model is fitted.

---

## Candidate summary table

| # | Candidate | Days | Extra data | Novelty risk | Impact |
|---|-----------|------|------------|--------------|--------|
| C1 | Tree-wide recent-mobility census of anti-phage defence systems | 2–4 | DefenseFinder/PADLOC DB (<1 GB) | Low | **High** |
| E1 | Recent transfer flux vs pangenome openness (668 GTDB species) | 1–3 | Douglas & Shapiro supp. tables | Low | **High** |
| A2 | Adjudicate inter-phylum rate: Sheinman 8% vs Mishra <2% | 1–2 | None | Low | **High** |
| B1 | Recent gene flow as a continuous function of ANI, whole tree | 2–3 | skani/fastANI | Low | **High** |
| Q6 | Reframe habitat result as a contact-rate mechanism test | <1 | None | Low | **High** (framing, not a new analysis) |
| C2 | Tree-wide recent mobility of nitrogen fixation (nif) | 0.5–1 | None (KEGG already done) | Low–Mod | High if non-null |
| A3 | Residual outliers = measured "highways of gene sharing" | 1–2 | GTDB trees | Low–Mod | High |
| E2 | Selfish vs adaptive vs by-product, by block composition | 1–2 | None | Low–Mod | Mod–High |
| D1 | CPR/DPANN symbiont–host recent exchange | 1 | None | Low | Mod–High |
| C3 | Metal + antibiotic resistance co-transfer by habitat | 1 | None | Mod | Mod–High |
| A1 | Fit decay-curve form (power law vs exponential vs +hub) | 1–2 | GTDB trees | Mod–High | Mod |
| D2 | Is the bacteria–archaea domain barrier real for recent DNA? | 1 | None | Low | Mod (high artefact risk) |
| C4 | Rhodopsin cassette recent mobility | 0.5 | None | Low | Mod |
| E3 | IS-family recent mobility census | 1–2 | ISEScan/ISfinder | Low | Mod |
| E4 | Fit the match-length-distribution turnover law directly | 1–2 | None | Mod | Mod (narrow audience) |
| C5–C7 | Methanogenesis / sulfur / plastic-PFAS | 1 each | None | Low | **Low** — likely nulls |
