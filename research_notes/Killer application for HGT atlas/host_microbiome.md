# Host-associated microbiome HGT: what is known, what is open, and what a GTDB-scale recent-transfer atlas plus UHGG v3 could answer in days

Scope: literature 2016–2026 (classics where essential), current as of 7 December 2026. Compiled for the
"killer application" decision on the aif/FracMinHash GTDB-scale recent-transfer atlas
(199,923 GTDB R232 species reps, 5 kb windows, all-vs-all; recent transfer = ≥99% identity over ≥1 kb
between genomes of **different genera**, alignment-confirmed).

Verification note: catalogue sizes, file manifests and metadata column distributions in the
"Data availability / feasibility" blocks below were **measured directly** by me from the EBI FTP site
and from `genomes-all_metadata.tsv` (downloaded 7 Dec 2026), not copied from a paper. Numbers taken only
from search snippets are flagged as such.

---

## 1. Industrialization: Groussin et al. 2021 (Cell) — exactly what they did, follow-ups, and whether we can extend it

### Takeaway
Groussin et al. measured **100%-identical DNA blocks ≥500 bp (and a ≥10 kb subset) shared between genomes of
different *species*** across **7,781 cultured isolate genomes** from **48 individuals in 15 populations**, and found an
odds ratio of **1.99** for industrialized lifestyle on HGT frequency. In five years nobody has replicated or
extended this at catalogue scale: the design is small (339 species, 10,104 species pairs), species-level rather
than genus-level, and the primary data sit behind dbGaP controlled access. A ≥20× larger, cross-genus,
public-data replication is the single clearest open opening, and UHGG v3 now carries the country metadata to do it.

### Cited Findings

**What Groussin et al. actually measured** (all extracted from the paper's full text / STAR Methods):
- Design: "we investigate the extent to which the rates and targets of horizontal gene transfer (HGT) vary across
  thousands of bacterial strains from 15 human populations spanning a range of industrialization" — [Groussin et al., Cell 184:2053–2067 (2021), doi:10.1016/j.cell.2021.02.052](https://pubmed.ncbi.nlm.nih.gov/33794144/)
- Genome set: **4,149** gut bacteria newly cultured, isolated and whole-genome sequenced from **37 individuals across 14 populations** (the Global Microbiome Conservancy, GMbC), combined with **3,632** isolate genomes from the BIO-ML collection (Poyet et al. 2019, Boston) for a total of **7,781 isolate genomes from 48 individuals / 15 populations**, spanning **339 species** (251 known + 88 unknown genera) — [Groussin 2021 full text (PDF)](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- Lifestyle categories (4), assigned using **Human Development Index** as the industrialization proxy: **14 urban industrialized** (USA, eastern and southern Finland); **5 rural industrialized** (USA, arctic Finland, Canadian arctic); **6 urban non-industrialized** (Cameroon, Nigeria, Ghana); **23 rural non-industrialized** (Cameroon, Tanzania, Ghana) — [Groussin 2021 full text](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- **HGT definition**: "we focus on transfers occurring between bacterial **species**, ignoring within-species gene recombination events… We used Blast (blastn, v2.6.0) to systematically detect blocks of DNA that are shared by two genomes of different bacterial species. We retained blast hits with **100% similarity** and that are **larger than 500 bp**." A ≥10 kb subset was used for the recency-sensitive analyses — [Groussin 2021 STAR Methods](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- **Counting rule** (inherited from Smillie et al. 2011): HGT count = "the number of between-species genome pairs that share at least one HGT"; HGT frequency = that count divided by the total number of between-species genome pairs — [Groussin 2021 STAR Methods](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- **Dating**: assuming ~1 SNP/genome/year, ≥500 bp blocks at >99% identity correspond to transfers 0–10,000 years ago; 100%-identical ≥10 kb blocks correspond to transfers **0–100 years ago** ("the most recent two or three human generations") — [Groussin 2021 STAR Methods](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- **Headline effect size**: generalized linear mixed-effects model with likelihood-ratio test, n(species pairs) = **10,104**; **OR for industrialized lifestyle = 1.99 (95% CI 1.96–2.03), LRT χ² = 6629.4, p < 2.2 × 10⁻³⁰⁸** — [Groussin 2021 full text](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- **Covariates in the same model**: OR for low-abundance species = **0.40 (95% CI 0.39–0.43)**, LRT χ² = 3225.4, p < 2.2 × 10⁻³⁰⁸; OR for Gram-negative bacteria = **9.2 (95% CI 6.6–12.8)**, LRT χ² = 166.3, p = 4.7 × 10⁻³⁸ — [Groussin 2021 full text](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- **Taxon-level baselines**: average 10 kb+ HGT frequencies of 2.2% (*B. vulgatus*), 2.3% (*B. ovatus*), 0.85% (*B. fragilis*), 0.04% (*B. longum*), 0.06% (*A. muciniphila*); 500 bp+ frequencies 8.6%, 10.1%, 6.0%, 0.81%, 1.64% respectively — [Groussin 2021 full text](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- **Functional classes compared across lifestyles**: antibiotic resistance genes (ARGs), CAZymes, virulence genes, plus mobile-system genes (phage, plasmid, transposon). Press framing: industrialized microbes showed "especially high rates of exchange for genes whose role is to facilitate gene transfer… also higher exchange rates for genes involved in virulence" — [MIT News, 31 Mar 2021](https://news.mit.edu/2021/microbiome-industrialized-gene-transfer-0331)
- **A diet/antibiotic sub-finding worth noting**: "the Datoga, Tanzanian pastoralists who primarily raise cattle and consume high levels of meat and dairy products from their animals, had the highest levels of ARG transfers… they frequently administer antibiotics to their herds" — [Groussin 2021 full text](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- **Contamination control used**: HGTs were discarded if they involved contigs with both SPAdes k-mer coverage <3 and relative read coverage <0.2 vs. the genome average in either genome; co-culture plate/antibiotic artifacts were tested and not found — [Groussin 2021 STAR Methods](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- **Data availability (a hard constraint on replication)**: "Generated data (raw reads and genome assemblies for GMbC isolates and shotgun metagenomic data for GMbC individuals) are available online on the **dbGaP server (Study ID: 38715; Accession: phs002235.v1.p1)**. Metagenomes and isolate genomes of USA individuals from the Boston area are available on the NCBI (**BioProject PRJNA544527**)." Strains are "available upon request to the Lead Contact" — [Groussin 2021 STAR Methods](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- GMbC self-reported current scale: "70+ human populations sampled across 20+ countries", "10,000+ biobanked bacterial strains, representing 500+ species", "40,000+ bacterial genomes from isolate and metagenomic sequencing data"; the site lists **no public download portal and no ENA/NCBI accessions** — [microbiomeconservancy.org](https://www.microbiomeconservancy.org/)

**Follow-ups and adjacent results 2021–2026 (the novelty-risk landscape):**
- **No direct replication or critique of the Groussin industrialization effect was found.** A Europe PMC citation search restricted to papers citing PMID 33794144 with HGT/transfer/industrialization terms in the title returned 44 records, overwhelmingly AMR/environmental; none attempts replication — [Europe PMC citation search, CITES:33794144_MED](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=CITES:33794144_MED)
- The closest thing to a replication is an **abundance-only, metagenome-level proxy study in China**: 1,382 public gut metagenomes (415 individuals from high-income eastern regions, 967 from low/middle-income western regions), 638,097 non-redundant MGEs; MGE abundance significantly higher in the eastern (higher-income) population and positively correlated with regional GDP per capita and with ARG abundance — [Tian & Zhang, Front Microbiol (2025), PMC12146312](https://pmc.ncbi.nlm.nih.gov/articles/PMC12146312). This measures MGE *abundance*, not transfer events, and is a single country.
- **The major scale-competitor for "where HGT happens" is not an industrialization paper**: Dmitrijeva et al. built pangenomes for **8,790 species from 78,315 high-quality single-isolate genomes**, ran RANGER-DTL tree reconciliation, and obtained **2.4 million well-supported transfer events** involving 8,756 species and 1.7 million species pairs. They report that "host-associated **specialist** species are most likely to exchange genes with other host-associated specialist species", and that co-occurring, interacting and high-abundance species exchange more — [Dmitrijeva et al., Nat Ecol Evol 8:986–998 (2024), PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817)
- Crucially, that paper notes that **gene pairs at ≥99% nucleotide identity — the "recent transfer" regime our atlas works in — made up only 3.1% of their detected events**, and that previous large-scale trend studies have all focused on that ≥99% regime — [Dmitrijeva et al. 2024, PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817)
- **Selection targets do differ by industrialization** (a strong, very recent precedent that the biology is real and publishable in Nature): a new selection-scan statistic (iLDS) applied to ~30 prevalent commensal species across **24 human populations** found **>300 selective sweeps**, enrichment at carbohydrate-metabolism loci, and that "the targets of selection differ significantly between industrialized populations and non-industrialized populations" — [Wolff & Garud, Nature (2026), PMC12916291](https://pmc.ncbi.nlm.nih.gov/articles/PMC12916291)
- Lifestyle also shapes HGT at the individual level: in 676 longitudinal faecal samples from 338 Lifelines-DEEP individuals ~4 years apart, 5,644 high-confidence HGT events across 116 species; "an individual's mobile gene pool remains highly personalized and stable over time", and proton-pump-inhibitor use was linked to increased transfer of multidrug-transporter genes — [Peng et al., Nat Commun (2025), PMC12749903](https://pmc.ncbi.nlm.nih.gov/articles/PMC12749903)

### Data availability / feasibility (measured directly, 7 Dec 2026)
- **MGnify human-gut v3.0 = UHGG v3** exists and is live: `https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v3.0/` (directory timestamp 2026-12-01; files dated 2026-09-30 / README 2026-10-21). README: "A total of **286,621** prokaryotic genomes from the human gut microbiome were clustered into **6,461** species-level clusters… Genomes from **2,327 studies**" — [README_v3.0.txt](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v3.0/README_v3.0.txt); browse page [human-gut-v3-0](https://www.ebi.ac.uk/metagenomics/genome-catalogues/human-gut-v3-0)
- `genomes-all_metadata.tsv` (109 MB, 286,621 rows) columns: Genome, Genome_type, Length, N_contigs, N50, GC_content, Completeness, Contamination, rRNA_5S/16S/23S, tRNAs, Genome_accession, Species_rep, Lineage, Sample_accession, Study_accession, **Country**, **Continent**, FTP_download — measured from [the file itself](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v3.0/genomes-all_metadata.tsv)
- **Genome_type: 276,463 MAG / 10,158 Isolate** (confirms the project brief exactly).
- **Country coverage (all genomes, top 12)**: China 48,484; Tanzania 44,024; US 38,687; Denmark 17,718; Israel 16,209; UK 12,067; Spain 11,149; Sweden 11,081; Italy 7,598; Germany 7,198; Netherlands 6,812; **Fiji 6,439**. 104 distinct country strings. Continents: Asia 91,617; Europe 88,637; **Africa 48,383**; North America 42,842; Oceania 7,404; not provided 5,752; South America 1,986.
- **Country coverage of the 10,158 ISOLATES**: China 2,128; not provided 1,857; US 1,267; UK 792; **United Republic of Tanzania 276**; France 272; Brazil 230; Israel 223; Netherlands 215; Canada 176; **Bangladesh 173**; Denmark 162; India 155; Australia 141; Norway 125; **Mozambique 115**; Sweden 107; **Kenya 102**; Italy 101; Russia 98; Japan 85; Mexico 69; Germany 67; South Korea 67; **Haiti 65**; Argentina 60; Finland 58; **Peru 56; Guatemala 51; Gambia 50; Mali 46; Zambia 42; Venezuela 41; Guinea-Bissau 35**. By continent: Asia 3,061; Europe 2,190; not provided 1,831; North America 1,685; **Africa 725**; South America 521; Oceania 145.
- The 10,158 isolates span only **896 of the 6,461 species reps**; 896 of the 6,461 species representatives are themselves isolates.
- Per-species annotations already shipped with v3.0 include `_amrfinderplus.tsv`, `_cazy_summary.tsv`, `_mobilome.gff` (viral sequence + mobile elements), `_defense_finder.gff` (anti-phage/anti-defence), `_pathofact2_combined_report.tsv` (pathogenicity), `_antismash.gff`/`_sanntis.gff` (BGCs), plus pan-genomes and `bac120_fasttree.nwk` — [README_v3.0.txt](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v3.0/README_v3.0.txt). **This removes essentially all annotation work from a cargo analysis.**
- An alternative/complementary catalogue: HRGM2, reported as **155,211 non-redundant near-complete genomes from 4,824 species across 41 countries**, including isolate genomes, Nature Microbiology Jan 2026 — [PubMed 41345261](https://pubmed.ncbi.nlm.nih.gov/41345261/) (I did not open the full text; numbers from the search result).

### Inferences
- **The replication-and-extension gap is real and large.** Groussin's n is 7,781 isolate genomes / 339 species / 10,104 species pairs. Our atlas is 199,923 genomes spanning all of GTDB; a UHGG-v3-restricted analysis would be 286,621 genomes / 6,461 species. Even the isolate-only subset (10,158 genomes, 896 species) is **1.3× Groussin's genome count with far broader country coverage** (104 countries vs. 15 populations), and it is fully public (ENA/NCBI), whereas GMbC is dbGaP-controlled.
- **Our criterion is strictly more conservative than theirs in two ways and looser in one.** Theirs: 100% identity, ≥500 bp, **different species**. Ours: ≥99% identity, ≥1 kb, **different genera**. Cross-genus removes the biggest confound in their design (closely related species pairs, which they had to model with GLMEs); ≥1 kb is a longer minimum; ≥99% rather than 100% is looser but, by their own molecular-clock argument, still inside the 0–10,000-year window and well inside the "recent" regime that all prior large-scale trend studies use.
- **The strongest framing is not "we replicate Groussin" but "we test whether the industrialization effect survives the controls Groussin could not apply."** Their effect could in principle be driven by (a) species-abundance differences (they controlled for this and it was itself strong: OR 0.40 for low abundance), (b) differential sampling depth per individual, or (c) culturing bias — industrialized stool is easier to culture and yields different species. With 286,621 genomes and country metadata we can stratify by species, by study, and by isolate-vs-MAG, and add the orthogonal check that Groussin could not: does the effect hold when transfers are restricted to **cross-genus** pairs, where the "closely related species" explanation is removed?
- **Tanzania (44,024 MAGs) + Fiji (6,439 MAGs) vs. Denmark/Sweden/Netherlands/US in the same catalogue is a ready-made natural experiment** on non-industrialized vs. industrialized at ~5–10× Groussin's genome count per arm — but entirely in MAGs, which is exactly the inference mode our own work shows is inflated. This is the crux of the design problem (see §7, §8).
- **Our established "cargo is the same everywhere" result is a direct, testable contradiction of Groussin's functional claim** ("the functions of HGTs are related to the level of host industrialization"). If, at 25× the scale and with the annotations already in UHGG v3, the transferred gene content is invariant across lifestyle while the *rate* differs, that is a clean, quotable correction to a Cell paper and reinforces the contact-rate thesis. This is probably the highest-value single result available.

### Gaps
- **The exact fold-change for each lifestyle pair in Groussin's Figure 4C (observed/expected HGT ratios) is in a figure, not in the extracted text.** I recovered the GLME odds ratio (1.99) and the p-values but not the per-pair ratios; a reader of the figure would be needed.
- The paper's precise ARG/CAZyme/virulence frequency differences by lifestyle (Figure S6, two-proportion tests) are also figure-bound; the text confirms they were tested and that the Datoga had the highest ARG transfer, but no effect sizes were extractable.
- **Whether GMbC genomes are obtainable without dbGaP approval is unresolved.** The GMbC website lists no portal or accessions; some GMbC-derived genomes may have entered UHGG via other routes (UHGG v3 has 276 Tanzanian isolates) but I could not confirm provenance. Budget time for a dbGaP data-access request if GMbC-matched comparison is wanted.
- I found no critique, correspondence, or failed-replication letter responding to Groussin 2021. Absence of a found critique is weak evidence of absence; a Web of Science / Google Scholar "cited by" sweep of correspondence items would firm this up.

---

## 2. Brito et al. 2016 (Nature), "Mobile genes… structured from global to individual scales" — what remains open

### Takeaway
Brito 2016 established that the *mobile* gene pool is structured differently from the taxonomic community and
varies between neighbouring villages; the lab's own follow-ups then showed transmission is strongest within
households, that HGT is detectable within an individual over weeks, and that function predicts the HGT network.
What remains open is the thing our atlas is built for: a **global, genome-resolved, cross-genus map of recent
transfer with habitat and host metadata**, and whether the village/household structure of the mobile gene pool is
a transmission signal or a shared-exposure signal.

### Cited Findings
- Brito et al. compared mobile genes in **81 North American HMP gut samples** against **172 Fijian samples** (Fiji Community Microbiome Project), using single-cell genomics plus metagenomics, and found that mobile gene pools of **neighbouring Fijian villages differed even though overall microbiome composition was similar**; diet-related enzyme genes spread within groups eating those foods — Brito et al., Nature 535:435–439 (2016), doi:10.1038/nature18927, [PMC4983458](https://pmc.ncbi.nlm.nih.gov/articles/PMC4983458); [MIT News, 14 Jul 2016](https://news.mit.edu/2016/microbiome-mobile-genes-0714)
- Follow-up in the same Fijian cohort (n = 287): "a weak signal of transmission… across many organisms that, in aggregate, reveals strong transmission patterns, **most notably within households and between spouses**"; women harbour strains more closely related to their familial/social contacts than men; "**transmission patterns of oral-associated and gut-associated microbiota need not be the same**"; authors explicitly could not determine directionality or directness — [Brito et al., Nat Microbiol 4:964–971 (2019), PMC7450247](https://pmc.ncbi.nlm.nih.gov/articles/PMC7450247)
- Brito's own review states the field's core problem plainly: "there is a surprising **disconnect between what we know from laboratory experiments and what we know from natural environments**, such as the human gut microbiome… we are beginning to recognize the full extent of HGT possible within a microbiome and the **punctuated dynamics of HGT**, specifically in response to external stimuli" — [Brito, Nat Rev Microbiol 19:442–453 (2021), doi:10.1038/s41579-021-00534-7](https://doi.org/10.1038/s41579-021-00534-7)
- Machine learning on a curated bacterial genome set showed **functional content predicts the recent-HGT network with AUROC 0.983, rising to 0.990 for ARG transfers**, and that "high-probability not-yet detected ARG transfer events are **almost exclusive to human-associated bacteria**" — [Zhou, Beltrán & Brito, Sci Adv 7:eabj5056 (2021), PMC8535800](https://pmc.ncbi.nlm.nih.gov/articles/PMC8535800)
- Hi-C linking of MGEs to hosts in vivo: two healthy individuals vs. seven neutropenic HSCT patients on multiple antibiotic courses; "**distinct networks of HGT across individuals**", AR and mobile genes associated with **more diverse taxa in the neutropenic patients**, and "HGT occurs frequently over a several-week period in both cohorts" — [Kent, Vill, Shi, Satlin & Brito, Nat Commun 11:4379 (2020), PMC7463002](https://pmc.ncbi.nlm.nih.gov/articles/PMC7463002)
- Spatial imaging now shows MGE clustering in human oral biofilms: "distinct clusters of AMR plasmids and prophage, coinciding with densely packed regions of host bacteria… **MGE clusters resulting from horizontal gene transfer hotspots** or expansion of MGE-carrying strains" — [Grodner et al., Nat Microbiol (2024), PMC11371653](https://pmc.ncbi.nlm.nih.gov/articles/PMC11371653)
- UHGG v3 still contains the Fijian cohort: **6,439 genomes from Fiji** (measured from `genomes-all_metadata.tsv`), so the 2016 comparison can literally be redone at genome resolution with the original population in it.

### Inferences
- Brito 2016's central observation — the mobile gene pool is structured at a *finer* spatial scale than the taxonomic community — has never been tested genome-by-genome at global scale. Our atlas is exactly a global, genome-resolved version of that object; the natural headline is "the Brito structure, at 200,000 genomes".
- Brito 2019's finding that **oral and gut transmission patterns differ** pairs directly with our habitat-stratified atlas: if cross-genus exchange rates differ between oral and gut isolates after removing pathogens, that is an independent, genome-based confirmation of a transmission-mode difference seen only in strain-sharing data so far.
- Zhou/Brito 2021's "not-yet-detected ARG transfers are almost exclusive to human-associated bacteria" is a *prediction*; our atlas is an observation at the scale needed to test it. Low novelty risk because they predicted rather than observed.

### Gaps
- I did not read the Brito 2016 full text (only the PMC abstract record, Nature news and MIT News); the exact mobile-gene identity threshold, the number of mobile genes catalogued, and the per-village effect sizes are therefore not quoted here and should be checked in [PMC4983458](https://pmc.ncbi.nlm.nih.gov/articles/PMC4983458) before any claim about replicating their numbers.
- Whether the Fijian isolate genomes (as opposed to MAGs) from that project are in public archives was not established.

---

## 3. Antibiotic exposure and cross-genus exchange

### Takeaway
There is strong population-level evidence that **per-capita antibiotic usage correlates with ARG abundance and
with HGT-connected ARG networks across countries**, and good small-cohort evidence that antibiotic/eradication
treatment enriches the mobilome — but **no study has shown that antibiotic exposure raises the rate of
cross-genus DNA exchange measured from genomes**. That is an open, well-posed question, and the country-level
antibiotic-consumption data to test it ecologically are public.

### Cited Findings
- Largest population-level evidence: survey of ARGs in **8,972 metagenomes**, focusing on **3,096 gut microbiomes from healthy individuals not taking antibiotics**, found "**highly significant correlations between both the total ARG abundance and diversity and per capita antibiotic usage rates across ten countries spanning three continents**" (China a notable outlier); using **154,723 human-associated MAGs** to link ARGs to taxa and detect HGT, the correlations were "**driven by multi-species mobile ARGs shared between pathogens and commensals, within a highly connected central component of the network of MAGs and ARGs**"; ARG profiles cluster into two "resistotypes" — [Lee et al., Nat Commun 14:1191 (2023), PMC9981903](https://pmc.ncbi.nlm.nih.gov/articles/PMC9981903)
- Treatment-level evidence (small): 12 *H. pylori*-positive participants, pre/post eradication faecal metagenomes; eradication "significantly increased the relative abundance and diversity of **resistome and mobilome**", enriched ARGs for antibiotics *not* administered via co-location with other ARGs/MGEs, with *Escherichia* and *Klebsiella* as primary hosts — [Jiang et al., BMC Microbiol (2025), PMC11853306](https://pmc.ncbi.nlm.nih.gov/articles/PMC11853306)
- Neonatal cohort: 34 very-low-birth-weight preterm infants, 92 longitudinal faecal samples, >300 MAGs plus ~90 isolate genomes by targeted culturomics; probiotic supplementation reduced ARG prevalence and MDR pathogen load, but "persistent MDR pathogens like *Enterococcus*, with **high HGT potential**" remained; ex vivo HGT capacity measured in neonatal gut models — [Kiu et al., Nat Commun (2025), PMC12354744](https://pmc.ncbi.nlm.nih.gov/articles/PMC12354744)
- In vivo HGT during antibiotic exposure: in seven neutropenic HSCT patients receiving multiple antibiotic courses vs. two healthy controls, Hi-C showed AR and mobile genes "associated with **more diverse taxa within the neutropenic patients**" — [Kent et al., Nat Commun (2020), PMC7463002](https://pmc.ncbi.nlm.nih.gov/articles/PMC7463002)
- Drug exposure other than antibiotics also tracks transfer: proton-pump-inhibitor usage linked to increased transfer of multidrug-transporter genes in 338 longitudinal individuals — [Peng et al., Nat Commun (2025), PMC12749903](https://pmc.ncbi.nlm.nih.gov/articles/PMC12749903)
- Negative control from an intervention trial: in **381 stool metagenomes from a placebo-controlled FMT trial in obese adolescents**, both WAAFLE and assembly/gene-clustering methods "found **no difference** between the level of putative HGT events in the gut microbiomes of FMT and placebo recipients, post-intervention", though engraftment-dependent transferred genes were retained at 12 and 26 weeks — [Behling et al., Microbiome 12:28 (2024), PMC10860221](https://pmc.ncbi.nlm.nih.gov/articles/PMC10860221)
- A Europe PMC search for longitudinal/cohort antibiotic + gut + HGT studies with HGT in the title returned **exactly 1 hit** for 2022–2026 (the *H. pylori* study above), indicating how thin the direct evidence base is — [Europe PMC search](https://www.ebi.ac.uk/europepmc/webservices/rest/search)

### Inferences
- The clean, days-scale version of this question with our atlas is **ecological, not longitudinal**: take UHGG v3 genomes grouped by country, join per-capita antibiotic consumption (e.g. IQVIA/ResistanceMap or the OECD/ECDC series used by Lee et al.), and ask whether **cross-genus recent-transfer rate per genome pair** — not ARG abundance — correlates with national antibiotic consumption. Lee et al. did the ARG-abundance version; the transfer-rate version is open.
- The FMT null result is important for calibration: it says that bulk HGT rates are **not** easily moved by a one-off community perturbation, which strengthens the interpretation that lifestyle/industrialization effects are chronic contact-rate effects rather than acute perturbation effects. It also lowers the risk that our industrialization signal is an artifact of recent antibiotic exposure in a few donors.
- Antibiotic exposure is partly **collinear with industrialization**, so it is a competing explanation for the Groussin effect rather than an independent axis. Our atlas can partially separate them because national antibiotic consumption and HDI are not perfectly correlated (China is the known outlier in Lee et al.).

### Gaps
- No study found that measures **cross-genus** transfer rate (as opposed to ARG abundance or MGE abundance) before and after antibiotics in humans. This is the gap, but it needs longitudinal isolate collections that mostly do not exist publicly.
- I did not verify whether per-country antibiotic-consumption series are redistributable; Lee et al. used them, so a citation-and-join route exists, but licence terms were not checked.
- The 2024 Frontiers IBD antibiotic/resistome study surfaced in web search was not opened; its effect sizes are not quoted here.

---

## 4. Transmission between people: individuals, households, mother–infant, hospitals

### Takeaway
The transmission field has been measured at **strain** resolution at very large scale (Valles-Colomer 2023, 9,715
metagenomes, >10 million strain-sharing instances) but **gene-transfer** between people has only been measured in
small cohorts. The open question — *does more contact between hosts produce more cross-genus gene exchange, or
only more strain sharing?* — is exactly the "contact rate, not cargo" thesis, and is the most conceptually
attractive application. Its weakness is that host-pair metadata (household, mother–infant) is not in UHGG v3.

### Cited Findings
- Scale and effect sizes of strain transmission: **9,715 metagenomes**, "extensive bacterial strain sharing across individuals (**more than 10 million instances**)"; **mother-to-infant gut transmission ~50% strain-sharing rate** among shared species during infancy, detectable at older ages; oral transmission "**largely horizontal** and enhanced by the duration of cohabitation"; cohabiting individuals showed **12% (gut) and 32% (oral) median strain-sharing rates**; "time since cohabitation affected strain sharing more than age or genetics did"; strain sharing recapitulated host population structure better than species-level profiles — [Valles-Colomer et al., Nature 614:125–135 (2023), PMC9892008](https://pmc.ncbi.nlm.nih.gov/articles/PMC9892008)
- Mother-to-infant gene transfer **without** strain transfer: in a cohort of 70 mother–infant pairs, "hundreds of mother-to-infant **gene** transmission events occurred in the absence of maternal carrier strains in the infant gut" — [Maqsood/Vatanen et al., Cell 185:4921–4936 (2022), PMC9869402](https://pmc.ncbi.nlm.nih.gov/articles/PMC9869402)
- The intergenerational strain transmission rate Groussin used for their generational simulation (16%) comes from Ferretti et al. 2018, which they cite explicitly — [Groussin 2021 STAR Methods](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- Household/spouse structure of the mobile gene pool specifically: Brito 2019 found the strongest transmission signal "within households and between spouses" in a 287-person Fijian cohort — [Brito et al., Nat Microbiol (2019), PMC7450247](https://pmc.ncbi.nlm.nih.gov/articles/PMC7450247)
- The conceptual frame for why this matters clinically: "**the social microbiome** — the microbial metacommunity of a social network of hosts… The social transmission of mutualists and commensals may play a significant, under-appreciated role in the social determinants of health" — [Sarkar et al., Cell 187:17–43 (2024), PMC10958648](https://pmc.ncbi.nlm.nih.gov/articles/PMC10958648) (review; Brito and Valles-Colomer are co-authors)
- Hospital setting: HGT networks differ per individual and ARG/MGE association broadens in neutropenic transplant patients on antibiotics — [Kent et al. (2020), PMC7463002](https://pmc.ncbi.nlm.nih.gov/articles/PMC7463002); VRE *E. faecium* is "primarily hospital-associated" but also present in community, food chain, livestock and wastewater, with "significant gaps… in understanding the molecular mechanisms behind VREfm's unique adaptation to clinical environments" — [Gouliouris-style review, J Glob Antimicrob Resist (2025), PMID 39880121](https://pubmed.ncbi.nlm.nih.gov/39880121/)

### Inferences
- **UHGG v3's metadata stops at Country/Continent/Study/Sample.** There are no household, family or mother–infant identifiers in `genomes-all_metadata.tsv` (verified). A within-household design therefore requires per-study metadata from ENA BioSamples or the original papers — days of metadata wrangling for the big cohorts (Valles-Colomer's component studies, the Fijian cohort, TwinsUK, LifeLines-DEEP), not an afternoon.
- A **cheap surrogate that is already in the data** is `Sample_accession` and `Study_accession`: genomes from the *same sample* and from the *same study* share a host and a cohort. "Within-sample vs. between-sample vs. between-study vs. between-country" is a four-level contact-proximity ladder available in one `groupby`. If cross-genus transfer rate declines monotonically down that ladder, that is Brito's "global to individual scales" result reproduced at genome resolution with no external metadata at all. **But within-sample comparisons are precisely where co-assembly/co-binning artifacts live** (see §7), so this must be done in isolates or with a strict MAG filter.
- The 2022 Cell result (gene transfer from mother to infant **without** the carrier strain) is the strongest argument that gene-level and strain-level transmission are genuinely different observables, which is the premise our atlas needs to be interesting beyond Valles-Colomer.

### Gaps
- No published study measures **cross-genus gene exchange as a function of cohabitation duration** — the obvious genomic counterpart to Valles-Colomer's strain result. This is a clear open question but needs paired-host metadata we do not have in hand.
- I did not find a 2024–2026 Nature/Cell paper on household-level *mobile gene* sharing; the closest remains Brito 2019 and a 2019 preprint reporting that "mobile genes weakly shared between spouses" (surfaced in web search; preprint not opened, so not quotable).

---

## 5. Animals, livestock, pets and the human–animal interface

### Takeaway
MGnify already hosts **eight non-human host-associated catalogues** with the same metadata schema as UHGG, totalling
~140,000 genomes (mouse gut alone is 112,951). But none of them, and no published study I found, measures
**cross-genus recent transfer between human and animal gut genomes at catalogue scale**. The One Health literature
is almost entirely about ARG abundance and plasmid-mediated resistance, not about genome-wide transfer rates.
This is the most under-occupied space of all the candidates.

### Cited Findings (catalogue sizes measured directly from EBI FTP READMEs, 7 Dec 2026)
- `https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/` lists: barley-rhizosphere, **chicken-gut**, **cow-rumen**, **honeybee-gut**, human-gut, **human-oral**, human-skin(-eukaryotes), human-vaginal, maize-rhizosphere, marine(-eukaryotes), marine-sediment, **mouse-gut**, **non-model-fish-gut**, **pig-gut**, **sheep-rumen**, soil, tomato-rhizosphere, **zebrafish-fecal** — [MGnify genomes FTP](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/)
- **mouse-gut v1.0**: "A total of **112,951** prokaryotic genomes from the mouse gut microbiome were clustered into **2,847** species representatives" (102 studies) — [README](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/mouse-gut/v1.0/)
- **chicken-gut v1.0.1**: **13,386** genomes / **1,322** species reps (4 studies). **cow-rumen v1.0.1**: **5,578** / **2,729** (2 studies). **pig-gut v1.0**: **3,972** / **1,376** (19 studies). **sheep-rumen v1.0**: **2,904** / **2,172** (7 studies). **honeybee-gut v1.0.1**: **627** / **154** (45 studies). **non-model-fish-gut v2.0**: **254** / **178**, and uniquely carries a **`Host_species`** metadata column — [MGnify READMEs](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/)
- Comparison habitats in the same schema: **marine v3.0** 215,647 genomes / 24,524 species (1,971 studies); **soil v1.0** 20,908 / 19,472 — [MGnify READMEs](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/)
- The One Health literature is ARG-centric, not transfer-rate-centric. Representative: 592 samples of human faeces, food and environment in Dengfeng, Henan; 40 ARG types / 743 subtypes; food and environmental samples carried significantly higher ARG loads than human faeces; "HGT mediated by plasmids and phages" implicated; dietary habits and occupational exposure affected ARG abundance — [Feng et al., Microbiome (2025), PMC11705761](https://pmc.ncbi.nlm.nih.gov/articles/PMC11705761)
- Wild-animal reservoir work at genome-catalogue scale exists but again counts genes, not transfers: **12,255 gut-derived bacterial genomes from wild rodents**, 8,119 ARGs and 7,626 virulence-factor genes identified, "strong correlation between the presence of MGEs, ARGs, and VFGs" — [NPJ Biofilms Microbiomes (2025), PMC12159178](https://pmc.ncbi.nlm.nih.gov/articles/PMC12159178)
- Livestock exposure changes wildlife resistomes: grazing significantly altered plateau pika gut microbiota and ARGs across three grazing-intensity areas — [Integr Zool (2024), PMID 37828802](https://pubmed.ncbi.nlm.nih.gov/37828802/)
- Pets: a 2024 ISME J companion-animal catalogue reported 184 species-level genome bins found only in companion animals and 198 shared across all three hosts; a 2024 Japanese human–dog cohabitation study concluded microbes transfer between humans and dogs but community structure was unchanged after 3 months — [PubMed 39394961](https://pubmed.ncbi.nlm.nih.gov/39394961/); [Front Vet Sci (2024), PMC11491291](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11491291/). Both are species/amplicon-level, not transfer-level.
- Groussin's own dataset contains an unexploited animal-contact signal: the Datoga pastoralists, who dose their cattle with antibiotics, had the highest ARG transfer levels of any population — [Groussin 2021 full text](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)

### Inferences
- The attractive, fast design is: **human-gut vs. chicken-gut vs. pig-gut vs. cow-rumen vs. sheep-rumen vs. mouse-gut vs. honeybee-gut vs. marine vs. soil**, all from MGnify in the same format and schema, asking for each pair of habitats what fraction of cross-genus recent transfers cross the habitat boundary. Our atlas already contains all GTDB reps; these catalogues add the habitat labels for the half of GTDB that currently lacks them, plus genomes GTDB does not have.
- Honeybee-gut (627 genomes, 154 species, very low diversity, strong host specificity) is a useful **negative/positive control**: a highly host-restricted, low-diversity gut. If recent cross-genus exchange is a contact-rate phenomenon, honeybee gut should be high per-species-pair but confined.
- Mouse gut (112,951 genomes) is the best-powered **non-human** host-associated set and is almost entirely laboratory animals — i.e. an "engineered/industrialized" animal habitat. A human-industrialized ↔ laboratory-mouse comparison tests the "industrialization raises contact rate" thesis in a completely different host, which no one has done.
- Caveat: the animal catalogues are small in study count (chicken-gut 4 studies; cow-rumen 2), so country/husbandry metadata will be thin and confounded with study.

### Gaps
- MGnify animal catalogues carry Country/Continent but, except for non-model-fish-gut, **no host-species or husbandry (intensive vs. extensive, antibiotic-use) metadata**. Linking farm practice to transfer rate would require per-BioSample curation.
- I found **no** published measurement of genome-resolved cross-genus transfer rates between human and livestock gut catalogues. This is either a genuine gap or a search miss; one more targeted search ("human–livestock shared mobilome genomes 2025") would be worth running before claiming priority.
- Chicken-gut's `genomes-all_metadata.tsv` header did not return in my byte-range request (file format differs); its column set should be re-checked before planning.

---

## 6. Other body sites, especially the oral microbiome

### Takeaway
The oral cavity is universally described as an HGT hotspot (dense biofilms on non-shedding mineralized surfaces,
natural competence in streptococci), and transmission there is **horizontal and cohabitation-driven** rather than
vertical — the opposite of the gut. But **the public oral genome catalogue is tiny (1,225 genomes)**, so an
oral-vs-gut comparison must be run on GTDB isolates with BioSample body-site labels, not on MGnify. WAAFLE has
already profiled inter-genus LGT across body sites from metagenomes, which is the main novelty risk here.

### Cited Findings
- **Novelty risk, stated plainly**: WAAFLE was applied to "**>2,000 human metagenomes from diverse body sites**" and identified "**>100,000 high-confidence previously uncharacterized LGT (~2 per microbial genome-equivalent)**"; these were enriched for mobile elements and restriction-modification functions; "**LGT frequency was influenced by biogeography**, phylogenetic similarity of involved pairs (for example, *Fusobacterium periodonticum* and *F. nucleatum*) and donor abundance. These forces manifest as networks in which **hub taxa donate unequally** with phylogenetic neighbours." The tool "prioritizes specificity while maintaining high sensitivity for **intergenus LGT**" — [Hsu et al., Nat Microbiol (2025), doi:10.1038/s41564-024-01881-w](https://pubmed.ncbi.nlm.nih.gov/39747694/)
- Oral vs. gut transmission mode differs: oral transmission is "largely horizontal and… enhanced by the duration of cohabitation", with a **32% median strain-sharing rate among cohabitants** vs. 12% for gut — [Valles-Colomer et al., Nature (2023), PMC9892008](https://pmc.ncbi.nlm.nih.gov/articles/PMC9892008)
- Brito 2019 independently: "transmission patterns of oral-associated and gut-associated microbiota need not be the same" — [PMC7450247](https://pmc.ncbi.nlm.nih.gov/articles/PMC7450247)
- Oral MGE spatial structure confirmed by imaging: AMR plasmid and prophage clusters coincide with densely packed host-bacteria regions in human oral biofilms, consistent with "horizontal gene transfer hotspots" — [Grodner et al., Nat Microbiol (2024), PMC11371653](https://pmc.ncbi.nlm.nih.gov/articles/PMC11371653)
- Oral resistome develops with age and mobilisation increases: 221 twin children, 530 oral metagenomes at three time points over the first decade, 309 ARGs clustering significantly by age; "**potential mobilisation of ARGs increases with age** as the AMR associated mobile genetic element, Tn916 transposase was co-located with more species and ARGs in older children" — [Nat Commun 14:1291 (2023), PMC9998430](https://pmc.ncbi.nlm.nih.gov/articles/PMC9998430)
- A 2025 *J Bacteriol* review on conjugative elements in the oral microbiome concludes that fundamental aspects of the mobile elements driving oral transfer "remain poorly understood" — [PMC12288475](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12288475/)
- Oral streptococci specifically: genomic analysis of conjugative and chromosomally integrated MGEs — [Appl Environ Microbiol (2024), PMC11497809](https://pmc.ncbi.nlm.nih.gov/articles/PMC11497809); natural competence in *Fusobacterium nucleatum* is type-IV-pili-facilitated — [Anaerobe (2023), PMID 37451427](https://pubmed.ncbi.nlm.nih.gov/37451427/)
- **Catalogue sizes (measured)**: human-oral v1.0.1 = **1,225 genomes / 452 species reps (14 studies)**; human-skin v1.0 = **4,611 / 579**; human-vaginal v1.0 = **618 / 280** — [MGnify READMEs](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/)

### Inferences
- **The oral catalogue is 235× smaller than the gut catalogue.** Any oral-vs-gut comparison at genome scale must come from GTDB isolate genomes with BioSample `isolation_source`/`host_body_site` labels — which the project already has for ~half of GTDB. This is the right route and is already in hand.
- WAAFLE is the real novelty risk for "HGT varies across body sites". Our differentiators are: (i) **isolates, not metagenomes** — WAAFLE's input is assembled metagenomes, exactly the inference mode our own work shows is inflated by co-occurring organisms; (ii) **alignment-confirmed ≥99%/≥1 kb recent** transfer, vs. WAAFLE's homology-based inter-genus calls that include historical events; (iii) GTDB-wide rather than human-only. A head-to-head where our isolate-based estimate is much lower than WAAFLE's "~2 LGT per genome-equivalent" would itself be a publishable methodological point.
- The oral-vs-gut contrast is the **cleanest within-human test of contact-rate**: same host, same person, radically different physical architecture (dense surface biofilm vs. fluid lumen) and radically different transmission mode (horizontal/cohabitation vs. vertical/maternal). If exchange rate tracks the former and cargo is identical, that is a tight, mechanistic story.

### Gaps
- I did not find a genome-resolved, isolate-based comparison of recent cross-genus transfer rates between oral and gut bacteria. Searches returned reviews, single-taxon studies and tool papers only — a plausible genuine gap.
- WAAFLE's per-body-site rate estimates (the actual numbers for oral vs. gut vs. skin) were not extractable from the abstract; the paper is not open-access in Europe PMC (PMCID: None). Those numbers are needed to design a head-to-head and should be obtained from the publisher or the supplement.

---

## 7. Pitfalls: MAG contamination, co-sample artifacts, catalogue sampling bias

### Takeaway
Every pitfall the project has already identified is documented in the literature, which is good news: the
"MAGs inflate HGT" result is defensible and citable, and the country bias in public catalogues is quantified.
The two specific hazards for the designs above are (a) **UHGG v3 is 96.5% MAGs**, so any industrialization result
must be shown to survive in isolates, and (b) **country composition is extremely study-skewed** (Tanzania's 44,024
genomes come essentially from one project), so country must never be treated as an independent replicate.

### Cited Findings
- Contamination is a recognised HGT mimic: a Genome Biology review notes that a well-known tardigrade HGT claim was "**an artifactual report… of horizontal gene transfer (HGT) in the tardigrade genome**" caused by overlooked bacterial contamination, and the ContScout tool is explicitly built to separate contamination from HGT — [Genome Biol (2022), doi:10.1186/s13059-022-02619-9](https://link.springer.com/doi/10.1186/s13059-022-02619-9)
- GUNC's framing matters for our case: single-copy-gene estimators catch **redundant** contamination ("more of the same") well but are "**less sensitive towards non-redundant contamination**" — the kind that adds *new* lineages' DNA, i.e. exactly the kind that looks like HGT. GUNC's authors estimate **15–30% of pre-filtered "high-quality" MAGs** are affected (figure taken from search-result excerpts of the GUNC paper; full text not opened — treat as approximate).
- Small contamination has outsized downstream effect: even typical MAG contamination **below the 5% threshold** produced "**disproportionately high levels of false positive associations (38%)**" in pangenome-based analyses — [Genome Res/bioRxiv, PMC11482961](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11482961/); [PMC12108083](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12108083/) (figure from search excerpt; full texts not opened)
- Groussin's own contamination control was coverage-based, not binning-based, and they state explicitly: "**as only genome assemblies generated from isolate bacteria were analyzed in this study**" — i.e. the authority of their result rests on isolates, exactly as ours does — [Groussin 2021 STAR Methods](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- **Geographic bias, quantified**: analysis of all **444,829 human microbiome samples** in the three largest genomic repositories (2,592 studies, 19 body sites, 220,017 gut samples) found "**more than 71% of samples with a known origin come from Europe, the United States, and Canada, including 46.8% from the US alone**, despite the country representing only 4.3% of the global population", and that central/southern Asia is the most underrepresented region (India + Pakistan + Bangladesh = >25% of world population, **1.8% of samples**) — [Abdill, Adamowicz & Blekhman, PLoS Biol 20:e3001536 (2022), PMC8846514](https://pmc.ncbi.nlm.nih.gov/articles/PMC8846514)
- **Catalogue-internal bias, measured**: in UHGG v3, 2,327 studies produce 286,621 genomes, but Tanzania's 44,024 genomes trace essentially to one ultra-deep project; the single largest isolate study (PRJNA482748) alone contributes **1,471 of 10,158 isolates (14.5%)**, and the top-15 isolate studies contribute ~4,600 (45%) — measured from `genomes-all_metadata.tsv`
- Source of the Tanzanian bolus: "ultra-deep metagenomic sequencing on **351 fecal samples from the Hadza hunter-gatherers of Tanzania** and comparative populations in Nepal and California. We recovered **91,662 genomes**… **44% of which are absent from existing unified datasets**" — [Carter et al., Cell 186:3111–3124 (2023), PMC10330870](https://pmc.ncbi.nlm.nih.gov/articles/PMC10330870)
- Co-occurrence is itself a documented driver of apparent transfer, which makes co-sample artifacts hard to distinguish from biology: "**co-occurring, interacting and high-abundance species tend to exchange more genes**" — [Dmitrijeva et al., Nat Ecol Evol (2024), PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817)
- MGnify v3.0 ships a `known_issues.txt` and `removed_genomes.tsv` / `removed_species.tsv` / `replaced_species_reps.tsv` — these should be read before any analysis — [v3.0 directory listing](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v3.0/)

### Inferences
- **The co-sample artifact and the co-occurrence biology are the same signal at different confidence levels.** Dmitrijeva's "co-occurring species exchange more" is published biology; our "MAGs from co-occurring organisms inflate transfer" is the artifact version. Any design using `Sample_accession` as a proximity variable will have to disentangle them — the only clean way is isolates, where there is no binning step at all.
- The right statistical unit is **study**, not country or genome. With 2,327 studies and extreme per-study genome imbalance, a mixed model with study as a random effect (and species pair as a second random effect, as Groussin did) is mandatory; otherwise the Hadza project alone will drive the non-industrialized arm.
- The Abdill bias statistic is a **positive** for us in one specific way: it means that *any* result about non-industrialized populations is scarce and valuable, and that UHGG v3's Africa count (48,383 genomes, 16.9%) is far better than the 2022 global baseline — i.e. the data situation has materially improved since Groussin.

### Gaps
- GUNC's 15–30% figure and the "38% false positives" figure both come from search-result excerpts rather than full texts I read. Verify before citing in a manuscript.
- I did not check `known_issues.txt` for v3.0 (1.5 KB file) — it should be read before committing to the catalogue.
- No source was found quantifying how much of UHGG v3's MAG set would fail GUNC; that would need to be computed locally.

---

## 8. Feasibility ranking: what gives a striking result in days, using isolates only

### Takeaway
Three candidates are genuinely days-scale on existing data. In order of (impact × feasibility ÷ novelty risk):
**(A) Industrialization at 25× scale with the cargo-invariance twist**; **(B) the habitat/host ladder across the
nine MGnify host-associated catalogues including the human–animal interface**; **(C) oral-vs-gut as a within-human
architecture test**. All three rest on the isolate subset for the clean claim and use MAGs only as a scale check.

### Cited Findings and concrete numbers for each candidate

**(A) Industrialization, done right — HIGH impact, LOW-MEDIUM novelty risk, 2–4 days**
- Comparator to beat: 7,781 isolate genomes, 339 species, 10,104 species pairs, 15 populations, species-level transfers, OR 1.99 — [Groussin 2021](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)
- What we can field immediately: **10,158 public isolate genomes across 104 countries** (UHGG v3), of which ~1,000+ are from LMIC/non-industrialized settings (Tanzania 276, Bangladesh 173, Mozambique 115, Kenya 102, Haiti 65, Peru 56, Guatemala 51, Gambia 50, Mali 46, Zambia 42, Venezuela 41, Guinea-Bissau 35) — measured from `genomes-all_metadata.tsv`
- Plus the whole GTDB R232 isolate set already in the atlas, with BioSample country fields, which is far larger than UHGG's isolate subset.
- The differentiating twist, which contradicts a Cell paper: Groussin claims "the **functions** of HGTs are related to the level of host industrialization" — [Groussin 2021 abstract](https://pubmed.ncbi.nlm.nih.gov/33794144/) — whereas our established result is that transferred gene content is the same in every habitat. UHGG v3 ships CAZy, AMRFinderPlus, mobilome, defence-system and PathoFact annotations per species, so the cargo test costs almost nothing — [README_v3.0.txt](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v3.0/README_v3.0.txt)
- The MAG-vs-isolate contrast is itself a result here, because the non-industrialized arm of any MAG-based design is dominated by one ultra-deep project (Hadza, 91,662 genomes recovered from 351 samples) — [Carter et al. 2023, PMC10330870](https://pmc.ncbi.nlm.nih.gov/articles/PMC10330870)

**(B) Host and habitat ladder, including the human–animal interface — HIGH impact, LOW novelty risk, 3–5 days**
- All catalogues are one FTP tree, identical schema, identical metadata columns: human-gut 286,621; mouse-gut 112,951; chicken-gut 13,386; cow-rumen 5,578; pig-gut 3,972; sheep-rumen 2,904; human-skin 4,611; human-oral 1,225; human-vaginal 618; honeybee-gut 627; marine 215,647; soil 20,908 — [MGnify genomes FTP](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/)
- No published genome-resolved cross-genus transfer-rate comparison across these catalogues was found; the One Health literature counts ARGs instead — e.g. [Feng et al., Microbiome (2025), PMC11705761](https://pmc.ncbi.nlm.nih.gov/articles/PMC11705761), [NPJ Biofilms Microbiomes (2025), PMC12159178](https://pmc.ncbi.nlm.nih.gov/articles/PMC12159178)

**(C) Oral vs. gut within the same hosts — MEDIUM-HIGH impact, MEDIUM novelty risk, 2–3 days**
- Transmission-mode asymmetry already established at strain level (oral 32% vs. gut 12% cohabitant strain sharing; oral horizontal, gut maternal) — [Valles-Colomer et al. (2023), PMC9892008](https://pmc.ncbi.nlm.nih.gov/articles/PMC9892008)
- Main competitor already covered body sites from metagenomes: >100,000 inter-genus LGT across >2,000 metagenomes, ~2 per genome-equivalent, biogeography-dependent — [Hsu et al., Nat Microbiol (2025)](https://pubmed.ncbi.nlm.nih.gov/39747694/)
- Must be run on GTDB isolates with BioSample body-site labels, because human-oral v1.0.1 has only 1,225 genomes — [MGnify README](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-oral/v1.0.1/)

**Candidates that are NOT days-scale, and why**
- Household / mother–infant / cohabitation-duration designs: UHGG v3 metadata has no household or pair identifiers (verified); requires per-study BioSample curation across dozens of cohorts.
- Longitudinal antibiotic-exposure designs: the only comparable public resources are small (12 participants; 34 preterm infants; 338 Lifelines-DEEP individuals, metagenome-based) — [PMC11853306](https://pmc.ncbi.nlm.nih.gov/articles/PMC11853306), [PMC12354744](https://pmc.ncbi.nlm.nih.gov/articles/PMC12354744), [PMC12749903](https://pmc.ncbi.nlm.nih.gov/articles/PMC12749903). The country-level ecological version (transfer rate vs. per-capita antibiotic consumption, following [Lee et al. 2023, PMC9981903](https://pmc.ncbi.nlm.nih.gov/articles/PMC9981903)) *is* days-scale and is a good secondary panel inside candidate (A).
- GMbC-matched replication: blocked by dbGaP controlled access (phs002235.v1.p1) — [Groussin 2021 STAR Methods](https://constellation.uqac.ca/7683/1/Groussin_et_al_2021_Cell.pdf)

### Inferences
- **The single most defensible headline is a rate/cargo dissociation across lifestyle**: "exchange rate tracks industrialization; exchange cargo does not." It simultaneously (i) replicates and massively extends a 327-citation Cell paper, (ii) corrects one of its two claims, and (iii) is the biological interpretation our atlas is uniquely positioned to supply ("contact rate, not cargo"). Cell Host & Microbe or Nature Microbiology is the natural venue; a Nature/Cell submission would want candidate (B) folded in as the One Health panel.
- **Isolates must carry the claim, MAGs the scale.** Presenting the same analysis twice — isolates (clean, smaller) and all genomes (large, inflated) — turns the project's existing MAG-inflation result into the methodological backbone of the biology paper rather than a separate note. Given Groussin used isolates only and Dmitrijeva used isolates only, this is also what reviewers will expect.
- **The strongest novelty risks to disclose up front** are Dmitrijeva 2024 (host-associated specialists exchange most, 8,790 species, isolates, Nat Ecol Evol) for the habitat claim, and Hsu 2025 WAAFLE (inter-genus LGT across human body sites, Nat Microbiol) for the body-site claim. Neither touches lifestyle/industrialization, and neither works in the ≥99%-identity recent-transfer regime at GTDB scale — Dmitrijeva explicitly reports that ≥99%-identity pairs were only 3.1% of their events — [PMC11090817](https://pmc.ncbi.nlm.nih.gov/articles/PMC11090817).
- A hedge worth building in: because Wolff & Garud (Nature 2026) just showed that **selection targets** differ between industrialized and non-industrialized populations — [PMC12916291](https://pmc.ncbi.nlm.nih.gov/articles/PMC12916291) — there is live, top-venue appetite for industrialization-vs-microbial-evolution results right now, and a gene-transfer paper would sit directly alongside it rather than competing with it.

### Gaps
- Download/compute cost of the UHGG v3 `all_genomes/` tree (286,621 Prokka GFF/FASTA bundles) was not measured; only the 109 MB metadata, the 2.2 GB Mash sketch and the README sizes are known. Given the project's `/usr1` disk constraints, the species-representative subset (6,461 genomes) plus the 10,158 isolates is the sensible first pull, and that sizing was not established here.
- I did not establish whether GTDB R232 already contains the UHGG v3 genomes (it will contain UHGG-derived species reps up to its own snapshot date, but v3.0 postdates R232), so the overlap/novelty of the UHGG v3 genomes relative to the existing atlas is unquantified and should be computed before deciding whether UHGG v3 needs to be indexed at all, or whether only its **metadata** (country/continent/isolate flag, joined by accession) is needed.
- No source quantifies how many GTDB R232 isolate genomes carry a usable BioSample country field; this determines whether candidate (A) can be run on GTDB alone rather than on UHGG's 10,158.
