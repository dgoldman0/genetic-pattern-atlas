# Literature Grounding and Novelty Boundaries

Working notes to anchor future manuscript drafting in published evolutionary genomics, paleogenomics, and microbial phylogenomics so that established theory is cited accurately rather than presented as new discovery, while genuine empirical and methodological contributions from this repository remain sharply delineated.

## 1. Critical Terminology Guardrail: "Human Pangenome"

In current human genomics, the phrase **"the human pangenome"** primarily denotes the Human Pangenome Reference Consortium's (HPRC) multi-assembly structural variation graph built from phased diploid telomere-to-telomere assemblies (Liao et al., 2023). In microbiology, **"pan-genome"** refers to the core-versus-accessory gene repertoire across strains of a species (Tettelin et al., 2005).

This repository does **not** build structural long-read genome assemblies or gene-presence/absence graphs. It operates on biallelic transversion alleles aligned to GRCh37 across dated ancient genomes (AADR v66.p1) and phased modern genomes (1000 Genomes Phase 3), tracking **multi-marker allelic and haplotype co-occurrence patterns** across calendar time.

**Drafting rule:** When using "pangenome" or "mosaic" framing in a future manuscript, define the scope explicitly up front—contrasting *structural reference pangenomes* (sequence assemblies) and *microbial gene-repertoire pangenomes* (clonal backbone plus mobile genes) with *temporal allelic pattern organization* across recombining ancient human autosomes.

---

## 2. What Is Already Established in the Literature (Cite, Do Not Oversell)

### A. Local genealogies, recombination breakdown, and the Ancestral Recombination Graph (ARG)
- **Established fact:** Recombination makes human autosomes a sequence of overlapping local marginal trees rather than a single tree; shorter haplotype blocks coalesce deeper and persist far longer than wide segments.
- **Key literature:** Lewanski, Gründler, & Bradburd (2024) for an accessible modern synthesis of ARGs; Speidel et al. (`Relate`, 2019) and Kelleher et al. (`tsinfer`, 2019) for genome-wide genealogy inference at thousands-of-samples scale; Wohns et al. (2022) for uniting modern and ancient human genomes into a single inferred ARG (`tsinfer`/`tsdate`).
- **Avoid claiming as new:** That autosomes lack a single global tree, that recombination erodes longer haplotypes faster than shorter ones, or that local segments outlast whole-genome kinship.

### B. Identity-by-descent (IBD) decay and person-centered kinship horizons
- **Established fact:** Long IBD segments (`>= 8–12 cM`) identify close and moderate biological relatives within roughly `5–15` generations before decaying exponentially under meiosis, and modern-panel imputation enables IBD calling in medium-to-high coverage ancient DNA.
- **Key literature:** Browning & Browning (2012) on IBD decay and distant relatedness; Ringbauer et al. (`ancIBD`, 2024) on ancient human IBD calling after diploid imputation.
- **Avoid claiming as new:** That person-centered IBD networks hit a ~10–15 generation horizon or blend ancestry streams across chromosomes.

### C. Independent assortment, population structure, and admixture LD decay
- **Established fact:** Unlinked chromosomes assort independently every generation (`r = 0.5`), so sustained cross-chromosome correlation in a sexual diploid species requires population structure, assortative mating, isolation, or recent admixture; admixture-induced LD decays predictably with genetic distance and time, providing admixture clocks even on sparse ancient DNA.
- **Key literature:** Patterson et al. (`ADMIXTOOLS`, 2012) on `f`- and `D`-statistics for admixture; Loh et al. (`ALDER`, 2013) on weighted admixture LD decay; Chintalapati, Patterson, & Moorjani (`DATES`, 2022) on dating Holocene European admixture events directly from sparse ancient genomes; Mallick et al. (`AADR`, 2024) and Akbari et al. (2026) on curated ancient human compendia and West Eurasian temporal trajectories.
- **Avoid claiming as new:** That unlinked chromosomes decouple rapidly upon admixture, that cross-chromosome correlation tracks population structure, or that shifting ancient sampling mixes create apparent temporal shifts unless geography is controlled.

### D. Microbial pangenomes, horizontal gene transfer, and reticulate phylogenetics
- **Established fact:** Microbiologists long ago replaced universal trees with core-versus-accessory pangenomes, recombination-masked clonal frames, explicit measures of tree-likeness (`r/m`, concordance factors), and phylogenetic networks displaying conflicting splits.
- **Key literature:** Doolittle (1999) on reticulate classification beyond a universal tree; Tettelin et al. (2005) introducing the microbial pan-genome; Didelot & Falush (`ClonalFrame`, 2007) and Croucher et al. (`Gubbins`, 2015) separating clonal frames from homologous recombination imports; Huson & Bryant (`SplitsTree`, 2006) on phylogenetic split networks; Minh, Hahn, & Lanfear (2020) on gene and site concordance factors (`gCF`, `sCF`).
- **Avoid claiming as new:** The conceptual distinction between a vertical core and mobile/recombining attachments, or the idea of measuring tree-likeness rather than assuming a tree. Frame this explicitly as **borrowing an established microbial conceptual toolkit and testing how it transforms when the clonal backbone is absent**.

### E. Ascertainment, directionality, and ancient DNA reference bias
- **Established fact:** Conditioning on variation discovered in living reference cohorts introduces ascertainment and survivorship bias (missing extinct lineages), and alignment/imputation against modern references introduces reference bias in sparse ancient DNA.
- **Key literature:** 1000 Genomes Project Consortium (2015); Günther & Nettelblad (2019) on reference bias in prehistoric human population genomics; Patterson et al. (2012) on SNP array ascertainment.
- **Avoid claiming as new:** That modern-only ascertainment misses extinct ancient variation or that reference bias affects ancient calls.

---

## 3. What Is Genuinely Novel and Worth Highlighting (When Drafting the Paper)

Every point below is an empirical or methodological contribution directly supported by frozen, reproducible computations in this repository (see [`evidence_map.md`](evidence_map.md)):

1. **Imputation-free, copy-aware multi-scale pattern discovery directly on sparse pseudohaploid ancient genomes (`13,152` dated individuals).**
   Unlike ARG inference tools that rely on high-coverage phased genomes or modern-panel diploid imputation (`Relate`, `tsinfer`+`tsdate`, `GLIMPSE2`+`ancIBD`), this atlas discovers and scores recurring local allele patterns directly on un-imputed, damage-screened ancient transversions using two-copy probabilistic mixture models, holding out both contiguous marker blocks and entire biological families (`family_unit`) to evaluate out-of-sample masked allele prediction.
2. **Direct empirical test and power-calibrated operating boundary for "autosomal haplogroups" (millennial two-branch longevity).**
   Rather than asserting qualitatively that recombination erodes autosomal branches, this work formalizes a competing-model hidden-allele test (`C+A` vs. `C+B` sharing a core `C` against ancestry, core-only, pairwise, recombination/partner-exchange, repeated-assembly, and matched-population independent-assortment baselines), calibrates discovery-plus-scoring error rates across `5,000` fresh-seed simulations and `5,994` complete simulated-null searches, and maps the empirical boundary across local (`<= 0.9 cM`), extended (`<= 2.5 cM`), and widened `2–22`-chromosome multi-locus searches:
   - Rare (`< 3%` MAF) millennial two-branch longevity is empirically **underpowered/unresolved** at current AADR density rather than refuted.
   - Powered intermediate-MAF, `2.5 cM`, and widened cross-chromosome regimes show widespread core persistence alongside recombination and partner exchange (`0` splits qualifying at `>= 1,000` years), with one exploratory `500`-year chromosome 10 local split illustrating where local differentiation fades between `500` and `1,000` years.
3. **Quantitative falsification of apparent late cross-chromosome fusion under fixed-geography controls, contrasted with replicated prehistoric dissolution.**
   Recursive self-nesting decomposition across `8` scope/pool/track graphs demonstrates that apparent late cross-chromosome intensification across `153` multi-horizon splits collapses almost completely once geographic sampling mixes are held fixed across continuous panels or countries (`150 / 153` stable; `0 / 153` strengthening on strict `fit_only`), isolating a replicated admixture-era dissolution of an early `12`-chromosome West Eurasian hunter-gatherer core and a genome-wide cis recombination dissolution asymmetry across `929` `local_combination` edges (where apparent regional cis strengthening often traces intact migrant haplotypes arriving from outside the region).
4. **Empirical separation of regression-induced statistical shadows from physically embodied multi-chromosome co-occurrence.**
   Auditing `28` named multi-chromosome timelines by counting actual replication human families carrying both members simultaneously demonstrates a sharp operational hazard for ancient-DNA network studies: after ancestry/assay/coverage regression, `512` recurring cross-chromosome associations between rare clusters yielded only `3` pairs with multi-period joint family support (versus `44 / 45` for commoner local combinations and short templates). Residual correlation alone can fabricate apparent multi-period cross-chromosome persistence with near-zero physical co-carriers.
5. **Discovery of nested, internally predictive cross-chromosome sub-modules hidden inside looser constellations.**
   Testing a `4`-chromosome subgroup (`chr 5, 6 -> chr 7, 12`) embedded inside a `16`-chromosome worldwide constellation shows positive held-out error reduction (`2.58%`, surviving single-site removal at `1.64%`) beyond ancestry and technical controls while the same `4` loci worsen prediction of the remaining `12` members (`-0.67%`). Conversely, early West Eurasian loci enter the first-millennium Central European (`Hungary`/`Austria`) concentration piecemeal rather than as a locked block.
6. **Pre-registered modern-to-ancient backward-stepping negative/sparsity benchmark.**
   Freezing modern cross-chromosome groups strictly before loading ancient DNA (preserving an unsuccessful first marker placement transparently alongside the adjacent placement) quantifies two concrete obstacles for modern-anchored cross-chromosome backward search: common modern cross-chromosome groups stay within population-shuffled bounds even before historical testing, and requiring six unlinked loci to be callable in the same ancient family exhausts shuffled controls across every transition, leaving backward expansion unresolved and showing where multi-locus ancient evidence runs out.

---

## 4. Quick Editorial Guardrails for Future Drafting

| Do not say | Say instead |
|---|---|
| "We discover that human autosomes do not form a single phylogenetic tree." | "Building on the ancestral recombination graph framework, we test empirically where short local cores and nested multi-locus groupings retain predictive continuity across dated ancient genomes." |
| "Our results reveal the structure of the human pangenome." | "Our results characterize temporal allelic and haplotype pattern dynamics across sparse ancient autosomes, complementing structural assembly-based human pangenome graphs (Liao et al., 2023)." |
| "Cross-chromosome patterns dissolve because of independent assortment." *(as if newly found)* | "Consistent with independent assortment and admixture LD decay (Loh et al., 2013; Chintalapati et al., 2022), apparent cross-chromosome stability tracks population structure; once geography is fixed, only admixture-era dissolution replicates while apparent late fusion collapses." |
| "There are no long-lived autosomal branches." | "No tested local, extended, or cross-chromosome pattern met our 1,000-year two-branch criteria; rare (<3% MAF) branches remain underpowered at current ancient sample density, while powered intermediate and multi-chromosome regimes weigh against widespread high-prevalence millennial branch trees." |
| "Backward search from modern patterns does not work." | "In this exploratory common-allele pilot, frozen modern cross-chromosome groups stayed within population-shuffled controls, and six-locus sparsity exhausted shuffled historical controls across all twelve transitions, leaving the historical utility of backward expansion unresolved under this setup." |

---

## 5. Verified Reference Bank (DOIs Checked)

- **1000 Genomes Project Consortium (2015).** A global reference for human genetic variation. *Nature* 526, 68–74. `https://doi.org/10.1038/nature15393`
- **Akbari, A. et al. (2026).** Ancient DNA reveals pervasive directional selection across West Eurasia. *Nature* 654, 419–428. `https://doi.org/10.1038/s41586-026-10358-1`
- **Browning, S. R. & Browning, B. L. (2012).** Identity by descent between distant relatives: detection and applications. *Annual Review of Genetics* 46, 617–633. `https://doi.org/10.1146/annurev-genet-110711-155534`
- **Chintalapati, M., Patterson, N. & Moorjani, P. (2022).** The spatiotemporal patterns of major human admixture events during the European Holocene. *eLife* 11, e77625. `https://doi.org/10.7554/eLife.77625`
- **Croucher, N. J. et al. (2015).** Rapid phylogenetic analysis of large samples of recombinant bacterial whole genome sequences using Gubbins. *Nucleic Acids Research* 43(3), e15. `https://doi.org/10.1093/nar/gku1196`
- **Didelot, X. & Falush, D. (2007).** Inference of bacterial microevolution using multilocus sequence data. *Genetics* 175(3), 1251–1266. `https://doi.org/10.1534/genetics.106.063305`
- **Doolittle, W. F. (1999).** Phylogenetic classification and the universal tree. *Science* 284(5423), 2124–2128. `https://doi.org/10.1126/science.284.5423.2124`
- **Günther, T. & Nettelblad, C. (2019).** The presence and impact of reference bias on population genomic studies of prehistoric human populations. *PLOS Genetics* 15(7), e1008302. `https://doi.org/10.1371/journal.pgen.1008302`
- **Huson, D. H. & Bryant, D. (2006).** Application of phylogenetic networks in evolutionary studies. *Molecular Biology and Evolution* 23(2), 254–267. `https://doi.org/10.1093/molbev/msj030`
- **Kelleher, J. et al. (2019).** Inferring whole-genome histories in large population datasets. *Nature Genetics* 51, 1330–1338. `https://doi.org/10.1038/s41588-019-0483-y`
- **Lewanski, A. L., Gründler, M. C. & Bradburd, G. S. (2024).** The era of the ARG: an introduction to ancestral recombination graphs and their significance in empirical evolutionary genomics. *PLOS Genetics* 20(1), e1011110. `https://doi.org/10.1371/journal.pgen.1011110`
- **Liao, W.-W. et al. / Human Pangenome Reference Consortium (2023).** A draft human pangenome reference. *Nature* 617, 312–324. `https://doi.org/10.1038/s41586-023-05896-x`
- **Loh, P.-R. et al. (2013).** Inferring admixture histories of human populations using linkage disequilibrium. *Genetics* 193(4), 1233–1254. `https://doi.org/10.1534/genetics.112.147330`
- **Mallick, S. et al. (2024).** The Allen Ancient DNA Resource (AADR): a curated compendium of ancient human genomes. *Scientific Data* 11, 182. `https://doi.org/10.1038/s41597-024-03031-7`
- **Minh, B. Q., Hahn, M. W. & Lanfear, R. (2020).** New methods to calculate concordance factors for phylogenomic datasets. *Molecular Biology and Evolution* 37(9), 2727–2733. `https://doi.org/10.1093/molbev/msaa106`
- **Patterson, N. et al. (2012).** Ancient admixture in human history. *Genetics* 192(3), 1065–1093. `https://doi.org/10.1534/genetics.112.145037`
- **Ringbauer, H. et al. (2024).** Accurate detection of identity-by-descent segments in human ancient DNA. *Nature Genetics* 56, 143–151. `https://doi.org/10.1038/s41588-023-01582-w`
- **Speidel, L., Forest, M., Shi, S. & Myers, S. (2019).** A method for genome-wide genealogy estimation for thousands of samples. *Nature Genetics* 51, 1321–1329. `https://doi.org/10.1038/s41588-019-0484-x`
- **Tettelin, H. et al. (2005).** Genome analysis of multiple pathogenic isolates of *Streptococcus agalactiae*: implications for the microbial "pan-genome". *PNAS* 102(39), 13950–13955. `https://doi.org/10.1073/pnas.0506758102`
- **Wohns, A. W. et al. (2022).** A unified genealogy of modern and ancient genomes. *Science* 375(6583), eabi8264. `https://doi.org/10.1126/science.abi8264`
