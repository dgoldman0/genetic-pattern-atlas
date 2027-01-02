# Pattern Definitions and Haplotype Regimes

Genetic Pattern Atlas catalogs combinations of biallelic single-nucleotide variants (SNPs) at distinct genomic coordinates—transversions and, where UDG-safe, transitions—whose multi-site allele patterns recur on chromosomes carried by different individuals. Within the broader class of local SNP haplotypes, the atlas isolates families with independently tested sparse-ancient predictive structure, competing or nested branches, single-copy physical placement, and calibrated recombination behavior. Separating **intrinsic properties of the pattern itself** (its continuous measured recombination-cohesion scale alongside its genealogical branching form and physical span) from **biographical layers** (evolutionary origin and spatiotemporal history) and **evidence maturity** keeps compact near-clonal autosomal islands distinct from intermittently recombining haplotypes and unlinked multi-chromosome ensembles.

---

## 1. Plain-language guide

Use these everyday definitions when describing patterns in biographies, summaries, or cross-study discussions:

| Term | Plain-language meaning | Typical physical scale |
|---|---|---|
| **Clonal haplotype** | A compact single-copy allele combination that travels together without detectable internal crossovers on the tested markers, without necessarily carrying multi-branch tree structure. | Short unbranched cores or single tight linkage blocks (often a few kilobases to a few tens of kilobases) |
| **Near-clonal autosomal lineage (`mini-Y`)** | An autosomal branched family at the near-limit of recombination suppression: branches diverge by mutation across multiple markers with virtually no internal crossovers reshuffling alleles between them, behaving nearly like a Y-chromosome tree inside its core span. | Compact core inside a deep recombination trough (`< 0.5 cM`) |
| **Intermittently recombining persistent haplotype (`mini-X`)** | An autosomal lineage family that travels mostly intact across centuries and millennia—behaving like a real human X-chromosome haplotype—while still accumulating occasional crossovers, clipped flanks, and mosaic variants over deep evolutionary time. | Local haplotype families (`~0.02–0.5 cM`, roughly `20–600 kb`) below typical autosomal recombination |
| **Broad-window recombining locus (with local branch island)** | A wider genomic interval that recombines at or above ordinary autosomal rates overall, even when a shorter sub-segment inside it still preserves recognizable branch configurations. | Multi-block intervals (`~0.2–1.3 Mb`) above typical autosomal recombination |
| **Long shared segment (`ibd_clade`)** | A multi-centimorgan stretch shared through relatively recent common ancestors across pairs or small clusters of individuals. | `6–12+ cM` |
| **Multi-chromosome population ensemble** | Recurring combinations of alleles on separate chromosomes that travel together because people share community or regional ancestry, rather than physical inheritance on one chromosome copy. | Two or more independent chromosomes |

---

## 2. Recombination Cohesion Scale and calibrated regime bands

Single-chromosome recombination cohesion is a continuous measured scale recorded across all scored families in [audits/recombination_cohesion_scale.tsv](audits/recombination_cohesion_scale.tsv) and the manifest-pinned sidecar [audits/recombination_cohesion_supplement.json](audits/recombination_cohesion_supplement.json) (`pattern-atlas supplement`, built by [audits/build_cohesion_scale.py](audits/build_cohesion_scale.py)). Every locus is anchored to [audits/MINI_X_CALIBRATION.md](audits/MINI_X_CALIBRATION.md) on `1,399` trio-screened clean `1000` Genomes Phase 3 donors at exact superpopulation-matched `N = 688` copies (`AFR = 134`, `AMR = 39`, `EAS = 178`, `EUR = 144`, `SAS = 193`), matching the `688` zero-phasing-error hemizygous `chrX` males, alongside `52` anciently replicated hemizygous `chrX` branched families and `71` matched autosomal background windows.

### Directly measured cohesion observables

* **Four-gamete violation rate (`f_4gam`, `min_gamete = 2`):** Fraction of ordered polymorphic marker pairs (`MAF >= 0.02` in the `N = 688` cohort) where all four binary haplotypes (`00`, `01`, `10`, `11`) appear at least twice. Requiring `>= 2` copies ignores single-copy genotyping or phasing glitches. Computed separately on:
  * **`win_f4`** — all contiguous non-palindromic `1240K` polymorphic markers inside the unascertained physical interval `[start_bp, end_bp]` (measuring the locus's underlying recombination environment without marker-selection bias),
  * **`br_int_f4`** — branch-differentiating markers strictly inside the defining span (`side == "inside"` plus aligned defining markers, excluding `±100 kb` flanks), and
  * **`br_full_f4` / `flank_delta_f4`** — full `±100 kb` extended branch span and the interior-to-flank jump (`br_full_f4 - br_int_f4`), measuring how sharply a compact core breaks down on its outer flanks.
* **Interior pairwise linkage (`br_int_|D'|`):** Mean pairwise $|D'|$ across polymorphic interior branch markers at `N = 688`.
* **Interior and flanking single-crossover fraction (`recomb_frac_int`, `recomb_frac_full`, `flank_delta_recomb`):** Among living chromosomes classified as intact Branch A (`>= 85%` A-favored alleles), intact Branch B (`<= 15%`), or single-crossover `A ↔ B` switch across `>= 4` ordered branch markers, the fraction carrying a single-crossover switch.
* **Living *cis* double-branch fraction (`ab_frac`):** Among living chromosomes carrying the defining core plus at least one defining branch (`C+A+~B`, `C+B+~A`, or `C+A+B`), the fraction carrying *cis* `C+A+B` on one physical copy.
* **Empirical reference percentiles (`0.00` = tighter/more clonal than every reference window, `1.00` = more recombining):** Mid-rank empirical CDF placement of each locus against the `71` matched autosomal background windows (`win_f4_pct_auto_bg`, median `0.7838`) and the `52` anciently replicated hemizygous `chrX` branched families (`win_f4_pct_chrx`, `br_int_f4_pct_chrx`, `recomb_int_pct_chrx`).

### Calibrated regime bands along the scale

| Regime | Operational criteria (ancient out-of-sample replication + `N = 688` matched living copies) | Calibration provenance and current catalog count |
|---|---|---|
| **`mini-Y` (near-clonal autosomal lineage, near-limit)** | Multi-branch family (`>= 5` polymorphic interior branch markers) clearing all four interior cohesion gates: (1) `br_int_f4 <= 0.10`, (2) `br_int_|D'| >= 0.95`, (3) `recomb_frac_int <= 0.02`, and (4) `ab_frac <= 0.005` (with `0` recurring `>= 5`-copy internal crossover clusters inside the core span). Flanking breakdown outside the core (`±100 kb`) is permitted and reported separately. | Soft enough to be biologically reachable (`2/52` real `chrX` branched families pass, including `chrx_27_75739091` at `br_int_f4 = 0.060`, `|D'| = 0.990`, `recomb_frac_int = 0.0033`), yet honest about clonality: **`0/71`** Stage D calibration loci and **`0/101`** wide transversion-discovered catalog families pass ([audits/HISTORICAL_BIOGRAPHIES.md](audits/HISTORICAL_BIOGRAPHIES.md); `loc_39_c09_121129377` sits closest at `br_int_f4 = 0.111`). Targeted search of compact `< 0.10 cM/Mb` autosomal troughs combining transversions and `partial`-UDG transitions recovers **`200/1,151`** HWE-clean `mini-Y` families across `21/22` autosomes (`192` novel compact troughs + `8` catalog sub-troughs including `KITLG` and `ANKRD31`, median `55.8 kb`, `br_int_f4 = 0.000`, `br_full_f4 = 0.486`; [audits/MINI_Y_TROUGH_SEARCH.md](audits/MINI_Y_TROUGH_SEARCH.md)). |
| **Clonal haplotype (unbranched local unit)** | Compact single-copy allele pattern (such as an unbranched Tier 1 core or single phased/diploid haplotype) with `f_4gam <= 0.05` across its defining markers on `N = 688`, without multi-branch tree structure. | Keeps crossover-free short cores distinct from multi-branch `mini-Y` trees. |
| **`mini-X` (intermittently recombining persistent haplotype)** | Replicated autosomal lineage family outside the `mini-Y` near-limit (`br_int_f4 > 0.10`, `br_int_|D'| < 0.95`, `recomb_frac_int > 0.02`, or `ab_frac > 0.005`) whose unascertained physical window sits at or below matched autosomal background recombination (`win_f4 <= 0.784`, the calibrated `auto_bg_71` median; typically `<= 0.75 cM/Mb` sex-averaged), with intact branches persisting across millennia and no systematic Holocene flanking collapse. | Empirical match to real human `chrX`: Stage D coldspots (`14`) align with real `chrX` branched families (`52`) (`win_f4 = 0.646` vs. `0.643`; `br_int_f4 = 0.652` vs. `0.667`; `recomb_frac_int = 0.071` vs. `0.107`), and non-coldspots (`57`) align with uniform non-PAR `chrX` (`win_f4 = 0.725` vs. `0.698`). Covers **`50/71`** Stage D calibration loci and **`71/101`** (`70.3%`, including `17/19` coldspots) across the complete primary catalog. |
| **Broad-window recombining locus (with optional local branch island)** | Replicated autosomal family whose overall unascertained defining window exceeds the matched autosomal background median (`win_f4 > 0.784`). | **`21/71`** Stage D calibration loci and **`30/101`** (`29.7%`; `0 + 71 + 30 = 101`) across the complete primary catalog, of which **`3`** (`loc_03_c01_31062584`, `loc_45_c11_83449770`, `nov_29_c20_9074304`) preserve a tight `local_branch_island` (`recomb_frac_int <= 0.05`, `n_br_int >= 5`) inside a broadly recombining span. |
| **Multi-chromosome population ensemble** | Pattern spanning `>= 2` chromosomes; scored on the `S0`–`S5` persistence scale ([audits/PERSISTENCE_SCALE.md](audits/PERSISTENCE_SCALE.md)) against population-background and degree-controlled nulls. | Physically unlinked across chromosomes; never classified as `mini-Y` or `mini-X`. |

### Independent recombination modifier (`coldspot`)

A **`coldspot`** tag flags loci whose local sex-averaged recombination rate falls below `0.20 cM/Mb` (per [audits/MINI_Y_FAMILIES_DESIGN.md](audits/MINI_Y_FAMILIES_DESIGN.md)). Calibration in [audits/MINI_X_CALIBRATION.md](audits/MINI_X_CALIBRATION.md) indicates that autosomal coldspots behave quantitatively like real `chrX` branched families—slower to break up than ordinary autosomes, yet still accumulating internal crossovers over deep time. Tagging `coldspot` as an independent modifier preserves that local map property without equating a coldspot with `mini-Y` clonality.

---

## 3. Branching structure, biographical layers, and evidence maturity

The Recombination Cohesion Scale measures one intrinsic axis of a single-chromosome pattern. Genealogical branching form (together with physical span) defines the pattern's other intrinsic axis; evolutionary origin and spatiotemporal population trajectory form its biographical layers; and evidence maturity records which tests have been completed so far.

### Intrinsic genealogical structure (discrete topology backed by measured differentiation)

* **Intact core (`Tier 1`):** A compact stretch of at least three linked alleles on one chromosome where the rest of the pattern predicts each withheld allele out-of-sample in separate ancient families. Uncommon combinations of moderately common alleles qualify alongside rare variants.
* **Nested subclade or flank (`Tier 2A` / `nested_k2`):** An intact core paired with an asymmetric extra marker or derived extension that rides predominantly on that core (measured by chromosome-level containment and forward/reverse predictive lift), while many carriers of the core lack the extension.
* **Branched family (`Tier 2B`):** A shared ancestral core—including two-marker cores—split into two distinct, competing descendant branches (`A` and `B`) carried across separate ancient families, measured by two-branch vs. single-template log-likelihood gain (`K = 2` vs. `K = 1`) and *cis* mutual exclusion (`incompat_ratio`, `ab_frac`).

### Biographical layers (independent of intrinsic cohesion and branching)

* **Evolutionary origin and temporal depth:** Outgroup ancestral rooting (`GRCh37 e71` EPO + primate/archaic checks) separating ancient sister bifurcation (`bifurcating_sisters`) from asymmetric nested derivation (`nested_A_from_B` / `nested_B_from_A`), modern-human mutations from archaic-introgressed branches or adaptive sweeps, and deep millennial continuity from younger expansion or modern depletion ([audits/EVOLUTIONARY_BIOGRAPHIES.md](audits/EVOLUTIONARY_BIOGRAPHIES.md), [audits/HISTORICAL_BIOGRAPHIES.md](audits/HISTORICAL_BIOGRAPHIES.md)).
* **Geographic and community trajectory:** Within-epoch regional branch divergence, within-region temporal stability, exact ancient-to-modern haplotype survival, and cross-chromosome community sorting (`S0`–`S5`).

### Evidence maturity

* **Candidate:** Nominated on discovery data before held-out replication.
* **Predictively supported:** Clears held-out multi-site ancient prediction above ancestry baselines and permutation/shuffle controls.
* **Physically linked:** Placed onto a single chromosome copy in phased modern genomes, forced ancient diploids, or Mendelian family transmissions.
* **Genealogically structured:** Shows nested containment or competing descendant branches across independent carriers and time periods.
* **Evolutionary-order rooted:** Polarized against outgroup ancestral alleles (`EPO` + primate/archaic checks) to separate ancient sister bifurcation (`bifurcating_sisters`) from asymmetric nested derivation (`nested_A_from_B` / `nested_B_from_A`) and classify recurring intermediates ([audits/EVOLUTIONARY_BIOGRAPHIES.md](audits/EVOLUTIONARY_BIOGRAPHIES.md), [audits/HISTORICAL_BIOGRAPHIES.md](audits/HISTORICAL_BIOGRAPHIES.md)).

---

## 4. Literature usage and legacy archive identifiers

In population genetics, “mini Y-chromosome” has also been used for compact (`< 500 bp`) compound SNP-STR markers pairing a tightly linked SNP with a tandem repeat (Mountain et al. 2002; Agrafioti & Stumpf 2007). Throughout Genetic Pattern Atlas, `mini-Y` and `mini-X` denote multi-site SNP haplotype regimes across kilobase-to-hundred-kilobase intervals.

Several sealed audits, JSON ledgers, and CLI/helper names were created before the `chrX` calibration and retain `mini_y` / `MINI_Y` in their filenames and identifiers to preserve digest reproducibility:

* [audits/MINI_Y_SURVEY.md](audits/MINI_Y_SURVEY.md) and `audits/mini_y_survey.json`
* [audits/MINI_Y_DIPLOID.md](audits/MINI_Y_DIPLOID.md)
* [audits/MINI_Y_FAMILIES.md](audits/MINI_Y_FAMILIES.md) and `mini_y_families_admitted.json.gz`
* [audits/MINI_Y.md](audits/MINI_Y.md) and [audits/MINI_Y_FORMATION.md](audits/MINI_Y_FORMATION.md) (early multi-chromosome recurrence audits)

Leave those frozen archive paths, manifests, and study IDs unchanged when citing or replaying historical outputs. In all new analysis, documentation, and family biographies, apply the calibrated definitions above—treating `mini-Y` strictly as the reachable near-clonal limit and describing our empirically replicated autosomal branched families primarily as intermittently recombining persistent haplotypes (`mini-X`) or clonal haplotypes where unbranched and crossover-free.
