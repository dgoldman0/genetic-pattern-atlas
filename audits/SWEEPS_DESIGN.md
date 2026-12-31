# Cis-Hitchhiking, Selective Sweeps, and Conserved Divergent Haplotypes: Pre-Registered Design

## Scientific questions and disclosure of prior inspections

The [haplotype biographies audit](BIOGRAPHIES.md), [Study 73](../../adna-cross-site-kinship/73_regional_lineage_markers/README.md), and the *EPAS1* case study showed that blind, gene-free pattern discovery in `atlas-catalog` recovered the Denisovan-derived Tibetan *EPAS1* haplotype (`rcl_25978aeb469536e4:h2`, `20` markers, `98` pairs) together with cis-linked alleles `105 kb` downstream in *TMEM247*, while also surfacing `3` rising West Eurasian `local_combination`s, `1` rising East Eurasian `local_combination`, and declining rare clusters adjacent to *SLC24A5* and *FADS1/2*. Before locking this design, an exploratory coordinate scoping pass also checked overlaps of `atlas-catalog` vertices with a curated list of canonical published selection and archaic-introgression genes (including *LCT/MCM6*, *5q31/SLC22A4*, *EDAR*, *MUC19/LRRK2*, *GPHN*, *CYP3A4/5*, *MC1R*, *SIGLEC12*, *BNC2*, *ASIP*, *OAS1/3*, *TNFAIP3*, *PTPRT*, *SLC2A9*, and *ADAMTS17*).

This study executes **Track 3** of [PATTERN_QUESTIONS.md](PATTERN_QUESTIONS.md) as a systematic, confound-calibrated audit across all `3,131` rare-pair clusters (`3,204` rare haplotypes) and `935` `local_combination`s in `atlas-catalog`. Every primary hypothesis below tests a **previously uninspected** quantitative relationship on strictly held-out connected-component representatives:

1. **Module S1 (Confound-controlled enrichment at published selection and archaic loci):** After controlling strictly for local `1240K` transversion density, local genetic-map recombination rate (`cM/Mb`), and pericentromeric status via stratified genomic resampling (`999` matched draws), do `atlas-catalog` `local_combination`s and `rare_pair` clusters enrich in occurrence, size, coupling strength, and held-out temporal shift at published human selection and archaic-introgression loci—both across the full canonical benchmark (**Tier A**, `50` loci, partially inspected in scoping) and on a strictly **uninspected external benchmark (Tier B**, `30` published selection/adaptation loci never queried during scoping)?
2. **Module S2 (Multi-locus patterns vs. single-SNP trajectories and cis-coupling retention under sweeps):**
   - **S2a (Held-out temporal trajectory power vs. single SNPs):** Do `local_combination`s and `m >= 3` `rare_pair` haplotypes outperform single-SNP baselines fitted on the exact same `catalog` markers (`BestConstitSNP`, `AdditiveSNP`, and density/recombination/MAF-matched single SNPs) at predicting ancestry-, assay-, and coverage-adjusted held-out temporal trajectories across untouched genotypes (`clean`), `1.0%` symmetric genotyping error (`err_1.0%`), and `50%` random marker masking (`mask_50%`)?
   - **S2b (Frequency-invariant cis-coupling retention at rising sweeps):** Under neutral evolution, loosely linked `1–2.5 cM` combinations decay steadily by recombination (`−51.7%` in `BIOGRAPHIES.md`). Using an exact 4-state latent binary cis-coupling model whose log-odds coupling parameter `J_AB` is invariant to marginal allele frequency, do `catalog`-nominated rising `local_combination`s (and separately, `local_combination`s overlapping canonical sweeps) retain or tighten held-out `PC10`-adjusted cis coupling `ΔJ_AB = J_AB(Late) − J_AB(Early)` relative to `cM`-span-, `1240K`-density-, and `cM/Mb`-matched non-rising `local_combination`s?
3. **Module S3 (Genome-wide cis-hitchhiking and two-copy homozygote phase-pinning):** Generalizing the *EPAS1–TMEM247* two-copy design across all `935` `local_combination`s (disjoint first vs. last component windows) and all `m >= 4`, `span >= 50 kb` `rare_pair` clusters (disjoint Left vs. Right marker halves separated by `>= 20 kb`), which loci show reproducible `PC10`-adjusted cross-block prediction (`ΔLL_cis > 0`) on held-out connected-component representatives, persistent cross-block sharing across `>= 2,000` years, and **monotonic two-copy homozygote phase-pinning** (`E[Right | P(Z_Left=2) >= 0.80] > E[Right | P(Z_Left=1) >= 0.80] > E[Right | P(Z_Left=0) >= 0.80]`, computed strictly from Left markers alone)?
4. **Module S4 (Confound decomposition and `K = 2` divergent-locus audit):**
   - Quantify the exact share of genome-wide variance (`R²`) in `rare_pair` cluster size/pair count and `local_combination` coupling explained by `log(tv_density)`, `log(local cM/Mb)`, `pericentromeric` status, and `mean_ref_MAF`, and report confound-residualized outlier rankings across all `3,131` clusters and `935` `local_combination`s.
   - Audit all `73` bridged `K = 2` rare clusters on held-out representatives to separate genuine mutually exclusive divergent haplotypes (negative `PC10`-adjusted correlation `r(h1, h2) < 0`, bounded diploid compound-heterozygote ratio, and regional/temporal divergence) from redundant splits of a single haplotype.

## Pinned public inputs and strict split isolation

All analyses run read-only on the frozen public archive via `pattern_atlas.research.inputs.load_catalog`:

- **Catalog store (`atlas-catalog`):** `store/manifest.json` SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`.
- **Genetic Networks collection:** `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`.
- **Genotype bundle (Tàrrega-inclusive):** `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`.
- **Discovery toolkit:** revision `ffe1594e551a1f5f306ce1114f6decdd2987febe` (`adaptive_kinship 0.5.0`, `genetic_kinship 0.2.6`, `genetic_network 0.9.0`).

### Connected-component sampling units

Following `MINI_Y_DESIGN.md` and `pattern-atlas-utility` Guardrail #4, unite all measured links, pedigree arms (`pedigrees.jsonl`), reviewed relationships (`relationships.tsv`, including disputed links), and nuclear families via `pattern_atlas.adapters.discovery.related_components`, selecting the lexically smallest `master_id` per component:

- **Local pattern fitting (`catalog`, `8,273` dated individuals):** Fits all frozen `TwoCopyModel` (`fit_rare_cluster`, `fit_short_ld_two_copy`) and `ChainModel` (`fit_chain_model`) parameters, matching the frozen catalog definitions.
- **Discovery nominations & baselines (`cat_cc`, `7,999` connected-component representatives; `WestEurasia = 5,601` [`2,692` `< 0 CE` / `2,909` `>= 0 CE`], `EastEurasia_CentralAsia = 1,379`, `Americas = 692`, `Africa = 169`, `Oceania = 158`):** Nominates all rising/falling trajectories, single-SNP weights (`BestConstitSNP`, `AdditiveSNP`), `M_0` ancestry covariates, and cross-block `J_AB` models.
- **Primary held-out validation (`held_cc`, `2,530` connected-component representatives in `reference + fit` with ZERO members in `catalog`; `WestEurasia = 1,798` [`890` `< 0 CE` / `908` `>= 0 CE`], `EastEurasia_CentralAsia = 407`, `Americas = 230`, `Oceania = 63`, `Africa = 32`):** Primary out-of-sample evaluation split for all modules.
- **Strict non-reference replication (`fit_cc`, `587` connected-component representatives in `fit` with ZERO members in `catalog` or `reference`; `WestEurasia = 415` [`229` `< 0 CE` / `186` `>= 0 CE`]):** Independent replication split free of reference MAF selection.
- **LOCO ancestry controls:** Fit `10`-PC chromosome-excluding ridge PCA models (`fit_loco_pca_suite`) strictly on `reference` (`2,069` individuals) and project all `13,152` individuals, pairing `LOCO PC1..PC10` with assay indicators (`1240k`, `Shotgun`, `Twist`, `Other`) and per-pattern marker call fraction (`cf`).

Note that underlying `short_ld` templates, `rare_pair` vertices, and `local_combination` vertices in `atlas-catalog` were originally ascertained on `catalog` across all eras. Split isolation protects against family/component overfitting and post-selection bias in every trajectory, coupling, and phase-pinning test; original catalog ascertainment is retained in all interpretations.

## Pre-registered external selection & archaic-introgression benchmarks (Module S1)

All coordinates are exact Ensembl GRCh37 gene intervals padded by `±100 kb` (`±150 kb` sensitivity check logged) to capture immediate cis-regulatory and flanking linkage while remaining tight enough for matched null resampling. Loci overlapping the two `atlas-catalog` masked structural regions (`chr6:25–35 Mb` MHC and `chr8:7–13 Mb` inversion, e.g. `HFE`, `HLA`) are excluded a priori and logged in the exclusion ledger.

### Tier A — Canonical literature benchmark (`50` unmasked loci, partially inspected in scoping)

- **Holocene / regional selective sweeps (`32` loci):** `LCT/MCM6` (`chr2:136.55–136.63 Mb`), `SLC24A5` (`chr15:48.41–48.43 Mb`), `SLC45A2` (`chr5:33.94–33.98 Mb`), `HERC2/OCA2` (`chr15:28.00–28.57 Mb`), `FADS1/2` (`chr11:61.56–61.63 Mb`), `5q31/SLC22A4/5/IRF1` (`chr5:131.63–131.83 Mb`), `TLR1/6/10` (`chr4:38.77–38.86 Mb`), `TYR` (`chr11:88.91–89.03 Mb`), `KITLG` (`chr12:88.89–88.97 Mb`), `IRF4` (`chr6:0.39–0.41 Mb`), `ASIP` (`chr20:32.78–32.86 Mb`), `TYRP1` (`chr9:12.69–12.71 Mb`), `SH2B3/ALDH2` (`chr12:111.84–112.25 Mb`), `CYP3A4/5` (`chr7:99.25–99.38 Mb`), `ERAP1/2` (`chr5:96.10–96.26 Mb`), `FUT2` (`chr19:49.20–49.21 Mb`), `ABO` (`chr9:136.13–136.15 Mb`), `TRPM8` (`chr2:234.83–234.93 Mb`), `SLC2A9` (`chr4:9.78–10.06 Mb`), `EDAR` (`chr2:109.51–109.61 Mb`), `ADH1B` (`chr4:100.23–100.24 Mb`), `ABCC11` (`chr16:48.20–48.28 Mb`), `EGLN1` (`chr1:231.50–231.56 Mb`), `DARC/ACKR1` (`chr1:159.17–159.18 Mb`), `HBB` (`chr11:5.25–5.25 Mb`), `FREM3/GYPA` (`chr4:144.50–145.06 Mb`), `APOL1` (`chr22:36.65–36.66 Mb`), `LARGE1` (`chr22:33.56–34.32 Mb`), `MFSD12` (`chr19:3.54–3.57 Mb`), `DDB1` (`chr11:61.07–61.11 Mb`), `CPT1A` (`chr11:68.52–68.61 Mb`), `CREBRF` (`chr5:172.48–172.57 Mb`).
- **Adaptive archaic introgression (`15` loci):** `EPAS1/TMEM247` (`chr2:46.52–46.71 Mb`), `MUC19/LRRK2` (`chr12:40.59–40.96 Mb`), `BNC2` (`chr9:16.41–16.87 Mb`), `OAS1/3` (`chr12:113.34–113.41 Mb`), `HYAL2` (`chr3:50.36–50.36 Mb`), `POU2F3` (`chr11:120.11–120.19 Mb`), `TBX15/WARS2` (`chr1:119.43–119.68 Mb`), `STAT2` (`chr12:56.74–56.75 Mb`), `TNFAIP3` (`chr6:138.19–138.20 Mb`), `SLC30A9` (`chr4:41.99–42.09 Mb`), `IFIH1` (`chr2:163.12–163.18 Mb`), `CCR5/LZTFL1` (`chr3:45.86–46.42 Mb`), `MC1R` (`chr16:89.98–89.99 Mb`), `SIPA1L2` (`chr1:232.53–232.70 Mb`), `PNPLA3` (`chr22:44.32–44.36 Mb`).
- **Deep balancing / structural / immune (`3` loci):** `GPHN` (`chr14:66.97–67.65 Mb`), `MAPT/17q21.31` (`chr17:43.97–44.11 Mb`), `SIGLEC12/6` (`chr19:51.99–52.04 Mb`).
- **Previously scoped disease/trait comparators (`8` loci included in Tier A-extended, excluded from Tier B):** `PTPN22`, `NOD2`, `IL23R`, `CTLA4`, `TYK2`, `APOE`, `GDF5`, `TSHR`.

### Tier B — Strictly uninspected external selection benchmark (`30` loci, zero scoping queries)

Published positive-selection, altitude, vitamin-D, lipid, pigmentation, and immunity loci (Mathieson et al. 2015, Grossman et al. 2013, Field et al. 2016, Racimo et al. 2015, Akbari et al. 2024) never queried during scoping:
`DHCR7/NADSYN1` (`chr11:71.14–71.24 Mb`), `TRPV6` (`chr7:142.57–142.58 Mb`), `PPARA` (`chr22:46.55–46.64 Mb`), `HMOX2` (`chr16:4.52–4.56 Mb`), `NAT2` (`chr8:18.25–18.26 Mb`), `GC` (`chr4:72.61–72.67 Mb`), `TLR5` (`chr1:223.28–223.32 Mb`), `APOBEC3B` (`chr22:39.38–39.39 Mb`), `CIITA/CLEC16A` (`chr16:10.97–11.28 Mb`), `G6PC2` (`chr2:169.76–169.77 Mb`), `PCSK9` (`chr1:55.51–55.53 Mb`), `TPCN2` (`chr11:68.82–68.86 Mb`), `CASP12` (`chr11:104.76–104.77 Mb`), `SPINK5` (`chr5:147.41–147.52 Mb`), `PCDH15` (`chr10:55.56–57.39 Mb`), `SYT1` (`chr12:79.26–79.85 Mb`), `GCH1` (`chr14:55.31–55.37 Mb`), `DTNBP1` (`chr6:15.52–15.66 Mb`), `TCF7L2` (`chr10:114.71–114.93 Mb`), `FTO` (`chr16:53.74–54.16 Mb`), `APOA5` (`chr11:116.66–116.66 Mb`), `EDARADD` (`chr1:236.51–236.65 Mb`), `CYP2R1` (`chr11:14.90–14.91 Mb`), `LPP` (`chr3:187.87–188.61 Mb`), `CTSH` (`chr15:79.21–79.24 Mb`), `PRDM9` (`chr5:23.51–23.53 Mb`), `KCNQ1` (`chr11:2.47–2.87 Mb`), `BMP3` (`chr4:81.95–81.98 Mb`), `HERC1` (`chr15:63.90–64.13 Mb`), `SLC22A1` (`chr6:160.54–160.58 Mb`) (`30` distinct intervals representing `32` genes with `DHCR7/NADSYN1` and `CIITA/CLEC16A` merged).

### Matched genomic null resampling (Module S1)

Tile all `22` unmasked autosomes into non-overlapping `500 kb` genomic bins (`~5,200` autosomal bins with `>= 5` transversions). For every bin, compute:
- `tv_per_100kb`: density of eligible `1240K` transversions per `100 kb` (via `load_marker_axes`),
- `cm_per_mb`: local genetic-map recombination rate across the bin (`ΔcM / ΔMb`),
- `pericentromeric`: `1` if within `3.0 Mb` of GRCh37 centromere boundaries (matching Study 73), else `0`.

Assign each bin to a stratum `(pericentromeric, tv_density_quintile, cm_per_mb_quintile)`. For each locus set (**All**, **Tier A**, **Tier B uninspected**, and **Tier A excluding `EPAS1`**), map its intervals to overlapping `500 kb` bins and draw **`999` stratified matched null bin-sets** matching exact bin count per stratum (without overlap with Tier A or Tier B loci). Compare observed vs. matched-null means for:
1. Fraction of bins overlapped by `>= 1` `local_combination`, and max `local_combination` `min_z` and held-out `|t_held|` in `WestEurasia`,
2. Fraction of bins overlapped by `>= 1` `m >= 3` `rare_pair` cluster, max cluster marker count `n_markers`, max cluster pair count `n_pairs`, and `K = 2` bridged-cluster incidence.

**Decision rule (`S1`):** Declare confound-adjusted biological enrichment on a tier only if at least one `local_combination` metric OR one `rare_pair` metric clears matched-stratum one-sided `p <= 0.01` (with `999` draws, minimum `p = 0.001`) AND remains positive (`p <= 0.05`) on **Tier B (strictly uninspected)**.

## Mathematical definitions & pre-registered decision gates (Modules S2–S4)

### Module S2a: Multi-locus temporal trajectories vs. single-SNP baselines

Evaluate all `935` `local_combination`s and all `m >= 3` `rare_pair` haplotypes (`1,134` haplotypes) within **`WestEurasia`** (`cat_cc = 5,601`, `held_cc = 1,798`, `fit_cc = 415`; plus **`EastEurasia_CentralAsia`** as secondary comparator) under three noise regimes applied identically to all genotype arrays:
- `clean`: untouched ancient pseudohaploid calls,
- `err_1.0%`: `1.0%` symmetric allele flip (deterministic per-chromosome SHA-256 seed),
- `mask_50%`: `50%` random masking of observed genotypes on held-out individuals (deterministic seed).

For each pattern $p$, fit strictly on `cat_cc` its ancestry-, assay-, and coverage-adjusted temporal regression (`y` on standardized `mean_ce` given `LOCO PC1..PC10`, assay dummies, and per-pattern call fraction `cf`) and compare four predictors built strictly on the **exact same marker set** and evaluated on **`held_cc`** and **`fit_cc`**:
1. **`Pattern`:** Two-copy posterior `P(Z >= 1 | x)` (`local_combination` chain posterior or `rare_pair` cluster posterior).
2. **`BestConstitSNP`:** The single constituent SNP inside pattern $p$ with the largest `|t_cat|` in `cat_cc` (evaluated on `held_cc` / `fit_cc` using its own callability mask).
3. **`AdditiveSNP`:** A ridge-penalized (`λ = 10.0`) linear combination of the exact same constituent SNPs' centered calls (missing imputed to `0` with per-person call fraction `cf` included), fitted strictly on `cat_cc` to predict `mean_ce` residualized on `LOCO PC1..PC10 + assay`, then evaluated out-of-sample on `held_cc` / `fit_cc`.
4. **`MatchedSingleSNP`:** One single autosomal transversion on the same chromosome outside all `rare_pair` clusters matched 1-to-1 on `(ref_MAF, local tv_density, local cM/Mb)` to the pattern's constituent median.

Compare across `cat_cc`-nominated movers (`BH-FDR < 0.05` and `|t_cat| >= 3.0`, evaluated separately for all movers and for rising movers `t_cat >= +3.0`) on:
- Held-out signed `t_held` in the `cat_cc`-nominated direction (`mean_signed_t_held`),
- Held-out replication rate (`same_sign` and one-sided `p < 0.05`),
- Paired Wilcoxon / block-clustered sign-flip difference `signed_t(Pattern) − signed_t(Baseline)` and held-out incremental variance explained `ΔR²(Pattern vs. Baseline)`!

**Decision rule (`S2a`):** Declare a multi-locus trajectory advantage over a single-SNP baseline in a regime (`clean`, `err_1.0%`, or `mask_50%`) only if (i) `mean(signed_t_Pattern − signed_t_Baseline) > 0` with `999`-draw chromosome-block sign-flip `p <= 0.01` on `held_cc`, (ii) same positive sign on `fit_cc` (`p <= 0.05`), and (iii) replication rate at one-sided `p < 0.05` does not trail the baseline.

### Module S2b: Frequency-invariant cis-coupling retention under selective sweeps (Primary uninspected test)

For every `local_combination` (`935` combinations), define its two disjoint endpoint blocks `A` (first `short_ld` window) and `B` (last `short_ld` window). Using the exact two-copy window posteriors `p_iA`, `p_iB` and unconditional carrier priors `π_A`, `π_B`, recover exact per-locus observation log-likelihood ratios `ℓ_iA`, `ℓ_iB` (`0` when missing).
Within each time period — **`Early` (`mean_ce < 0 CE`)** and **`Late` (`mean_ce >= 0 CE`)** inside `WestEurasia` (`cat_cc`: `2,692 / 2,909`; `held_cc`: `890 / 908`; `fit_cc`: `229 / 186`) — fit:
1. Exact 1-locus marginal-likelihood priors `η_iA(h)`, `η_iB(h)` controlling for `LOCO PC1..PC10 + assay + global_cov` strictly on `cat_cc`,
2. Exact 4-state latent binary cis-coupling model over `(g_A, g_B) ∈ {0, 1}^2`:
   $$\log q_i(g_A, g_B; \delta_A, \delta_B, J_{AB}) = (\eta_{iA} + \delta_A) g_A + (\eta_{iB} + \delta_B) g_B + J_{AB} g_A g_B - \log Z_i$$
   with symmetric L2 penalty `λ = 1.0`, yielding:
   - Marginal-frequency-invariant cis log-odds coupling `J_AB(Early)` and `J_AB(Late)` estimated directly on `held_cc` (holding `cat_cc`-fitted `η` fixed, and separately using `cat_cc`-fitted `J` evaluated on `held_cc`),
   - Exact held-out cis-coupling change **`ΔJ_AB = J_AB(Late) − J_AB(Early)`**,
   - Exact per-person held-out cis predictive gain **`ΔLL_cis(h) = [LL_held(M_pair) − LL_held(M_0)] / N_joint(h)`**.

**Pre-registered comparison (`S2b`):** Partition `local_combination`s eligible in both `Early` and `Late` (`>= 40` jointly observed `held_cc` individuals and `>= 5` expected carriers at both `A` and `B` in each period) by `cat_cc` temporal trajectory:
- **Rising group (`cat_cc` `t_cat >= +2.0`):** candidate sweeping combinations,
- **Falling group (`cat_cc` `t_cat <= -2.0`):** candidate receding/replaced combinations,
- **Sweep-overlapping group:** combinations overlapping Tier A or Tier B published sweeps,
- **Matched neutral comparators:** for every rising (or sweep-overlapping) combination, match non-rising combinations (`|t_cat| < 1.5`, outside Tier A/B) on `cM` span (`±0.5 cM`), `local cM/Mb` quartile, and `tv_density` quartile (`999` stratified matched resamples).

**Decision rule (`S2b`):** Declare sweep-specific cis-coupling retention beyond recombination decay only if (i) `median/mean ΔJ_AB(Rising) > ΔJ_AB(MatchedNeutral)` with matched-permutation one-sided `p <= 0.05` on `held_cc`, (ii) the same sign holds on `fit_cc` (and on continuous `mean_ce` slope of `ΔLL_cis`), and (iii) the difference persists when controlling for early coupling `J_AB(Early)` and `span_cm`. Report both positive and negative outcomes in full, including `ΔJ_AB` for named canonical sweeps (`5q31`, `LCT–THSD7B`, `EDAR–LIMS1`, `EPAS1–TMEM247`, `MUC19–LRRK2`, `SLC24A5`, `BNC2`).

### Module S3: Systematic disjoint cis-hitchhiking and `Z = 2` homozygote phase-pinning

Across all `935` `local_combination`s (Part `0` vs. Part `-1`) and all `m >= 4`, `span >= 50 kb` `rare_pair` clusters whose markers admit a clean physical split into disjoint Left (`>= 2` markers) and Right (`>= 2` markers) sub-blocks separated by `>= 20 kb`:

1. **Disjoint cross-block cis prediction (`ΔLL_cis`):** Fit the 4-state `PC10`-adjusted cis coupling model `J_LR` strictly on `cat_cc`, then evaluate `ΔLL_cis = LL_held(M_pair^cat) − LL_held(M_0^cat)` and held-out `J_LR_held` on `held_cc` and `fit_cc`. Require `ΔLL_cis(held_cc) > 0`, `ΔLL_cis(fit_cc) > 0`, and `J_LR_held > 0` (`z_J_held >= 2.5`) for individual replication.
2. **Two-copy homozygote phase-pinning (generalizing *EPAS1* Zongri `Z = 2`):** Using **Left-block markers alone**, compute exact diploid posteriors `(P(Z_L=0), P(Z_L=1), P(Z_L=2))` from `two_copy_posterior` on `held_cc` (and `catalog` separately for carrier dossiers). Because a `4`-marker pseudohaploid rare sub-block has maximum homozygote-vs.-heterozygote Bayes factor `2^4 = 16` (capping hard `P(Z_L = 2)` below `0.80` at low frequencies), evaluate both:
   - **Exact posterior-weighted dosage expectations** `wmean_k = sum_i P(Z_{iL}=k) r_{iR} / sum_i P(Z_{iL}=k)` where `r_{iR}` is the `PC10`-residualized expected Right-block diploid copy count `E[Z_R] = P(Z_R=1) + 2 P(Z_R=2)` (preventing saturation at `1.0` on multi-hundred-SNP `short_ld` windows) across every locus with effective posterior mass `mass_z2 >= 2.0`, `mass_z1 >= 5.0`, and `mass_z0 >= 10.0` on `held_cc`, and
   - **Strict hard-thresholded homozygotes** (`n_z2 >= 3` at `P(Z_L=2) >= 0.80`, `n_z1 >= 5`, `n_z0 >= 20`, directly applicable to `local_combination` windows and dense `m_Left >= 6` rare clusters).
   Test across all eligible loci whether `wmean_z2 > wmean_z1 > wmean_z0` (and hard `mean_z2 > mean_z1 > mean_z0`) via chromosome-block sign-flip (`p <= 0.01`), and report individual loci where `Z_L = 2` homozygotes pin Right-block cis alleles across `>= 2,000` years.

### Module S4: Confound decomposition and `K = 2` divergent-haplotype audit

1. **Confound regression (`3,131` rare clusters and `935` `local_combination`s):** Regress `log(1 + n_pairs)`, `log(n_markers)`, `log(span_bp)`, and `local_combination min_z` on `[log(tv_per_100kb), log(cm_per_mb), pericentromeric, mean_ref_MAF]`. Report exact `R²`, standardized partial slopes, and the top `25` confound-residualized outliers (`z_resid`) alongside where canonical loci (`EPAS1`, `MUC19`, `GPHN`, `LCT–THSD7B`, `5q31`, `EDAR`, `CYP3A`, `SIGLEC12`, `MC1R`, `PTPRT`, `SLC2A9`, `ADAMTS17`) rank before vs. after confound removal.
2. **`K = 2` bridged-cluster exclusivity audit (`73` clusters):** On `held_cc` (and `fit_cc`), for every `K = 2` cluster (`h1`, `h2`), compute:
   - `PC10`-adjusted correlation `r_pc10(h1, h2)` between `P(Z_h1 >= 1)` and `P(Z_h2 >= 1)`,
   - Compound-heterozygote ratio `obs_h1h2 / exp_h1h2` from the exact `3 × 3` two-copy posterior `gamma[:, 1, 2] + gamma[:, 2, 1]` vs. independent expectation `2 * pi_h1 * pi_h2`,
   - Regional divergence (whether `:h1` and `:h2` peak in distinct macro-regions or hold disjoint country distributions on `held_cc`).
   Classify each of the `73` clusters into `divergent_exclusive` (`r_pc10 < 0` or distinct held-out peak regions with `< 10%` overlap), `nested_or_cooccurring` (`r_pc10 > +0.15`), or `sparse_unpowered`.

## Synthetic verification, runtime discipline, and determinism

1. **Planted-truth unit tests (`tests/test_sweeps.py`) before empirical scoring:**
   - **Null 1 (Neutral drift + recombination decay):** Verify `ΔJ_AB < 0` on neutral decaying cis blocks and zero false-positive `S2b` sweep retention.
   - **Null 2 (Marginal frequency rise at constant `J_AB`):** Confirm that our exact 4-state `J_AB` estimator stays invariant (`ΔJ_AB ≈ 0`) when marginal allele frequencies double at constant `J_AB`, whereas naive `mean(dll_i)` shifts positively.
   - **Null 3 (Bait-density + recombination-desert simulation):** Verify that `S1` stratified matching and `S4` confound regression remove pure bait-density and recombination-desert false positives.
   - **Positive 1 (Planted selective sweep with cis hitchhiking):** Confirm `Pattern` beats `BestConstitSNP` under `1%` error and `50%` masking, and `S2b` detects `ΔJ_AB > 0` relative to matched neutral blocks.
   - **Positive 2 (Planted `Z = 2` homozygote phase-pinning):** Confirm exact recovery of `E[Right | Z_L=2] > E[Right | Z_L=1] > E[Right | Z_L=0]` on pseudohaploid draws with zero leakage between Left and Right markers.
   - **Positive 3 (Planted `K = 2` exclusive vs. redundant split):** Confirm `S4` separates truly mutually exclusive `K = 2` haplotypes (`r_pc10 < 0`) from redundant noisy splits (`r_pc10 > 0`).
2. **Pilot timing & deterministic replay:** Time a `3`-chromosome pilot (`--chroms 2,5,22`) first; then run the full 22-chromosome audit twice with different worker counts (`--workers 6` and `--workers 4`, `OPENBLAS_NUM_THREADS=1`, `-W error`) into fresh directories and verify byte-identical canonical JSON (`cmp` exit `0`). Embed the SHA-256 digest of this design file (`SWEEPS_DESIGN.md`) and all pinned inputs in `audits/sweeps.json`. Keep `atlas-catalog`, `studies/`, and package version (`0.1.0`) unchanged.
