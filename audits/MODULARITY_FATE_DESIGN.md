# Prospective Modularity, Fragmentation, and Partner Reuse

## Primary questions and regime separation

This study tests whether the internal organization of an early genetic pattern predicts how that pattern evolves in later periods, and whether surviving fragments of dissolving combinations subsequently form new associations. Because physical linkage along a chromosome (`cis`) and demographic co-occurrence across unlinked chromosomes (`trans`) obey different evolutionary mechanisms, the design evaluates both regimes in parallel under matched split isolation and controls rather than pooling them.

1. **Modularity-to-fate (`Q1`).** Measured strictly in early discovery families (`H0–H1`, before `−1000` astronomical years), does internal pattern organization—pairwise coupling strength, sub-module co-membership, and triangle support—predict which edges hold versus dissolve in held-out later families (`H2–H4`, `−1000` onward) beyond baseline physical or demographic predictors?
2. **Prospective fragment alignment (`Q2`).** When an enclosing pattern's internal coupling weakens or varies across time, do its held-out late sub-blocks align with subpatterns identified strictly from early discovery families, beyond size-matched random partitions?
3. **Post-dissolution partner reuse (`Q3`).** Do the surviving parts of dissolving early combinations acquire elevated held-out coupling with new partners in later periods compared with matched parts from stable combinations?

## Inputs, sampling units, and split isolation

All analyses operate read-only on the frozen working catalog (`atlas-catalog`, manifest SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`), the Genetic Networks collection (`5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`), the Tàrrega-inclusive genotype bundle (`8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`), and the frozen self-nesting hierarchy (`audits/hierarchical.json`, SHA-256 `c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168`).

- **Sampling unit:** Deduplicated nuclear-family representatives across five horizons (`H0`: `< −3000`, `H1`: `−3000..−1001`, `H2`: `−1000..−1`, `H3`: `0..999`, `H4`: `>= 1000`), split into early (`H0–H1`) and late (`H2–H4`).
- **Role isolation:** All early modularity scores, early spectral bipartitions, and `LOCO PC1..PC10` residual models are fit strictly on `catalog` families (`8,273` individuals; `2,683` early `H0–H1` family reps globally). Held-out fate, fragment alignment, and partner reuse are evaluated strictly on `heldout_all` (`3,915` `fit + reference` family reps) and replicated on strict `fit_only` (`1,853` `fit` reps).
- **Pre-existing template caveat:** Catalog `short_ld` templates, `rare_pair` clusters, and `local_combination` vertices were originally built on all `catalog` families, and `hierarchical.json` nodes were nominated on `catalog` across all horizons. Here, all *internal organization features* (`zeta_early_cat`, early bipartitions, triangle cohesion) use strictly `catalog` `H0–H1` observations, and all outcomes use strictly disjoint held-out families. This caveat is retained alongside every interpretation.

## Module M1 (`cis`): Physical modularity, cis fragmentation, and new flanking partners

### M1a. Does early `cis` modularity predict later edge survival beyond genetic map distance?

- **Objects:**
  1. All unmasked adjacent edges inside `atlas-catalog`'s `local_combination` chains (excluding `chr6` MHC and `chr8p23` inversion regions).
  2. All non-overlapping contiguous `4`-window unmasked `short_ld` blocks along the same chromosome arm (`adjacent gap <= 2.5 cM`, total span `<= 6.0 cM`), using each window's leading template (`rank 0`) so each block contributes `6` internal pairs (`(0,1), (1,2), (2,3)` adjacent; `(0,2), (1,3), (0,3)` non-adjacent).
- **Early predictors (strictly `catalog` `H0–H1`, `LOCO PC1..PC10` + assay + coverage adjusted):**
  - `zeta_early_cat`: early Fisher-z correlation (`atanh(r)`) between the two parts' two-copy carrier posteriors.
  - `tri_early_cat` (for `4`-window blocks): mean `min(zeta(u, w), zeta(v, w))` across the other two windows `w` in the block.
  - `same_early_subblock` (for `4`-window blocks): indicator that `(u, v)` fall on the same side of the `2+2` early bipartition maximizing within-pair early `zeta_early_cat` sum (`AB|CD`, `AC|BD`, or `AD|BC`).
- **Held-out outcomes (`heldout_all` and `fit_only`, `WestEurasia PC10` and `Global PC10`):**
  - Late coupling `zeta_late_held` (`H2–H4`), coupling change `delta_zeta = zeta_late_held − zeta_early_held`, standardized transition `Z_Δζ`, and binary dissolution (`Z_Δζ <= −2.5`, requiring `>= 8.0` Kish effective positive carriers in both `H0–H1` and `H2–H4`).
- **Required baseline:** Genetic map distance `gap_cm` (and `log1p(gap_cm)`), plus early carrier frequency `min(p_a, p_b)` and `max(p_a, p_b)` from `catalog` `H0–H1`.
- **Primary test and decision rule:** Partial Spearman correlation and standardized OLS incremental `R²` (`ΔR²`) of `zeta_early_cat` (and, in `4`-window blocks, `same_early_subblock` and `tri_early_cat`) predicting `zeta_late_held` and `Z_Δζ` after residualizing on `gap_cm`, `log1p(gap_cm)`, `min(p)`, and `max(p)`. Compute block-clustered `999`-permutation `p`-values (permuting pairs within distance/block strata). Declare prospective predictive structure beyond physical map distance only if `ΔR² > 0`, permutation `p <= 0.01`, and the same sign replicates on strict `fit_only`.

### M1b. Prospective `cis` fragment alignment (`Q2`)

- **Objects:** Every `4`-window cis block powered in both `H0–H1` and `H2–H4` on `heldout_all` (`>= 8.0` effective carriers per window) whose late `H2–H4` `PC10` internal edges exhibit non-uniform survival (spread `max(zeta_late) − min(zeta_late) >= 0.10`).
- **Comparison:** Compare the early `2+2` partition discovered strictly on `catalog` `H0–H1` against the late `2+2` partition on `heldout_all` `H2–H4` (exact match rate across the `3` possible pairings and mean within-minus-cross `zeta_late` contrast).
- **Required baseline:** The fixed physical-order partition (`(0,1)|(2,3)`, adjacent windows paired). Report separately (i) all eligible blocks and (ii) the subset where the early learned partition *differs* from physical order (`(0,2)|(1,3)` or `(0,3)|(1,2)`), testing whether learned early modularity beats physical order (`exact binomial / 999 sign-flip permutation p <= 0.01`).

### M1c. Post-dissolution `cis` partner reuse (`Q3`)

- **Objects:** Every `short_ld` constituent vertex `u` belonging to an unmasked `local_combination` edge `(u, v)` that is carrier-powered (`>= 8.0` effective carriers in `H0–H1` and `H2–H4`) on `heldout_all` (`WestEurasia PC10` and `Global PC10`).
- **Group classification (anti-leakage):** To prevent outcome-selection bias on held-out individuals, classify edges `(u, v)` as **early-dissolving** (`Z_Δζ_cat <= −2.5`, `early_powered & late_powered`) versus **stable** (`|Z_Δζ_cat| < 1.5`, `z_early_cat >= 2.0`, `z_late_cat >= 2.0`) strictly using **`catalog`** (`H0–H1` -> `H2–H4`), and report held-out replication of those classes separately.
- **Candidate new partners:** For each constituent `u`, enumerate every *other* unmasked `short_ld` window `w` on the same chromosome arm within `0.25 <= |mid_cm(w) − mid_cm(u)| <= 5.0 cM` excluding `v` and any other part of the same `local_combination`, using `w`'s leading template (`rank 0`).
- **New-partner outcome (strictly on `heldout_all` and `fit_only`, `PC10`-adjusted):** For each pair `(u, w)` powered in both `H0–H1` and `H2–H4`, compute `z_early`, `z_late`, `zeta_early`, `zeta_late`, and `Z_Δζ(u, w)`. A **new partner gain** requires `z_early < 1.5`, `z_late >= 2.5`, and `Z_Δζ >= +2.5`. Also measure the continuous per-part summary `max_w Z_Δζ(u, w)` (and median top-`3` `Z_Δζ(u, w)`), controlling for the number of candidate neighbors `n_cand(u)`, carrier frequency `p_u`, and original edge gap `gap_cm(u, v)`.
- **Controls and decision rule:** Compare dissolving vs. stable parts via Mann–Whitney `U` / permutation test (`999` chromosome-stratified label swaps) and frequency-/neighbor-matched regression, alongside `19` stratified horizon permutations of the `heldout_all` timeline. Declare elevated post-dissolution partner reuse only if dissolving parts exceed both stable parts (`p <= 0.01`, positive difference replicating on `fit_only`) and the `19`-permutation horizon null (`p <= 0.05`).

## Module M2 (`trans`): Cross-chromosome modularity, edge survival, and new partners

### M2a. Early internal modularity predicting cross-chromosome edge survival (`Q1`)

- **Objects:** Persistent multi-chromosome patterns (`breadth L >= 6`, `STRONG_EVIDENCE`, `all_epochs` or `multi_epoch`) from `Global_PoolM_TrackB`, `Global_PoolR_TrackB`, `WestEurasia_PoolM_TrackB`, and `WestEurasia_PoolR_TrackB` in `hierarchical.json`. Evaluate **both**:
  1. **Deduplicated unique cross-chromosome locus pairs `(u, v)`** per scope (`Global`, `WestEurasia`) so overlapping enclosing nodes never double-count the same pair.
  2. **Within-parent modularity contrasts** across every persistent `L >= 8` parent `P` (one summary per parent, paired across parents).
- **Early predictors (strictly `catalog` `H0–H1`):**
  - `zeta_early_cat_raw` and `zeta_early_cat_pc10`.
  - Within each parent `P`: `same_early_module(u, v)` from spectral `two_means_1d` bipartition of `P`'s `catalog` `H0–H1` centered affinity matrix (both raw and `PC10`), and triangle cohesion `tri_early_cat(u, v)`.
- **Held-out outcomes (`heldout_all` and `fit_only` across three control tiers):**
  - `Tier 1` (unmatched), `Tier 2` (fixed-geography continuous panels in `Global` / continuous countries in `WestEurasia` using `compute_region_matched_weights`), and `Tier 3` (`LOCO PC1..PC10`).
  - Outcomes: `zeta_late_held`, `delta_zeta`, `Z_Δζ`, and binary dissolution (`Z_Δζ <= −2.5`, both horizons powered `>= 8.0` effective carriers).
- **Required baseline covariates:** Early `catalog` carrier frequencies `min(p_u, p_v)`, `max(p_u, p_v)`, early `PC10` variance fraction `mean(R²_pc10(u), R²_pc10(v))`, and constituent tier indicators (`rare_pair`, `local_combination`, `short_ld`).
- **Decision rule:** Report raw and covariate-adjusted partial Spearman / OLS `ΔR²` for predicting `zeta_late_held` and `Z_Δζ`, plus within-parent paired Wilcoxon / sign-flip tests (`999` permutations) comparing `same_early_module = 1` vs. `0` edges on `Tier 2` and `Tier 3`. Separate positive results on `Tier 2` (fixed-geography demographic continuity) from `Tier 3` (residual coupling beyond `PC10`).

### M2b. Prospective `trans` fragment alignment (`Q2`)

- **Objects:** Every persistent `L >= 8` parent `P` powered in both `H0–H1` and `H2–H4` on `heldout_all` (`Tier 2` fixed-geography and `Tier 3` `PC10`).
- **Test:** Compute the early spectral `2`-way bipartition `(E_L, E_R)` strictly from `catalog` `H0–H1` (raw for `Tier 2`; `PC10` for `Tier 3`), and compare it against the held-out late spectral bipartition `(L_L, L_R)` from `heldout_all` `H2–H4` via **Adjusted Rand Index (ARI)** and the held-out late within-minus-cross coupling contrast `Δζ_late(E_L, E_R)`. Compare against `999` random size-matched partitions of `P`. Report explicit dossiers for the landmark patterns `hpat_e7a7b55f1bc9` (enclosing `hpat_a23560e85d63`), `hpat_47457fdc7b69` (replicated West Eurasian hunter-gatherer dissolution), and `hpat_685c92bd9ef3` (`WestEurasia` `H3` concentration).

### M2c. Cross-chromosome post-dissolution partner reuse (`Q3`)

- **Objects:** All constituents belonging to `catalog`-dissolving cross-chromosome edges (`Z_Δζ_cat <= −2.5`, both horizons powered, under `Tier 2` fixed-geography and `Tier 3` `PC10`) versus matched stable constituents (`|Z_Δζ_cat| < 1.5`), plus dedicated dossiers for the two halves of `hpat_47457fdc7b69` (`chr 7, 8, 13, 14, 15` and `chr 4, 5, 10, 11, 12, 18, 22`) and `hpat_a23560e85d63` (`chr 5, 6, 7, 12`).
- **New-partner criterion:** Any cross-chromosome constituent `w` in the same pool (`Pool M`) on a chromosome absent from the fragment's original parent that satisfies `z_early_held < 1.5`, `z_late_held >= 2.5`, `Z_Δζ_held >= +2.5`, AND branch separation `|zeta_late_held(w, dropped_partner)| <= 0.60 * zeta_late_held(u, w)` (excluding proxy swaps along the same cline). Compare observed counts against `19` stratified horizon permutations (`p <= 0.05`) and strict `fit_only` sign replication.

## Stopping, abstention, and verification rules

- **Synthetic unit tests before empirical scoring:** Test every pure model helper in `pattern_atlas/models/modularity.py` on planted-truth synthetic data (known `2+2` sub-blocks with recombination decay, pure genetic-distance decay with zero residual modularity, planted post-dissolution partner swap, and null independent draws) before touching empirical genotypes.
- **Count every abstention:** Record total candidates, unpowered early/late exclusions, and failed covariate/variance cells for every module; never silently drop underpowered loci or parents.
- **Determinism and provenance:** Embed the SHA-256 digest of this design file and all pinned data inputs in `audits/modularity_fate.json`. Run twice on fresh output directories with two different worker counts (`--workers 12` and `--workers 8`) and require byte-identical canonical JSON (`cmp` exit `0`).
