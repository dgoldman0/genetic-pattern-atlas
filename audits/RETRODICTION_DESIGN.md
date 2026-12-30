# Symmetric Forward-versus-Backward Structure Retrodiction

## Primary question

Can the internal correlation or linkage-disequilibrium structure of a late genetic pattern reconstruct which constituents were coupled earlier, and how does backward retrodiction compare against symmetric forward forecasting when sample size, geographic mix, and ancestry covariates are matched?

Earlier Atlas studies established two asymmetries that confound naive backward searches: ancient sample sizes are larger in recent horizons (`H3–H4`, `>= 0 CE`) than in early horizons (`H0–H1`, `< −1000 BCE`), and conditioning on intact late blocks turns ordinary recombination into apparent late assembly while hiding extinct sister branches. This study puts forward (`H0–H1 -> H3–H4`) and backward (`H3–H4 -> H0–H1`) inference on an exact, symmetric footing across both linked single-chromosome (`cis`) blocks and unlinked multi-chromosome (`trans`) constellations.

## Inputs, sampling units, and split isolation

All inputs are read-only and verified by SHA-256 digest: `atlas-catalog` (`91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`), collection `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`, genotype bundle `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`, `audits/hierarchical.json` (`c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168`), and `audits/evolution.json`.

- **Time endpoints:** Early window `E = H0–H1` (`< −1000` astronomical years) and late window `L = H3–H4` (`>= 0` astronomical years), leaving `H2` (`−1000..−1`) as a clean `1,000`-year buffer separating the two eras.
- **Role isolation:** Predictor matrices are always estimated strictly on **`catalog`** families (`2,683` early `E`, `4,176` late `L` globally). Target matrices are always evaluated strictly on disjoint **`heldout_all`** (`3,915` family reps) and strict **`fit_only`** (`1,853` family reps: `619` in `E`, `981` in `L`).
- **Sample-size parity control (mandatory):** Because `L` has `~1.56×` as many families as `E`, every primary metric is reported under **both**:
  1. **Natural sample sizes** (actual available `catalog` and held-out families in `E` and `L`), and
  2. **Matched sample sizes** (deterministically downsampling the larger era's `catalog` and held-out cohorts to exact parity `min(N_E, N_L)` within each scope/region stratum across `20` seeded draws, reporting the median and IQR across draws).

## Module R1 (`cis`): Multi-window block retrodiction and quartet topology

### R1a. Pair-level internal structure retrodiction (`cis`)

- **Objects:** All non-overlapping unmasked `4`-window `short_ld` blocks on the same chromosome arm (`adjacent gap <= 2.5 cM`, total span `<= 6.0 cM`; `6` internal pairs per block), using each window's leading template (`rank 0`), under both `WestEurasia PC10` and `Global PC10` (plus `raw` for contrast).
- **Symmetric tasks:**
  - **Backward (`L -> E`):** Rank the `6` internal pairs of each block by their `catalog` `H3–H4` `zeta_cat_L` (and separately by `zeta_cat_L` residualized on `gap_cm` and `log1p(gap_cm)` across blocks) to predict held-out `H0–H1` `zeta_held_E` and binary early coupling (`z_held_E >= 2.0`).
  - **Forward (`E -> L`):** Exact mirror—use `catalog` `H0–H1` `zeta_cat_E` (raw and distance-residualized) to predict held-out `H3–H4` `zeta_held_L` and `z_held_L >= 2.0`.
- **Metrics:**
  1. Pooled and within-block Spearman correlation `rho` between predictor `zeta` and target `zeta`.
  2. AUROC and top-1 pair accuracy for recovering the strongest held-out coupled pair in each block.
  3. **Distance-adjusted incremental correlation** (partial Spearman `rho` and `ΔR²` beyond `gap_cm` + `log1p(gap_cm)`), isolating genuine internal haplotype structure from physical genetic map distance.
  4. **Directional asymmetry `Δ_asym = metric(Forward) − metric(Backward)`** with paired block-bootstrap `95%` CI (`1,000` resamples) and two-sided sign-flip `p`-value.

### R1b. Does higher late `cis` LD identify older inner sub-blocks?

- **Objects:** Every `4`-window cis block (and every `3`-part unmasked `local_combination` chain) powered in both `E` and `L` where the three adjacent edges `(0,1), (1,2), (2,3)` have a decisive early winner (`z_held_E` gap `>= 1.0` between strongest and weakest adjacent edge).
- **Test:** Ask how often the edge with the highest late `catalog` `PC10`-adjusted coupling `zeta_cat_L` identifies the earliest-coupled adjacent edge (`argmax zeta_held_E`), compared against (a) choosing the shortest physical gap `argmin gap_cm`, and (b) choosing by residualized `zeta_cat_L | gap_cm`. Report exact `k/n` counts and paired McNemar / sign-flip `p`-values.

### R1c. Symmetric `4`-window quartet topology transfer on separate marker halves

- **Objects:** Eligible `4`-window cis blocks where every window has `>= 16` markers, splitting each window into disjoint contiguous left and right marker halves (`catalog` uses half 1, `fit_only` uses half 2) using `pattern_atlas.models.quartets` (`AB|CD`, `AC|BD`, `AD|BC`; nomination margin `>= 0.02`, minimum `80` complete families, `>= 8.0` effective positive deviations).
- **Test:** Compare backward quartet nomination (`catalog` `L` -> `fit_only` `E`) directly against forward quartet nomination (`catalog` `E` -> `fit_only` `L`), both overall and against the physical-order rule (`AB|CD`) and `16` within-stratum shuffled searches, under natural and sample-size-matched draws.

## Module R2 (`trans`): Multi-chromosome internal structure retrodiction

- **Objects:** All persistent `L >= 8` multi-chromosome patterns in `hierarchical.json` (`Global_PoolM_TrackB`, `Global_PoolR_TrackB`, `WestEurasia_PoolM_TrackB`, `WestEurasia_PoolR_TrackB`) plus the `28` named biographies from `evolution.json`. Evaluate both (i) **per-pattern summaries** (paired across unique patterns) and (ii) **deduplicated unique cross-chromosome pairs** per scope.
- **Control tiers:** `Tier 1` (unmatched), `Tier 2` (fixed-geography continuous panels in `Global` / continuous countries in `WestEurasia`), and `Tier 3` (`LOCO PC1..PC10`).
- **Symmetric tasks (`Backward L -> E` vs. `Forward E -> L`):**
  1. **Internal edge ordering:** Spearman `rho`, `R²`, and AUROC (predicting target `z >= 2.0`) from `catalog` source-era `zeta` to held-out target-era `zeta`, both raw and after residualizing on locus frequencies and `PC10` variance fraction.
  2. **Sub-block topology retrodiction:** Run spectral `two_means_1d` bipartition on the source-era `catalog` affinity matrix (`L` for backward; `E` for forward) and evaluate its **Adjusted Rand Index (ARI)** against the target-era held-out spectral bipartition and its **within-minus-cross target `zeta` contrast** (`Δζ_within_minus_cross`) against `999` random size-matched partitions.
  3. **Targeted regime contrast (worked dossiers):** Compare backward vs. forward retrodiction explicitly on:
     - `hpat_e7a7b55f1bc9` (stable worldwide `16`-chr pattern containing `hpat_a23560e85d63`),
     - `hpat_47457fdc7b69` (replicated dissolving `12`-chr West Eurasian hunter-gatherer core—testing whether late dissolution erases backward reconstructability!), and
     - `hpat_685c92bd9ef3` (`WestEurasia` `H3` concentration—testing how much of the early `8, 13, 22` triad is visible from late `H3–H4` internal structure).

## Stopping, decision, and verification rules

- **Pre-registered asymmetry threshold:** Declare a genuine directional asymmetry (`Forward != Backward`) in any regime only when the matched-sample-size difference `Δ_asym` has bootstrap `95%` CI excluding `0`, paired sign-flip `p <= 0.01`, and consistent direction on strict `fit_only`.
- **Null / negative calibration:** Verify on synthetic stationary vs. decaying-LD simulations in `tests/test_modularity.py` that stationary processes yield `Δ_asym ≈ 0` under matched sample sizes while asymmetric recombination decay yields non-zero directional divergence in the expected direction.
- **Abstentions and determinism:** Report all unpowered blocks, patterns, and pairs. Embed this design's SHA-256 digest and all input pins in `audits/retrodiction.json`, and verify byte-identical output across `--workers 12` and `--workers 8` (`cmp` exit `0`).
