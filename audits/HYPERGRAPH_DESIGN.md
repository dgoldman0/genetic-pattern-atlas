# Weighted Hypergraph Morphology and Higher-Order Coupling Across `cis` and `trans` Scales

## Primary questions and regime separation

The binary [topology study](TOPOLOGY.md) tested exact 4-vertex simplicial isomorphism across `28` pre-selected cross-chromosome biographies and found that hard posterior thresholds (`>= 0.80`) on opposite marker halves created an unpassable sparsity floor (`0/56`, with only five disjoint comparisons on one boundary), whereas full-marker presence/absence saturated at the ceiling (`54/56` vs. shuffle median `54`). Meanwhile, the [prospective modularity audit](MODULARITY_FATE.md) showed that continuous weighted coupling preserves strong `PC10`-adjusted internal structure along chromosomes (`cis`) while reflecting fixed-geography macro-demography and admixture turnover across unlinked chromosomes (`trans`).

This study replaces binary quartet isomorphism with an exact **weighted hypergraph** formulation over the frozen `atlas-catalog` (`13,152` dated individuals, `865` contiguous `4`-window `cis` blocks, `10` three-part `local_combination` chains, and all `35` persistent `WestEurasia` plus `324` persistent `Global` multi-chromosome constellations from `hierarchical.json`). It evaluates two separate biological questions under strict split isolation:

1. **Module H1 (`cis` linked hypergraphs):** Within linked multi-window blocks (`<= 6.0 cM`), does **higher-order (`3`-way) coupling strictly beyond all three pairwise LD couplings and `LOCO PC1..PC10`** improve held-out genotype prediction, predict late-era block coupling across millennia, and reveal how linked haplotype architectures transform under sample-size parity?
2. **Module H2 (`trans` continuously sampled regional transect & fine-scale higher-order geometry):** On the continuously sampled `WestEurasia` `16`-country Holocene transect under exact country-matched sample-size parity (with the `Global` `11`-panel continuous transect as a separate macro-geographic comparator), (a) how does multi-chromosome weighted hypergraph morphology track demographic stratification and admixture across fixed-geography (`Tier 2`) versus `PC10`-adjusted (`Tier 3`) regimes, and (b) does **3-way higher-order excess beyond pairwise coupling and `PC10`** detect discrete fine-scale social or sub-population clusters that smooth linear PCs absorb poorly—and how much survives escalation to `LOCO PC1..PC20` plus panel/country indicators (`Tier 4`)?

## Pinned public inputs and split isolation

All computations run read-only against the pinned public archive:

- **Catalog store (`atlas-catalog`):** `store/manifest.json` SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`.
- **Genetic Networks collection:** `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`.
- **Genotype bundle (Tàrrega-inclusive):** `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`.
- **Frozen hierarchy (`audits/hierarchical.json`):** SHA-256 `c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168`.
- **Discovery toolkit:** revision `ffe1594e551a1f5f306ce1114f6decdd2987febe` (`genetic_network 0.9.0`, `genetic_kinship 0.2.6`, `adaptive_kinship 0.5.0`).

**Sampling units and anti-leakage boundaries:**

- Every person is assigned to their atomic nuclear-family partition (`catalog` `8,273` individuals; `heldout_all` `3,915` deduplicated `reference + fit` family representatives; strict `fit_only` `1,853` deduplicated `fit` family representatives) and five astronomical-year horizons (`H0`: `< −3000`, `H1`: `−3000..−1001`, `H2`: `−1000..−1`, `H3`: `0..999`, `H4`: `>= 1000`), grouped into `Early (H0–H1)` and `Late (H2–H4)`.
- All per-horizon ancestry/assay/coverage baseline priors (`M_0`), pairwise log-linear models (`M_pair`), 3-way hyperedge models (`M_tri`), and early spectral partitions are fit **strictly on `catalog`**.
- All primary predictive gains (`ΔLL_pair`, `ΔLL_tri`), prospective fate evaluations, and replication checks are evaluated **strictly on `heldout_all`** and independently replicated on **`fit_only`**.
- **Catalog-ascertainment caveat:** Underlying `short_ld` templates, `rare_pair` clusters, `local_combination` vertices, and `hierarchical.json` definitions were originally nominated on `catalog` across all horizons. Split isolation here protects against family-level overfitting and post-selection bias in all higher-order parameters and temporal comparisons; original catalog ascertainment is retained in all interpretations.

## Exact 8-state latent binary hypergraph model

Raw third cumulants (`E[z_A z_B z_C]`) and linear regression interaction terms on skewed carrier probabilities (`p ∈ [0, 1]`) are non-zero even under purely pairwise dependence (`K = 0`) because marginal rarity creates skewness and logistic curvature. To isolate genuine 3-way interaction strictly beyond pairwise coupling and variable pseudohaploid coverage, this study uses an exact nested 8-state latent binary log-linear (Boltzmann / Ising + 3-body hyperedge) model over latent carrier states `g = (g_A, g_B, g_C) ∈ {0, 1}^3`.

1. **Per-locus observation log-likelihood ratio (`ℓ_ik`):** From each locus's frozen two-copy (or chain) posterior `p_ik` and its exact unconditional carrier prior `π_k^uncond = 1 − (1 − π_state)^2` (clipped to `[1e-5, 1 − 1e-5]` and `[1e-4, 1 − 1e-4]` respectively), recover the per-locus observation log-likelihood ratio `ℓ_ik = logit(p_ik) − logit(π_k^uncond)` when locus `k` is observed (`obs_ik = True`), and `ℓ_ik = 0` when missing (`obs_ik = False`). Unobserved loci contribute likelihood ratio `1` and zero bias.
2. **Exact 1-locus marginal-likelihood baseline (`M_0`):** For each locus `k` and horizon `h`, fit covariate weights `β_kh` strictly on `catalog` maximizing the exact 1-locus penalized marginal log-likelihood `Σ_i w_i log[(1 − σ(η_ik)) + σ(η_ik) exp(ℓ_ik)] − (λ_cov / 2) ||β_cov||²` with `λ_cov = 1.0` (`η_ik = β_0 + x_i^T β_cov`).
   - `Tier 2` (fixed-geography ancestry-inclusive): intercept-only per horizon (`x_i` empty), evaluated with geographic matching weights or equal-sample-size draws.
   - `Tier 3` (`LOCO PC1..PC10`): `x_i = [LOCO PC1..PC10, 3 assay dummies, global_cov]`, using the chromosome-specific LOCO covariates of locus `k`.
   - `Tier 4` (fine-deme diagnostic escalation in `trans`): `x_i = [LOCO PC1..PC20, 3 assay dummies, global_cov, panel_dummies]` (plus country indicators inside `WestEurasia`).
3. **Nested 8-state pairwise (`M_pair`) and 3-way hyperedge (`M_tri`) models:** Holding the `catalog`-fitted per-person baseline log-odds `(η_iA, η_iB, η_iC)` fixed, define over `g ∈ {0, 1}^3`:
   - `M_pair` (`6` parameters `θ = (δ_A, δ_B, δ_C, J_AB, J_BC, J_AC)`, `K_ABC = 0`):
     `log q_i(g; θ) = Σ_k (η_ik + δ_k) g_k + J_AB g_A g_B + J_BC g_B g_C + J_AC g_A g_C − log Z_i(θ)`.
   - `M_tri` (`7` parameters, adding `K_ABC`):
     adds `+ K_ABC g_A g_B g_C` to `log q_i(g; θ)`.
   Fit both models strictly on `catalog` via damped Newton–Raphson with symmetric L2 penalty `λ = 1.0` on all parameters. Under `K_ABC = 0`, `M_pair` is exact regardless of marginal rarity, pairwise strength, or variable ancient coverage. Positive `K_ABC > 0` captures **synergistic 3-way excess** (intact 3-locus blocks or discrete sub-clusters beyond pairwise); negative `K_ABC < 0` captures **exclusive / hollow-triangle repulsion** (pairwise overlaps whose triple joint carriage is depleted relative to pairwise expectations).
4. **Held-out predictive evaluation and independent replication:**
   - **Pairwise predictive gain:** `ΔLL_pair = LL_held(M_pair^cat) − LL_held(M_0^cat)`.
   - **Higher-order predictive gain:** `ΔLL_tri = LL_held(M_tri^cat) − LL_held(M_pair^cat)` (measured in nats; noise or overfitting reduces `ΔLL_tri <= 0`).
   - **Higher-order information share:** `HO_share = ΔLL_tri / (ΔLL_pair + ΔLL_tri)` whenever `ΔLL_pair + ΔLL_tri > 0`.
   - **Held-out score test and sign replication:** Freezing `η_ik`, fit `M_pair` on held-out individuals alone and compute the exact score statistic `z_K_held` for `K_ABC = 0` and penalized held-out estimate `K_held`, recording sign concordance `sign(K_cat) == sign(K_held)` and Spearman correlation `ρ(K_cat, K_held)`.
5. **Weighted hypergraph morphology summary:** On an `m`-node pattern with nonnegative pairwise edge weights `W_ij = max(0, J_ij)` (or `max(0, ζ_ij)`) and signed 3-way hyperedge weights `K_ijk`:
   - `cohesion`: mean positive pairwise weight `W_ij`.
   - `modularity_q`: Newman–Girvan weighted modularity `Q` of the spectral bipartition (`spectral_bipartition`).
   - `centralization`: scale-invariant Gini concentration of weighted node strengths `d_i = Σ_j W_ij` in `[0, 1]`.
   - `effective_rank`: normalized spectral effective rank `exp(H(λ̃)) / m` of the positive semidefinite normalized coupling matrix (`1 / m` for a rank-1 single block; `1` for uniform independent axes).
   - `synergy_k_pos` and `hollow_k_neg`: mean `max(0, K_ijk)` and mean `max(0, −K_ijk)` across eligible triples.

## Module H1 (`cis`): Linked higher-order coupling and haplotype morphology

- **Objects:**
  1. All `865` non-overlapping unmasked contiguous `4`-window `short_ld` blocks (`adjacent gap <= 2.5 cM`, `span <= 6.0 cM`, same chromosome arm, leading template `rank 0`), giving `3,460` ordered 3-window triples (`(0,1,2), (0,1,3), (0,2,3), (1,2,3)`).
  2. All `10` unmasked `3`-part `local_combination` triples in `atlas-catalog`, evaluated separately as a dedicated named census.
- **Strict `catalog`-only eligibility gate:** A triple enters evaluation only if `catalog` has `>= 80` jointly observed families and expected carrier count `Σ p_cat >= 8.0` at every one of the three loci in the relevant era window. Record total, eligible, and abstained triple counts explicitly.
- **H1a (Existence & magnitude of `cis` 3-way hyperedges, `Tier 3 PC10`):** Evaluate all eligible triples pooled across `H0–H4` (using per-horizon `M_0` priors `η_ik`) in `WestEurasia` and `Global`. Report total and per-triple `ΔLL_pair`, `ΔLL_tri`, `HO_share`, sign concordance `sign(K_cat) == sign(K_held)`, positive (`K > 0`) vs. negative (`K < 0`) counts, and a **well-covered sensitivity check** restricting held-out evaluation to individuals with `min(cf_A, cf_B, cf_C) >= 0.50`.
  - **Decision rule (`H1a`):** Declare reproducible `cis` higher-order structure beyond pairwise LD only if: (i) total `heldout_all ΔLL_tri > 0` with block-clustered `999`-sign-flip permutation `p <= 0.01`, (ii) `fit_only` total `ΔLL_tri > 0` (`p <= 0.01`), (iii) `ΔLL_tri > 0` holds on the `min(cf) >= 0.50` sensitivity subset, and (iv) out-of-sample sign concordance exceeds `50%` (`block-clustered p <= 0.01`).
- **H1b (Prospective prediction across millennia, `H0–H1 -> H2–H4`, `Tier 3 PC10`):** Fit `(J_early, K_early)` strictly on `catalog H0–H1` and evaluate on `heldout_all H2–H4` and `fit_only H2–H4`:
  1. Direct cross-era joint predictive gain `ΔLL_tri(early -> late)` (block-clustered `999`-perm `p <= 0.01`, replicating on `fit_only`).
  2. Covariate-adjusted prediction (`partial_prediction_summary`, block-clustered `999`-perm `p <= 0.01`) of late held-out `K_held_late`, late mean pairwise coupling `mean(J_late)`, and coupling change `delta_mean_J` from `K_early` (and `|K_early|`), controlling for early pairwise couplings `(J_AB, J_BC, J_AC)`, genetic span `span_cm`, max adjacent gap `max_gap_cm`, and early carrier frequencies `min(p), max(p)`.
- **H1c (Temporal transformation of linked `4`-window hypergraph morphology under sample-size parity):** Across `20` deterministic regional-parity `Early (H0–H1)` vs. `Late (H2–H4)` subsamples on `heldout_all` (replicated on `fit_only`), compute block-level `cohesion`, `modularity_q`, `centralization`, `effective_rank`, `synergy_k_pos`, and `hollow_k_neg`, testing early-to-late shifts against `19` stratified horizon permutations (`p <= 0.05` two-sided, same sign on `fit_only`).

## Module H2 (`trans`): Regional transect morphology and fine-scale higher-order structure

- **Continuously sampled geographic transects:**
  - **Primary regional transect (`WestEurasia`):** Restricted strictly to the `16` continuous `WestEurasia` countries (`Armenia, Austria, Bulgaria, Croatia, Czechia, Denmark, France, Georgia, Germany, Hungary, Poland, Russia [WestEurasian panels], Serbia, Slovakia, Turkey, Ukraine`), evaluating all `35` persistent `L >= 6` `WestEurasia` patterns (`136` unique constituents; `<= 16,244` unique within-pattern triples).
  - **Secondary macro-geographic comparator (`Global`):** Restricted strictly to the `11` continuous `Global` panels (`continuous_geo_weights`), evaluating all `324` persistent `L >= 6` `Global` patterns (`333` unique constituents; `<= 62,200` unique within-pattern triples).
- **H2a (Transect hypergraph morphology across demographic phases):**
  1. **Exact country/panel sample-size parity (`Early H0–H1` vs. `Late H2–H4`):** Draw `20` deterministic subsamples downsampling every continuous country (`WestEurasia`) or panel (`Global`) to `min(n_early, n_late)` in both eras. Compute per-pattern weighted hypergraph morphology (`cohesion`, `modularity_q`, `centralization`, `effective_rank`) on `heldout_all` and `fit_only` under both `Tier 2` (fixed-geography ancestry-inclusive) and `Tier 3` (`LOCO PC1..PC10`), calibrated against `19` stratified horizon permutations.
  2. **Five-horizon fixed-geography trajectory (`H0, H1, H2, H3, H4`):** On `WestEurasia`'s continuous countries (weighted to constant target country composition across horizons that retain `>= 3` held-out reps per country; reporting exact `N(t)` and effective `N_eff(t)` per horizon), track `Tier 2` vs. `Tier 3` pattern-level morphology across all five historical periods without continent turnover.
- **H2b (Higher-order `3`-way excess beyond pairwise coupling + `PC10`, with `Tier 4` escalation):**
  - Across all `catalog`-eligible unique within-pattern triples (`>= 80` jointly observed `catalog` families and `>= 8.0` expected carriers per locus), evaluate `M_0`, `M_pair`, and `M_tri` strictly on `heldout_all` and `fit_only` under `Tier 2` (fixed-geography) and `Tier 3` (`LOCO PC1..PC10`), including the `min(cf) >= 0.50` sensitivity check.
  - **Decision rule (`H2b`):** Declare reproducible `Tier 3` fine-scale 3-way excess beyond pairwise coupling and `PC10` only if: (i) total `heldout_all ΔLL_tri > 0` with `999`-permutation constituent-clustered sign-flip `p <= 0.01`, (ii) `fit_only` total `ΔLL_tri > 0` (`p <= 0.01`), and (iii) `ΔLL_tri > 0` persists on the `min(cf) >= 0.50` subset.
  - **Individual triple replication and `Tier 4` (`PC20 + panel/country`) escalation:** Identify every individual `Tier 3` triple satisfying `ΔLL_tri(heldout_all) > 0`, `ΔLL_tri(fit_only) > 0`, `sign(K_cat) == sign(K_held)`, and `|z_K_held| >= 2.5`. Escalate every such replicated triple to **`Tier 4` (`LOCO PC1..PC20 + panel/country dummies`)** and report the exact retention count `k / n`, `ΔLL_tri(Tier 4)`, and geographic/country concentrations of top surviving triples (strictly as descriptive dossiers, without inferring causal interaction or genealogy).

## Synthetic verification, abstentions, and determinism

1. **Planted-truth unit tests (`tests/test_hypergraph.py`) before empirical scoring:**
   - **Null 1 (Pure pairwise Ising `K = 0` under skewed rare frequencies and variable ancient coverage `cf ∈ [0.15, 1.0]`):** Confirm zero false-positive held-out `ΔLL_tri` inflation (`mean ΔLL_tri <= 0`) and calibrated `z_K_held` false-positive rate (`<= 0.05`), explicitly contrasting against naive raw coskewness `E[z_A z_B z_C]` which falsely fires on the same data.
   - **Null 2 (Smooth `PC1..PC10` latent ancestry + pairwise LD, `K = 0`):** Confirm `M_0` absorbs smooth ancestry and `ΔLL_tri <= 0`.
   - **Positive 1 (Synergistic 3-way intact block, `K = +2.0`):** Confirm strong positive `ΔLL_tri > 0`, positive `K_cat` and `K_held`, and `z_K_held >> 3`.
   - **Positive 2 (Exclusive / hollow-triangle repulsion, `K = −2.0`):** Confirm strong positive `ΔLL_tri > 0`, negative `K_cat` and `K_held`, and `z_K_held << −3`.
   - **Positive 3 (Discrete `10%` endogamous/migrant sub-cluster on top of smooth PCs):** Confirm positive `Tier 3` `ΔLL_tri > 0` and positive `K > 0` beyond `M_pair + PC10`.
   - **Morphology invariants:** Verify scale-invariance of `centralization` and `effective_rank`, exact `modularity_q` bounds, and determinism across random seeds.
2. **Abstention accounting:** Report exact counts of total candidates, `catalog`-ineligible triples, failed/unpowered fits, and excluded country-horizon cells; never silently drop abstentions.
3. **Byte-for-byte reproducibility:** Embed the SHA-256 digest of this design file and all pinned inputs in `audits/hypergraph.json`. Execute twice in separate output directories with different worker counts (`--workers 12` and `--workers 8`) on the compute host and require byte-identical canonical JSON (`cmp` exit `0`).
