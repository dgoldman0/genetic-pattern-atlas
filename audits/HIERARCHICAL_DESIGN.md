# Self-Nesting Pattern Hierarchies and Internal-Relationship Evolution: Pre-Registered Design

## Question and scope

The [Phase 2 multi-chromosome evolution audit](EVOLUTION.md) (`51beb05`) established two boundaries on `atlas-catalog` (`13,152` dated ancient genomes spanning `43,925 BCE` to `1890 CE`): beyond nonlinear `LOCO PC1..PC10` ancestry (`Track A`), `0 / 157` nominated constellations reach strong existence (`p = 0.83–1.00` vs. the `N1b` permutation null); when macro-ancestry is retained (`Track B`), deep global lineages persist across all five horizons while regional West Eurasian composites split into horizon-bounded pulses (`19 / 20` strong single-epoch pulses occurring in `H3`, `0–1000 CE`). At the same time, fixed-size greedy nomination (`C = 12` or `C = 16`) exposed a structural limitation: three West Eurasian constellations (`WestEurasia_PoolM idx=8`, `idx=5`, and `WestEurasia_PoolR idx=2`) share **six identical `local_combination` constituents across six chromosomes** (`chr3, chr6, chr7, chr9, chr10, chr16`) yet receive three distinct history classifications (`H5a` disjoint turnover, `ambiguous_history`, and `single_epoch_manifestation`) depending on which peripheral chromosomes enter the boundary.

This study pre-registers a **bidirectional, validation-gated self-nesting pattern hierarchy** modeled on Adaptive Kinship's recursive subdivision principle (`adaptive_kinship/hierarchy.py`), implemented as a reusable compute module (`pattern_atlas/models/hierarchy.py`) and audited read-only on `atlas-catalog` (`audits/hierarchical.py`). It tests three falsifiable empirical questions:

1. **Self-nesting scale discovery and history divergence across nested levels (`Module H1`):** When multi-chromosome patterns are discovered without a hard `C = 12/16` cap, recursively subdivided strictly when a split improves prediction on an independent internal validation fold, and linked upward/laterally through promoted overlapping cores (forming a pattern DAG rather than disjoint fixed-size baskets), how often do validated child subpatterns or promoted shared cores exhibit genuinely different **powered** evolutionary biographies from their enclosing super-patterns—including the `6`-chromosome West Eurasian shared core?
2. **Can an enclosing pattern be older than some of its own internal relationships (`Module H2`)?** Inside persistent multi-horizon cross-chromosome patterns (`H0..H4` active), do validated internal subpattern pairs `(P_L, P_R)` (or internal pairwise edges) both exist with adequate early carrier power (`min_block_carriers >= 8.0` on held-out families) inside the enclosing structure in `H0–H1`, yet show weak/lower early mutual association followed by a replicated rise in internal coupling in `H2–H4` (`Z_Δζ >= +2.5`), or the symmetric converse (internal decoupling/divergence `Z_Δζ <= -2.5` while the enclosing structure persists)? Crucially, how much of any internal coupling change survives **fixed-geography / panel-continuous controls** (removing panels sampled only in late horizons such as `swahili_coast`, `nubia_kulubnarti`, and `oceania_isea`) and **`LOCO PC1..PC10` adjustment** (`Track A` vs. `Track B`)?
3. **Single-chromosome (`cis`) pattern-vs.-relationship age asymmetry (`Module H3`):** Inside `atlas-catalog`'s native physical hierarchy (`< 0.5 cM` `short_ld` templates and `rare_pair` clusters linked into `1–2.5 cM` `local_combination` chains and `< 5 cM` proximal cis pairs), where physical linkage persists beyond `LOCO PC1..PC10`, how often are older persistent constituent parts linked by internal cis relationships that **emerge or strengthen** in `H2–H4` versus **dissolve** via recombination while both constituent parts persist—and inside `3`-part chains (`A–X–C`), can one internal edge outlast or precede another?

### Frozen inputs and strict read-only guarantees

All pinned public inputs remain strictly read-only and unchanged:
- Working catalog `atlas-catalog` (`manifest.json` SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`, package `0.1.0`, `schema: 1`),
- `genetic-networks` release `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`,
- Verified 45-panel bundle `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`,
- Pinned Discovery toolkit (`genetic_network 0.8.5`, `genetic_kinship 0.2.5`, `adaptive_kinship 0.4.1`),
- Frozen `EvolutionTracker` thresholds (`d54ee53`) with carrier-active block masking (`min_cut_carriers = 8.0`) and calibrated continuous evidence model (`f6e76114...`, `51beb05`).

## Split isolation: three-way anti-leakage protocol

Every recursive subdivision decision and shared-core promotion uses strictly internal discovery splits so held-out evaluation never leaks into hierarchy construction:

- **Internal discovery train (`catalog_train`, `~50%` of `catalog` nuclear families, `~4,136` individuals):** Fits all local two-copy haplotype models (using frozen `catalog` profiles as in Phase 2), computes training cross-chromosome affinity matrices across `H0..H4`, nominates root super-patterns, and proposes candidate recursive splits `(P_L, P_R)`.
- **Internal discovery validation (`catalog_valid`, disjoint `~50%` of `catalog` nuclear families, zero `family_unit` overlap with `catalog_train`):** Independently validates every proposed recursive subdivision `(P_L, P_R)` and upward extension before admitting it into the pattern DAG. Splits are assigned deterministically by hashing `(family_unit, "hier-v1")` stratified by `(horizon, macro_region)`.
- **Untouched held-out evaluation (`heldout_all` = `3,915` independent nuclear `family_unit` representatives from `fit + reference`, plus strict `fit_only` = `1,853`):** Never consulted during root discovery, recursive splitting, or core promotion. Scores every DAG node's independent two-axis evolutionary biography (`EvolutionTracker`), every parent–child internal relationship transition `Z_Δζ(P_L, P_R)`, every fixed-geography control, and every cis chain edge trajectory.

## Self-nesting pattern DAG algorithm (`pattern_atlas/models/hierarchy.py`)

Directly adapting Adaptive Kinship's validation-gated recursion to multi-chromosome genetic patterns across horizons `H0..H4`:

### 1. Root super-pattern discovery (unbounded up to `22` autosomes)

Within each geographic scope (`Global`, `WestEurasia`) and baseline mode (`Track B` ancestry-inclusive and `Track A` `LOCO PC1..PC10`-adjusted), nominate distinct-chromosome root constellations strictly on `catalog` from Pool R (`rare_pair` + `local_combination`) and Pool M (`Pool R + short_ld`):
- Grow greedy distinct-chromosome communities from per-horizon hubs (`H0..H4`) and pooled-horizon hubs **up to all `22` autosomes** as long as each added chromosome maintains mean positive coupling `z >= 2.0` (`catalog_train`) to the current community (dropping the arbitrary fixed `C = 12/16` cap while keeping minimum root breadth `L >= 4` for Pool R and `L >= 6` for Pool M).
- Also include the exact Phase 2 worked West Eurasian and Global root candidates (purely by their `catalog`-nominated pattern IDs) so the self-nesting DAG explicitly subsumes the `6`-chromosome Carpathian overlap and `Global_PoolM[3]` / `Global_PoolM[7]` cases.
- Deduplicate roots at locus Jaccard `>= 0.85` (retaining overlapping distinct super-patterns so upward/lateral shared-core promotion can discover shared sub-modules!).

### 2. Downward recursive subdivision (Adaptive Kinship `_split` adapted to temporal patterns)

For any pattern node $P$ with breadth $L = |P| \ge 2 \cdot L_{\min}$ (`L_min = 4`, the Phase 1 `L3` minimum resolvable breadth; `max_depth = 4`):

1. **Temporal-structural affinity on `catalog_train`:** Compute the `L × L` cross-chromosome coupling profile for $P$:
   - Overall pooled Fisher-`z` coupling matrix $A_{\text{all}}$ (`H0..H4`, row/column mean-centered via alternating row-effect removal as in `adaptive_kinship/hierarchy.py` `_affinity`),
   - Plus temporal-contrast affinity $A_{\text{temp}}$ combining normalized early (`H0–H1`) vs. late (`H2–H4`) coupling deviations `zeta_late - zeta_early` (so internal subdivisions can be discovered either when two subpatterns belong to distinct carrier sub-demes OR when they differ in temporal trajectory!).
   Evaluate both candidate axes (`structural` and `temporal`) on `catalog_train` and select the candidate split with highest validation gain on `catalog_valid`.
2. **Spectral axis + exact weighted 1D `two_means` split (`catalog_train`):** Extract the leading eigenvector of the symmetrically normalized residual affinity matrix, sign-canonicalize deterministically, and find the optimal 1D `two_means` bipartition `(P_L, P_R)` subject to `|P_L| >= L_min` and `|P_R| >= L_min`.
3. **Independent validation gate on `catalog_valid` (`MIN_GAIN = 0.05`):**
   - Fit the rank-1 block contrast amplitude `a_train >= 0` on `catalog_train` (`outer(c, c)` where `c` is the centered split indicator),
   - Score variance-explained prediction gain on `catalog_valid`'s residual affinity matrix:
     $$\text{gain}_{\text{valid}} = 1 - \frac{\sum_{i \ne j} Q_{ij} (a_{\text{train}} c_i c_j - T^{\text{valid}}_{ij})^2}{\sum_{i \ne j} Q_{ij} (T^{\text{valid}}_{ij})^2}$$
     where $Q_{ij}$ is the `catalog_valid` pairwise observability weight and $T^{\text{valid}}_{ij}$ is the centered `catalog_valid` affinity target.
   - Require `gain_valid >= 0.05` AND verify that both child subpatterns `P_L` and `P_R` have positive held-out internal coupling (`mean_z_within >= 1.5`) on `catalog_valid` (preventing pure noise splits).
   - Record every attempted split and its exact stopping reason (`insufficient_loci`, `depth_limit`, `no_signal`, `small_branch`, `no_validation_gain`, `weak_child_cohesion`, or `split`) in a full provenance trace.
4. **Recurse:** Admitted children `P_L` and `P_R` become independent pattern nodes linked by `contains` edges (`P -> P_L`, `P -> P_R`) and enter the queue for further subdivision.

### 3. Upward and lateral overlapping shared-core synthesis

To represent overlapping membership directly (a pattern participating in multiple larger enclosing patterns):
1. Compute pairwise and multi-way intersections among all distinct nodes in the DAG (`catalog`-derived nodes only, zero held-out inspection).
2. Whenever `>= 2` non-nested nodes share an intersection core $K$ of `>= 4` distinct chromosomes (`|K| >= 4`) that is not already a node in the DAG and clears `mean_z_within >= 1.5` on `catalog_valid`, promote $K$ as a first-class **`shared_core`** node with explicit `contained_in` edges to every enclosing node $P \supset K$.
3. Record for every shared core its own independent evolutionary biography alongside the biographies of every enclosing super-pattern that contains it.

## Pre-registered empirical modules (`audits/hierarchical.py`)

### Module H1: Self-nesting DAG census and cross-scale history divergence

Run the recursive self-nesting DAG builder across `Global` and `WestEurasia` (`Track B` ancestry-inclusive and `Track A` `LOCO PC1..PC10`-adjusted), then score **every** node (roots, recursively validated children, and promoted shared cores) strictly on untouched `heldout_all` (`3,915` families) and `fit_only` (`1,853` families) using the verified `EvolutionTracker` (`51beb05`). Report:
- Split acceptance rates, validation `gain_valid` distributions, depth profiles, and stopping reasons;
- Cross-scale biography divergence across every parent–child (`P -> C`) and enclosing–core (`Super -> Core`) edge: how often a child or shared core differs from its enclosing pattern in Axis 1 temporal span (`all_epochs` vs. `multi_epoch` vs. `single_epoch`) or Axis 2 history call/state (`H1` vs. `H2`/`H3`/`H4`/`H5`/`UNRESOLVED`), strictly counting cases where both scales are powered;
- Dedicated evaluation of the **6-chromosome West Eurasian shared core** (`chr3, chr6, chr7, chr9, chr10, chr16`) shared by `WestEurasia_PoolM[8]`, `WestEurasia_PoolM[5]`, and `WestEurasia_PoolR[2]`, alongside its recursive enclosing super-patterns and any promoted sibling cores.

### Module H2: Testing whether an enclosing pattern is older than its own internal relationships

For every persistent enclosing DAG node $P$ (`STRONG_EVIDENCE` existence spanning early `H0–H1` and late `H2–H4` on `heldout_all`) with validated internal subdivision `(P_L, P_R)`—and across all `C(L, 2)` internal chromosome pairs inside $P$—evaluate internal relationship change strictly on `heldout_all` (and `fit_only`) under **three progressive control tiers**:

1. **Tier 1 (Full scope, carrier-power gated):** Compute exact-mask within-epoch IVW coupling between `P_L` and `P_R` in early (`H0–H1`) vs. late (`H2–H4`) horizons (`ζ_early`, `ζ_late`, `Z_Δζ`, `W_early`, `W_late`, `min_block_carriers_early`, `min_block_carriers_late`). Strictly require **BOTH** `W_early >= 80`, `W_late >= 80`, `min_block_carriers_early >= 8.0`, `min_block_carriers_late >= 8.0`, AND `>= 50%` active columns per block in both periods. Any pair failing early carrier power is labeled **`UNPOWERED_EARLY`** (never counted as late fusion).
   - **Internal late strengthening / fusion inside older pattern:** Both `P_L` and `P_R` are already active in `H0–H1` (`within_z_early >= 2.0`), with held-out `Z_Δζ >= +2.5` and effect-size growth `ζ_late > ζ_early` (distinguishing **true de-novo internal fusion** where `z_early <= 1.5` and `ζ_early <= 0.35 * ζ_late` from **internal coupling intensification** where `z_early > 1.5` already exists and rises by `Z_Δζ >= +2.5`!).
   - **Internal late divergence / dissolution inside older pattern:** `z_early >= 2.0` and `Z_Δζ <= -2.5` with `ζ_late <= 0.50 * ζ_early` (or late carrier-weighted branching exclusivity shift `Z_Δexcl <= -2.0`).
2. **Tier 2 (Fixed-geography / panel-continuous control — anti-ascertainment guard):** Restrict `H0..H4` strictly to geographic panels that have `>= 10` `catalog` AND `>= 5` `heldout_all` individuals in **BOTH** early (`H0–H1`) and late (`H2–H4`) periods (excluding panels sampled only in late periods such as `swahili_coast`, `nubia_kulubnarti`, and `oceania_isea`, and weighting horizons to equalize macro-region proportions!). Recompute `ζ_early`, `ζ_late`, and `Z_Δζ` on the exact same held-out individuals inside the fixed-geography panel set to separate true historical internal relationship change from geographic sampling-mix shifts!
3. **Tier 3 (`LOCO PC1..PC10`-adjusted residual control + `19`-replicate stratified epoch-permutation null):** Recompute `ζ_early`, `ζ_late`, and `Z_Δζ` after `LOCO PC1..PC10` logistic residualization (`Track A`) and compare observed internal `Z_Δζ` counts against `19` deterministic permutations shuffling horizon labels `(H0..H4)` within `(macro_region, LOCO-PC stratum, assay)` cells on both splits.

### Module H3: Single-chromosome (`cis`) hierarchical pattern-vs.-relationship ages

Evaluate `atlas-catalog`'s native cis hierarchy across all `935` `local_combination` chains (`2`-part and `3+`-part chains built from `short_ld` windows) plus proximal `0.5–5 cM` same-chromosome pairs of `rare_pair` clusters (`catalog`-nominated, strictly held-out evaluated on `heldout_all` and `fit_only` in `WestEurasia` and `Global`, BOTH raw and `LOCO PC1..PC10`-adjusted, against a `19`-replicate stratified horizon-permutation null):

1. **Constituent-vs.-edge persistence (`2`-part and all adjacent chain edges):** Filter to edges where **both** constituent parts `A` and `B` are carrier-powered in BOTH early (`H0–H1`) and late (`H2–H4`) horizons (`min_block_carriers >= 8.0` on held-out). Measure `ζ_early(A, B)`, `ζ_late(A, B)`, `Z_Δζ(A, B)`, and per-horizon two-copy chain coupling gain `mean_dll(t)`. Classify powered edges into:
   - **Internal cis dissolution inside persistent parts** (`Z_Δζ <= -2.5`, `ζ_early > 0`): recombination breaks the relationship while both constituent parts persist;
   - **Internal cis emergence/strengthening inside persistent parts** (`Z_Δζ >= +2.5`, `ζ_late > 0`): the constituent parts are older than their strengthened internal cis relationship (separating true `de-novo` cis assembly `z_early <= 1.5` from intensification `z_early > 1.5`);
   - **Coeval persistent cis relationship** (`z_early >= 2.0`, `z_late >= 2.0`, `|Z_Δζ| < 2.5`).
2. **Triplet-level cis edge asymmetry (`3+`-part `local_combination` chains `A–X–C`):** Within every `3+`-part chain whose constituent parts persist across `H0..H4`, compare the two adjacent edges `(A–X, X–C)` and the outer edge `(A–C)` to test directly whether an older cis core (`A–X`) persists while an outer internal edge (`X–C` or `A–C`) emerges later or dissolves earlier.

### Module H4: Worked hierarchical dossiers

Export complete multi-scale dossiers for:
1. The **West Eurasian `6`-chromosome shared core** and its enclosing `WE_M[8]`, `WE_M[5]`, `WE_R[2]`, and self-nested parent/child DAG nodes;
2. The strongest held-out-replicated **cross-chromosome internal transition** cases (comparing Tier 1 full vs. Tier 2 fixed-geography vs. Tier 3 `PC10`-adjusted results side by side, explicitly distinguishing genuine transitions from sampling-mix shifts);
3. The strongest held-out-replicated **`cis` hierarchical age-asymmetry** chains (both internal cis dissolution and internal cis emergence/strengthening beyond `LOCO PC1..PC10`).

## Verification, scaling check, and stopping rule

Implement deterministic unit tests (`tests/test_hierarchical.py`) verifying zero family leakage between `catalog_train` and `catalog_valid`, rejection of unsplit homogeneous clusters under `MIN_GAIN = 0.05`, acceptance of genuine multi-scale nested hierarchies and upward shared-core promotion, carrier-power gating, and fixed-geography control invariance under synthetic panel-sampling shifts. Run a `< 30 s` `--pilot` on the compute host before full execution, verify byte-identical canonical JSON outputs (`cmp`) across two distinct worker counts (`--workers 12` and `--workers 8`, `OPENBLAS_NUM_THREADS=1`, `-B -W error`), and keep `atlas-catalog` (`91f503e7...`), `studies/`, `SCHEMA_VERSION = 1`, and package version `0.1.0` unchanged.
