# Constituent Replacement and the Operational Horizon of Pattern Identity

## Primary question

How much constituent loss or replacement can occur before a genetic pattern loses its identity—either as a **predictive object** on held-out ancient families or as a **traceable historical chain** across successive periods?

Previous Atlas audits showed that fixed-membership tests miss continuity after complete gradual turnover (`1/128` recoveries), whereas an overlapping-group tracker can follow `100%` gradual replacement under balanced sampling (`84/128` sparse trials) but collapses under biased site loss (`9/128`) and faces a sharp ambiguity between two diverging groups and one variable pattern ([CONCORDANCE_STRESS.md](CONCORDANCE_STRESS.md), [OVERLAP.md](OVERLAP.md)). This study operationalizes "loss of identity" through two quantitative degradation curves—empirical predictive retention and simulated turnover-vs.-false-bridge phase boundaries—and records explicit criteria for whether any empirical pattern justifies un-deferring the continuous pattern differentiation study ([PATTERN_QUESTIONS.md](PATTERN_QUESTIONS.md)).

## Inputs, sampling units, and split isolation

All empirical inputs are read-only and verified by SHA-256 digest: `atlas-catalog` (`91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`), collection `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`, genotype bundle `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`, `audits/hierarchical.json` (`c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168`), and `audits/evolution.json`.

- **Empirical evaluation unit:** One representative per nuclear family across `catalog` (`8,273` discovery families) and disjoint strict `fit_only` (`1,853` held-out replication families), with `2,069` `reference` individuals reserved exclusively for background `LOCO PC1..PC10` estimation.
- **Disjoint marker halves:** For every constituent scored in predictive degradation tests, discovery uses the first contiguous marker half and held-out replication uses the second contiguous marker half (`measure_members`), preventing marker reuse across roles.

## Module I1: Empirical predictive-identity degradation curves

### I1a. Cross-chromosome (`trans`) dropout and replacement curves

- **Target patterns:**
  - All `24` worldwide ancestry-inclusive named biographies from `evolution.json` (`L = 12` or `16`, evaluated in `Global` scope).
  - The `3` West Eurasian named biographies (`WestEurasia` scope, including `hpat_685c92bd9ef3`).
  - Four structural benchmark dossiers: `hpat_e7a7b55f1bc9` (`L = 16`, containing `hpat_a23560e85d63`), `hpat_a23560e85d63` (`L = 4`), `hpat_45081b20fea5` (`6`-chr Carpathian core), and `hpat_47457fdc7b69` (`12`-chr dissolving West Eurasian hunter-gatherer core).
- **Predictive task (fixed target split, leak-free):**
  For each pattern `P` of size `L`, partition its `L` constituents deterministically (`4` balanced cross-validation folds of target chromosomes, or leave-one-chromosome-out for `L <= 6`) so that in each fold, a held-out target subset `T` (size `m_T`) is predicted from a predictor pool `S = P \ T` (size `m_S = L − m_T`). Fit linear predictor-to-target models strictly on `catalog` families (evaluating both **raw** standardized posteriors and **`LOCO PC1..PC10` + assay + coverage adjusted** residuals using `models.group_prediction`), and measure held-out percentage SSE reduction (`gain_%`) on strict `fit_only` families.
- **Perturbation schedules applied strictly to the predictor set `S` (holding targets `T` fixed):**
  1. **Constituent dropout (`f = 0%, 12.5%, 25%, 37.5%, 50%, 62.5%, 75%, 87.5%` removed):** Compare three removal orders:
     - *Random removal* (`32` deterministic subsets per fraction `f`),
     - *Core-first removal* (ordered by descending early `catalog` mean internal cohesion `zeta_early_cat`), and
     - *Periphery-first removal* (ordered by ascending early `catalog` cohesion).
  2. **Constituent replacement (`f = 0%, 12.5%, 25%, 37.5%, 50%, 62.5%, 75%, 87.5%, 100%` replaced):** Replace removed constituents in `S` with same-chromosome, carrier-frequency-matched catalog constituents outside `P` drawn under two regimes:
     - *Random-ancestry same-chromosome substitutes* (testing generic noise replacement), and
     - *Ancestry-matched same-chromosome substitutes* (matching `PC1..PC10` profile cosine `>= 0.70`, testing whether a pattern retains identity *above* interchangeable markers of the same macro-ancestry!).
  3. **Controls:** At every replacement fraction `f`, run `99` deterministic country-, period-, and assay-stratified predictor-unit shuffles (`permute_features`) to establish the empirical null ceiling `null_max(f)`.
- **Operational identity horizons reported per pattern and regime:**
  - `f_50`: smallest replacement/dropout fraction at which held-out excess prediction gain drops below `50%` of its `f = 0` baseline (`gain(f) <= 0.5 * gain(0)`).
  - `f_null`: smallest replacement/dropout fraction at which `gain(f)` ceases to exceed `max(0, null_max(f))`.
  - **Core-vs.-periphery asymmetry:** Paired difference `gain(periphery_first) − gain(core_first)` at `f = 25%` and `f = 50%` (testing whether core loci carry disproportionate predictive identity).
- **Historical turnover check:** Across the `21/24` worldwide patterns in `evolution.json` whose active constituent set varied across periods, regress period-to-period held-out cross-period prediction gain on empirical Jaccard constituent turnover `1 − J(A_t, A_{t+1})`.

### I1b. Single-chromosome (`cis`) marker-replacement degradation curves

- **Objects:** All unmasked `rare_pair` clusters with `m >= 6` markers (`atlas-catalog`) and `3`-part `local_combination` chains (`10` chains) + `4`-window `cis` blocks (`865` blocks, evaluated on held-out `fit_only` target window prediction as `0, 1, 2, 3` of the `3` predictor windows are dropped or replaced by chromosome-matched random/ancestry-matched windows).
- **Comparison:** Directly contrast the `cis` replacement half-life `f_50` and null horizon `f_null` (under `LOCO PC1..PC10` adjustment) against the `trans` curves from Module I1a to quantify how much more steeply physical `cis` identity degrades when core linked markers are replaced versus demographic `trans` identity when replaceable ancestry markers are swapped.

## Module I2: Simulated Ship-of-Theseus turnover phase boundary

Reusing the verified sampling frame, authentic ancient coverage gaps, dating uncertainty, and `LOCO PC1..PC10` adjustment from `pattern_atlas/research/simulation.py` (`4` evaluation banks × `32` paired seeds = `128` paired seeds across `12` catalog loci per bank):

- **Generative turnover sweep on a `6`-constituent pattern across `5` periods (`t = 0..4`):**
  Every period `t` has an active `6`-constituent group `G_t` (shared group draw `0.48`, paired draw `0.36`, matching the calibrated `strong` regime of [CONCORDANCE_STRESS.md](CONCORDANCE_STRESS.md), plus a `moderate` sensitivity check `0.22 / 0.12`). Between consecutive periods `t -> t+1`, `k` of the `6` constituents are swapped out for `k` fresh loci from the `12`-locus pool (wrapping deterministically without immediate bounce-back so overlap between consecutive periods is strictly `6 − k`):
  - `k = 0` (`0%` per step; stable control),
  - `k = 1` (`16.7%` per step; `67%` replaced by `t = 4`),
  - `k = 2` (`33.3%` per step; `100%` replaced by `t = 3`),
  - `k = 3` (`50.0%` per step; `50%` overlap per step, `100%` replaced by `t = 2`),
  - `k = 4` (`66.7%` per step; minority `2/6` overlap per step).
- **Adversarial false-bridge controls (same `128` paired seeds):**
  - `bridge_2`: `G_0 = G_1 = (0,1,2,3,4,5)` disappears after `t = 1`; an *independent* group `H_2 = H_3 = H_4 = (4,5,6,7,8,9)` sharing `2/6` loci (`33.3%` overlap) appears independently in `t = 2..4`.
  - `bridge_3`: Same, with `H` sharing `3/6` loci (`50.0%` overlap: `(3,4,5,6,7,8)`).
  - `population_null`: Pure ancestry replacement with zero within-class coupling.
- **Evaluated tracker overlap rules (tested identically across all turnover rates and bridge controls):**
  Sweep the minimum Jaccard / shared-fraction continuation threshold `tau ∈ {0.20, 0.33, 0.50, 0.67}` in `association_graph.transitions` (with exact same pairwise discovery `z >= 3.0` and held-out replication `z >= 1.5` link rules under `LOCO PC1..PC10` + assay + coverage adjustment).
- **Observation regimes:** (1) `sparse` ancient gaps + recorded mean dates (primary), (2) `true carriers` + true dates (theoretical upper bound), and (3) `biased` preferential site removal (stress regime).
- **Primary deliverables:**
  1. **End-to-end chain continuity rate (`t = 0` connected to `t = 4`)** vs. per-step replacement `k/6` for each overlap threshold `tau`.
  2. **False-bridge rate** (`bridge_2`, `bridge_3` erroneously linked across `t = 1 -> 2`) for each `tau`—explicitly tracing the **turnover-vs.-false-bridge Pareto frontier**.
  3. **Held-out carrier-score correlation `corr(score(G_t), score(G_0))`** vs. cumulative replacement fraction, linking graph continuity to predictive carrier identity.

## Stopping, decision, and verification rules

- **Synthetic unit tests before empirical scoring:** Test ablation/replacement curve estimators (`f_50`, `f_null`), turnover sequence generators (`k = 0..4`, `bridge_2`, `bridge_3`), and parameterized transition thresholds on synthetic arrays in `tests/test_modularity.py` before launching empirical runs.
- **Continuous-differentiation checkpoint:** Record explicitly whether any empirical pattern maintains strong residual held-out predictive identity (`> 99` controls) across `>= 50%` constituent turnover in `PC10`-adjusted scoring; keep continuous differentiation deferred if no well-observed empirical pattern crosses that threshold.
- **Determinism and provenance:** Embed this design's SHA-256 digest and all input pins in `audits/identity_horizon.json`. Verify byte-identical output across `--workers 12` and `--workers 8` (`cmp` exit `0`).
