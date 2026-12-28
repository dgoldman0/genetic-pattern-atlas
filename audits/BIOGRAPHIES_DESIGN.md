# Haplotype Biographies Across Time: Pre-Registered Design

## Question and scope

What are the chronological lifespans, geographic trajectories, and cross-scale fragmentation histories of the local allele patterns stored in `atlas-catalog`? Single-SNP allele-frequency time series average over chromosomes that recombined millennia apart, whereas pairwise `>= 12 cM` IBD segments dissolve within a few centuries. `atlas-catalog` (`manifest.json` SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`, commit `9b93941`, package `0.1.0`) stores four nested genetic scales (`ibd_clade` `6–12 cM`, `local_combination` `1–2.5 cM`, `short_ld` `0.5 cM`, and `3,131` connected `rare_pair` clusters spanning `< 0.9 cM`) across `13,152` ancient individuals—`100%` of whom carry calendar dates (`43,925 BCE` to `1890 CE`), country (`144` countries), site, and assay provenance via the pinned `genetic-networks` release (`5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`) and verified 45-panel bundle (`8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`).

This study pre-registers four modules evaluating haplotype biographies read-only on `atlas-catalog` using `pattern_atlas.models.recognition` (`0.1.0`) with explicit controls for uneven era/region sampling, coverage drift, assay type, and genome-wide ancestry (`LOCO PC1..PC10`).

## Splits, eras, and macro-regions

### Strict split isolation

- **Discovery (`catalog`, `8,273` dated individuals):** Fits all unsupervised rare-cluster two-copy models (`3,131` clusters, yielding `3,204` rare haplotypes: `3,058` `K = 1` + `73` `K = 2`), two-copy `short_ld` weights, and `local_combination` chain models; nominates all temporal movers, biographical archetypes, and emergence/turnover bounds.
- **Held-out validation (`heldout_all` = `fit + reference`, `3,922` unique nuclear family units; `fit_only` = `1,853` unique nuclear family units):** Takes one deterministic representative per nuclear `family_unit` (lowest `master_id`), keeping zero nuclear-family overlap with `catalog`. Every catalog-nominated temporal shift, archetype, and coupling trend is replicated strictly on `heldout_all` and reported separately on `fit_only` (which also never entered `reference` MAF selection).
- **Cross-scale core fragmentation (`Module B4`):** Because `ibd_clade` cores were fitted on `fit` contributors, precursor and descendant tracing is evaluated strictly on **disjoint `catalog + reference` individuals** (`10,342` people, zero overlap with `fit`).

### Pre-registered chronological eras (`8` bins)

| Era | Calendar bounds (`mean_ce`) | Total (`catalog` / `ref` / `fit`) |
|---|---|---:|
| `Paleo_Meso` | `< -6000` | `461` (`349` / `83` / `29`) |
| `Neolithic_CA` | `[-6000, -3000)` | `1,536` (`941` / `230` / `365`) |
| `Bronze_Age` | `[-3000, -1000)` | `2,159` (`1,393` / `329` / `437`) |
| `Iron_Age` | `[-1000, 0)` | `2,110` (`1,414` / `359` / `337`) |
| `Roman_LateAnt` | `[0, 500)` | `1,481` (`1,043` / `246` / `192`) |
| `Early_Med` | `[500, 1000)` | `2,783` (`1,431` / `394` / `958`) |
| `High_Late_Med` | `[1000, 1500)` | `2,083` (`1,328` / `335` / `420`) |
| `Post_Med` | `>= 1500` | `539` (`374` / `93` / `72`) |

### Pre-registered macro-regions (`13,152 / 13,152` mapped)

Each person maps deterministically from release `source_networks` and `owning_panel` (with European-country fallback for the `465` Slavic/Early Medieval European profiles lacking an `owning_panel` tag in `panel.tsv`):
- `WestEurasia` (`9,365`: `5,760` `catalog`, `1,457` `reference`, `2,148` `fit`) — Europe, Anatolia, Caucasus, Levant/Middle East, Pontic–Volga Steppe
- `EastEurasia_CentralAsia` (`2,156`: `1,448` `catalog`, `336` `reference`, `372` `fit`) — East Asia, Siberia, Mongolia, Xinjiang, Steppe Altai, Kazakhstan, Central/South Asia, Mainland SE Asia
- `Americas` (`1,076`: `724` `catalog`, `197` `reference`, `155` `fit`)
- `Oceania` (`331`: `165` `catalog`, `43` `reference`, `123` `fit`)
- `Africa` (`224`: `176` `catalog`, `36` `reference`, `12` `fit`)

Assay strings map deterministically into four covariates (`1240k`, `Shotgun`, `Twist`, `Other`) for regression controls.

## Pre-registered modules

### Module B1: Multi-scale lifespan, geographic footprint, and coverage-invariance control

1. **Multi-scale lifespan census:** Measure carrier temporal span (median IQR, 10–90% range, full min–max span in years) and geographic footprint (unique countries, unique sites, unique macro-regions) across all four scales:
   - `ibd_clade` (`14,766` cores, `1,925` with `>= 5` supported `fit` incidences),
   - `local_combination` (`935` combinations, copy-aware confident carriers `P >= 0.8` vs. native binary calls),
   - `rare_pair` clusters (`3,131` clusters / `3,204` haplotypes, copy-aware confident carriers `P >= 0.8` vs. native binary pairs),
   - `short_ld` (`13,801` templates, copy-aware confident carriers `P >= 0.8`).
   Compare `catalog` discovery summaries directly against strictly held-out `heldout_all` (`fit + reference`) family representatives.
2. **Coverage-invariance control:** On held-out `Early_Med` + `High_Late_Med` family representatives (`n >= 1,000`), randomly mask `50%` of observed genotypes across all `3,131` rare clusters (deterministic SHA-256 seed) and compare the ratio `estimated_50pct / estimated_100pct` across (a) native binary `rare_pair` carriage rate, (b) raw mean carrier posterior `mean(P(Z >= 1 | x))`, and (c) exact within-era two-copy EM haplotype frequency $\hat{\pi}_{\text{EM}}$. Verify that $\hat{\pi}_{\text{EM}}$ eliminates the `c^2` coverage bias before using it for era trajectories.

### Module B2: Era trajectories, turnover, and ancestry-controlled temporal shifts

Evaluate all `3,204` rare cluster haplotypes (from the `3,131` clusters) and `935` `local_combination`s globally and separately within **`WestEurasia`** (`9,365` people across all 8 eras) and **`EastEurasia_CentralAsia`** (`2,156` people across all 8 eras):

1. **Coverage-unbiased era trajectories:** Within each era $t$, estimate chromosome-level haplotype frequency $\hat{\pi}(t)$ via two-copy EM with frozen `catalog` haplotype profiles $\theta$ (prior pseudocount `alpha_pi = 0.25` toward `1e-4` so empty eras stay near zero while non-empty eras stay unbiased), and record effective callable chromosome count $N_{\text{eff}}(t)$ (number of individuals with `>= 1` observed cluster marker × `2 × mean_called_fraction`). Compute trajectories independently on `catalog`, `heldout_all`, and `fit_only`.
2. **Ancestry-, assay-, and coverage-controlled temporal slopes:** Within `WestEurasia` and `EastEurasia_CentralAsia`, regress individual copy-aware carrier posterior $P(Z \ge 1 \mid x_i)$ on standardized `mean_ce` (a) unadjusted (raw) and (b) controlling for `LOCO PC1..PC10` (fit strictly on `reference`), assay indicators, and per-person marker call fraction on that pattern. Compute exact partial `t`-statistics and two-sided `p`-values on `catalog`, nominate hits clearing BH-FDR `< 0.05` (and `|t| >= 3.5`), and test held-out replication (same-sign fraction and one-sided `p < 0.05` rate) on `heldout_all` and `fit_only`.
3. **Ancestry-stratified date-permutation null:** Repeat the `catalog` ancestry-controlled regression after permuting `mean_ce` within `(macro_region, LOCO-PC stratum, assay)` cells (`1` deterministic permutation) to verify calibrated null false-positive behavior.
4. **Biographical archetypes (catalog-nominated, held-out validated):** Among well-powered haplotypes inside `WestEurasia` (and globally) with `>= 10` expected carrier chromosomes in `catalog` and `>= 5` in `heldout_all`:
   - `deep_persistent`: EM frequency `>= 0.01` in `Paleo_Meso` or `Neolithic_CA` AND `>= 0.01` in `Early_Med` or `High_Late_Med`, with confident carriers (`P >= 0.8`) spanning `>= 6,000` yr.
   - `early_declining`: peak EM frequency `>= 0.02` in `Paleo_Meso` or `Neolithic_CA` (with `N_eff >= 100`) and `>= 3×` lower mean EM frequency in `Early_Med + High_Late_Med` (with `N_eff >= 400`).
   - `horizon_emergent`: `0` confident carriers (`P >= 0.8`) and EM frequency `< 0.002` across all eras prior to a transition horizon (`Bronze_Age`, `Iron_Age`, or `Historical >= 0 CE`) with cumulative pre-horizon `N_eff >= 250`, rising to `>= 0.02` EM frequency post-transition.
   - `localized_transient`: confident carrier IQR `<= 500` yr and `>= 80%` of confident carriers within `<= 2` countries.
   Record held-out replication rates for every archetype and export a curated inventory of top held-out-replicated biographies (coordinates, marker count, era curve, `LOCO`-adjusted `t`/`p`, earliest and latest confident carriers by country and era).

### Module B3: Pattern-specific coupling dynamics beyond single-SNP frequencies

1. **Scale-dependent coupling persistence across eras (`WestEurasia`, held-out `fit + reference`):**
   - For `< 0.5 cM` rare clusters, compute per-era unsupervised leave-one-marker-out Brier reduction (`RefFreq - RareCluster_CopyAware`) and the empirical `other1` conditional minor-allele rate `P(x_j = 1 | 1 other minor call, era t)`.
   - For `1–2.5 cM` `local_combination` chains, compute per-era held-out two-copy chain coupling gain `mean(log P_chain(x) - log P_indep_parts(x))` and excess joint match rate above independent marginals, stratified by inter-part distance (`<= 0.5 cM` vs. `> 0.5 cM`), testing whether mesoscale `1–2.5 cM` coupling decays more rapidly across eras than `< 0.5 cM` rare-cluster coupling.
2. **Component-vs.-pattern birth lag:** For every catalog-nominated `horizon_emergent` multi-marker rare cluster (`m >= 3`) whose earliest confident coupled carrier (`>= 2` minor draws and `P >= 0.8`) occurs in `Bronze_Age` or later, measure the pre-emergence (`Paleo_Meso + Neolithic_CA`) single-marker minor frequency of its constituent markers in `catalog` and `heldout_all`. Separate haplotypes whose constituent alleles already circulated uncoupled prior to emergence from haplotypes entering together as an already-coupled block.

### Module B4: Cross-scale fragmentation tracing (`ibd_clade` cores → precursors and descendants)

Across all `14,766` `ibd_clade` cores (`fit` carriers with exact core date interval `[core_min_ce, core_max_ce]` and primary macro-region/country):
1. Identify all physically overlapping `rare_pair` clusters (`3,131` clusters) and partition them strictly by the core's own `fit` carriers into:
   - **Core-carried nested clusters:** mean `P(Z >= 1)` among the core's `fit` carriers `>= 0.35` with `>= 2` `fit` core carriers at `P >= 0.5` (`>= 1` observed rare marker).
   - **Matched uncarried overlapping control clusters:** physically overlapping the **same** `ibd_clade` cores with mean `P(Z >= 1) < 0.05` among the core's `fit` carriers.
2. Evaluate strictly on **disjoint `catalog + reference` individuals** (`10,342` people, zero overlap with `fit`):
   - Measure **precursor lookback** (`core_min_ce - earliest_disjoint_carrier_ce`) and **descendant persistence** (`latest_disjoint_carrier_ce - core_max_ce`) among confident disjoint carriers (`P >= 0.8`).
   - Test **geographic/corridor continuity**: compare the fraction of disjoint earlier precursors and later descendants falling inside the core's own macro-region and country for *core-carried* nested clusters versus *matched uncarried overlapping* control clusters at the same cores (paired Wilcoxon test across cores with both carried and uncarried overlapping clusters).
   - Export concrete worked examples of dated cores traced backward to earlier `< 0.5 cM` precursors and forward to later fragmented `< 0.5 cM` descendants.

## Verification and stopping rule

Run `audits/biographies.py` twice on the pinned Linux compute environment (`--workers 4` and `--workers 3`, `OPENBLAS_NUM_THREADS=1`, `-W error`) and require byte-identical JSON outputs (`cmp`). Keep `atlas-catalog` (`91f503e7...`), `studies/`, and package version (`0.1.0`) unchanged, verify `pattern_atlas` stdlib-only isolation, `verify.py`, and `unittest discover -s tests`. Do not retune archetype thresholds or era boundaries after inspecting held-out validation results.
