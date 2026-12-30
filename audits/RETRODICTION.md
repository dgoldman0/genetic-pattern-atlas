# Symmetric Forward-versus-Backward Structure Retrodiction

Placing backward retrodiction (`H3–H4 -> H0–H1`, `>= 0 CE` predicting `< −1000 BCE`) and forward forecasting (`H0–H1 -> H3–H4`) on an exact symmetric footing across `13,152` dated ancient genomes—with both natural cohorts and `20` regionally matched sample-size parity draws—yields three findings that separate recombination filtering along chromosomes from demographic erasure across chromosomes.

1. **In `cis`, late internal LD retrodicts early pair coupling as well as—and under matched sample sizes slightly better than—forward forecasting, while identifying older inner cores far beyond physical distance (`Modules R1a–R1b`).** Across `5,114–5,124` internal pairs inside `865` unmasked `4`-window cis blocks (`<= 6 cM`, `LOCO PC1..PC10`-adjusted), backward retrodiction achieves `partial ρ = 0.300` (`ΔR² = +0.211`, `AUROC = 0.757`) in `WestEurasia` and `0.316` (`ΔR² = +0.246`, `AUROC = 0.782`) in `Global`, compared with `0.268` (`+0.193`) and `0.306` (`+0.241`) forward. Under exact sample-size parity (`20` draws), backward `partial ρ` remains higher than forward by `+0.039` (`WestEurasia`, `fit_only +0.047`) and `+0.023` (`Global`, `fit_only +0.032`)—reflecting recombination acting as a one-way survival filter where links surviving to `H3–H4` were predominantly already linked in `H0–H1`. Among `720` (`WestEurasia`) and `745` (`Global`) decisive blocks, the strongest late adjacent `PC10` LD identifies the earliest-coupled adjacent edge `61.4%` (`442 / 720`) and `60.0%` (`447 / 745`) of the time (`61.1%` and `60.3%` after residualizing out `gap_cm`), versus `35.6%` and `36.4%` for shortest physical gap (`p = 0.001`). By contrast, split-half four-point quartet topology (`Module R1c`, `242` blocks) sits inside the `16`-shuffle null in both directions (`31.4%–37.8%`).
2. **In `trans`, backward reconstructability tracks whether the enclosing demography persisted or dissolved (`Module R2`).** Globally under fixed geography (`Tier 2`, `11` continuous panels, `258` `L >= 8` parents), backward retrodiction matches or slightly exceeds forward forecasting on pair ordering (`ρ = 0.658` vs. `0.638`, `AUROC = 0.822` vs. `0.818`; per-parent `mean ρ = 0.567` vs. `0.515`, `p = 0.001`, replicating on `fit_only`), and `hpat_e7a7b55f1bc9`'s late `H3–H4` internal structure recovers its early `H0–H1` bipartition at `ARI = 1.000` (`contrast = +0.170`, `p = 0.004`). Once `LOCO PC1..PC10` is removed (`Tier 3`), global retrodiction falls sharply (`AUROC = 0.637`, parity-matched `ρ = 0.137`, parent `ARI = 0.031`).
3. **Admixture dissolution inside `WestEurasia` erases early `trans` configurations from late internal structure.** Across all `35` persistent West Eurasian `L >= 8` parents, `Tier 2` pair correlations across the `1,000`-year buffer turn negative (`FWD ρ = −0.271`, `BWD ρ = −0.217`) and `Tier 3 PC10` sits at chance in both directions (`AUROC = 0.506` forward, `0.467` backward). On the dissolving early hunter-gatherer core `hpat_47457fdc7b69`, early structure retains a weak forward trace (`Tier 2 edge ρ = +0.129`, `contrast p = 0.002`; `Tier 3 edge ρ = +0.106`, `fit_only +0.147`), whereas backward retrodiction from `H3–H4` collapses completely (`Tier 2 edge ρ = −0.024`, `ARI = −0.059`, `p = 0.974`; `Tier 3 edge ρ = −0.142`, `fit_only −0.131`, `p = 0.830`).

All analyses follow the [pre-registered design](RETRODICTION_DESIGN.md) (`a175bbd`) and are archived in [retrodiction.json](retrodiction.json) (SHA-256 `963ab1a217b8df4d5d9f747810be6987e67443a4afebf2fbb562034252d18d1c`, byte-identical across `12`- and `8`-worker runs).

## Module R1 (`cis`): Symmetric multi-window retrodiction, core age, and split-half quartets

### R1a. Pairwise `cis` retrodiction (`E = H0–H1` vs. `L = H3–H4`, `H2` buffer excluded)

Across all `865` non-overlapping unmasked `4`-window cis blocks (`<= 6 cM`), predictors are fit strictly on `catalog` and targets are evaluated on disjoint `heldout_all` and `fit_only`, both at natural sample sizes and across `20` regionally matched parity draws (`min(N_E, N_L)` per stratum):

| Scope & mode | Direction | Natural `heldout_all` partial `ρ` (`ΔR²`, `AUROC`) | Natural `fit_only` partial `ρ` (`ΔR²`) | Parity-matched `heldout_all` partial `ρ` `[IQR]` (`AUROC`) | Parity-matched `fit_only` partial `ρ` `[IQR]` (`AUROC`) | Within-block `ρ` mean (`p` of `Fwd − Bwd`) |
|---|---|---:|---:|---|---|---:|
| `WestEurasia PC10` | Forward (`E → L`) | `+0.2680` (`+0.193`, `0.767`) | `+0.2151` (`+0.122`) | `+0.2346` `[0.230, 0.238]` (`0.750`) | `+0.1864` `[0.182, 0.190]` (`0.698`) | `0.230` (`p = 0.232`) |
| `WestEurasia PC10` | Backward (`L → E`) | **`+0.2997`** (`+0.211`, `0.757`) | **`+0.2510`** (`+0.154`) | **`+0.2742`** `[0.270, 0.280]` (`0.741`) | **`+0.2344`** `[0.227, 0.236]` (`0.733`) | `0.253` (`Δ = −0.023`) |
| `Global PC10` | Forward (`E → L`) | `+0.3057` (`+0.241`, `0.776`) | `+0.2504` (`+0.160`) | `+0.2603` `[0.257, 0.265]` (`0.757`) | `+0.2053` `[0.199, 0.210]` (`0.704`) | `0.249` (`p = 0.496`) |
| `Global PC10` | Backward (`L → E`) | **`+0.3158`** (`+0.246`, `0.782`) | **`+0.2583`** (`+0.172`) | **`+0.2843`** `[0.280, 0.286]` (`0.757`) | **`+0.2360`** `[0.233, 0.240]` (`0.736`) | `0.263` (`Δ = −0.013`) |
| `WestEurasia raw` | Forward / Backward | `+0.3337` / `+0.3770` (`0.773` / `0.774`) | `+0.2681` / `+0.3313` | — | — | `0.281` / `0.317` (`p = 0.057`) |
| `Global raw` | Forward / Backward | `+0.6503` / `+0.6233` (`0.839` / `0.837`) | `+0.5873` / `+0.5651` | — | — | `0.522` / `0.509` (`p = 0.346`) |

Every partial correlation above residualizes out `[gap_cm, log1p(gap_cm)]`, and distance-residualized AUROC remains `0.750–0.771` in `PC10` mode. Under exact sample-size parity, pooled backward `partial ρ` exceeds forward across every single one of the `20` parity draws (`median diff Fwd − Bwd = −0.039`, `IQR [−0.044, −0.035]` in `WestEurasia`; `−0.023`, `[−0.029, −0.017]` in `Global`, both replicated on `fit_only` at `−0.047` and `−0.032`). Recombination explains this direction: early `cis` links decay stochastically going forward, whereas links that remain coupled in `H3–H4` have passed a multi-millennial survival filter and therefore retrodict early coupling cleanly. Within individual blocks (`839` `WestEurasia`, `843` `Global`), per-block `ρ` and top-1 pair accuracy are symmetric (`310 / 839` forward vs. `305 / 839` backward in `WestEurasia`; `305 / 843` vs. `315 / 843` in `Global`).

### R1b–R1c. Core-age retrodiction and split-half quartet transfer

| Test (`PC10`-adjusted) | `WestEurasia` | `Global` |
|---|---|---|
| **R1b. Core-age retrodiction (`argmax zeta_cat_L` vs. `argmin gap_cm`)** | `720` decisive blocks: late LD **`442 / 720` (`61.4%`)**, dist-resid late LD **`440 / 720` (`61.1%`)** vs. shortest gap `256 / 720` (`35.6%`), `Δ = +25.8 pp` (`p = 0.001`) | `745` decisive blocks: late LD **`447 / 745` (`60.0%`)**, dist-resid late LD **`449 / 745` (`60.3%`)** vs. shortest gap `271 / 745` (`36.4%`), `Δ = +23.6 pp` (`p = 0.001`) |
| **R1c. Split-half `4`-window quartets (`242` eligible blocks, `>= 16` markers/win)** | Forward `38 / 121` (`31.4%`, phys `34.7%`, shuf `26.1%–37.7%`); Backward `31 / 93` (`33.3%`, phys `30.1%`, shuf `26.7%–40.4%`) | Forward `37 / 115` (`32.2%`, phys `31.3%`, shuf `26.9%–38.5%`); Backward `31 / 82` (`37.8%`, phys `31.7%`, shuf `23.7%–40.4%`) |

Late `cis` LD therefore strongly retrodicts *which* adjacent sub-block inside a `1.5–6 cM` locus was already coupled millennia earlier—far beyond genetic map spacing—whereas forcing disjoint marker halves into four-point quartet trees across `1.5–6 cM` hits the noise floor symmetrically in both directions.

## Module R2 (`trans`): Multi-chromosome retrodiction across control tiers

Evaluating `258` persistent `L >= 8` `Global` parents (`6,858` unique pairs) and `35` persistent `WestEurasia` parents (`2,065` unique pairs) across all three control tiers:

| Scope & tier | Unique pairs `heldout_all` (`Fwd ρ / AUC` vs. `Bwd ρ / AUC`) | Parity-matched pairs `Fwd ρ` vs. `Bwd ρ` (`med diff`) | Per-parent `edge ρ` `Fwd` vs. `Bwd` (`p`; `fit_only p`) | Per-parent `ARI` `Fwd` vs. `Bwd` (`p`) | Per-parent contrast `Fwd` vs. `Bwd` (`p`) |
|---|---|---|---|---|---|
| `Global` · `Tier 1` raw | `0.574 / 0.713` vs. `0.608 / 0.758` | `0.589` vs. `0.730` (`−0.141`) | `0.625` vs. `0.655` (`0.002`; `0.957`) | `0.229` vs. `0.234` (`0.789`) | `0.023` vs. `0.028` (`0.157`) |
| `Global` · `Tier 2` fixed geo | **`0.638 / 0.818`** vs. **`0.658 / 0.822`** | — | `0.515` vs. **`0.567`** (`0.001`; `0.001`) | `0.175` vs. `0.202` (`0.180`) | `0.028` vs. **`0.041`** (`0.005`) |
| `Global` · `Tier 3` `PC10` | `0.179 / 0.596` vs. `0.223 / 0.637` | `0.114` vs. `0.137` (`−0.028`) | `0.206` vs. `0.237` (`0.016`; `0.001`) | `0.059` vs. `0.031` (`0.041`) | `0.001` vs. `0.003` (`0.249`) |
| `WestEurasia` · `Tier 1` raw | `−0.247 / 0.311` vs. `−0.136 / 0.429` | `−0.253` vs. `−0.132` (`−0.121`) | `0.186` vs. `0.143` (`0.091`; `0.520`) | `0.071` vs. `0.088` (`0.451`) | `0.006` vs. `0.027` (`0.014`) |
| `WestEurasia` · `Tier 2` fixed geo | `−0.271 / 0.321` vs. `−0.217 / 0.363` | — | `0.116` vs. `0.144` (`0.444`; `0.740`) | `−0.001` vs. `0.071` (`0.010`) | `−0.001` vs. `0.026` (`0.005`) |
| `WestEurasia` · `Tier 3` `PC10` | `+0.004 / 0.506` vs. `−0.038 / 0.467` | `+0.004` vs. `−0.028` (`+0.037`) | `+0.049` vs. `−0.023` (`0.011`; `0.519`) | `−0.018` vs. `−0.007` (`0.699`) | `+0.002` vs. `+0.007` (`0.205`) |

### Landmark regime dossiers: stable continental demography versus admixture dissolution

| Pattern & tier | Forward (`E → L`): `edge ρ` (`fit_only`), `ARI`, contrast (`p`) | Backward (`L → E`): `edge ρ` (`fit_only`), `ARI`, contrast (`p`) | Interpretation |
|---|---|---|---|
| **`hpat_e7a7b55f1bc9`** (`Global`, `L = 16`) · `Tier 2` fixed geo | `0.816` (`0.631`), `ARI = 0.749`, `+0.235` (`0.002`) | `0.749` (`0.630`), **`ARI = 1.000`**, `+0.170` (`0.004`) | Stable continental substructure permits symmetric two-way reconstruction |
| **`hpat_e7a7b55f1bc9`** (`Global`, `L = 16`) · `Tier 3 PC10` | `0.297` (`0.159`), `ARI = 0.531`, `+0.022` (`0.002`) | `0.268` (`0.192`), `ARI = 0.348`, `+0.014` (`0.062`) | Modest residual sub-deme signal beyond `PC10` in both directions |
| **`hpat_47457fdc7b69`** (`WE`, `L = 12`) · `Tier 2` fixed geo | `+0.129` (`+0.076`), `ARI = 0.033`, **`+0.031`** (`0.002`) | **`−0.024`** (`−0.042`), `ARI = −0.059`, `−0.062` (`0.974`) | Admixture dissolution erases early hunter-gatherer grouping from late `H3–H4` structure |
| **`hpat_47457fdc7b69`** (`WE`, `L = 12`) · `Tier 3 PC10` | `+0.106` (`+0.147`), `ARI = 0.177`, `+0.010` (`0.142`) | **`−0.142`** (`−0.131`), `ARI = 0.027`, `−0.014` (`0.830`) | Same directional erasure after `PC10` removal |
| **`hpat_685c92bd9ef3`** (`WE`, `L = 16`) · `Tier 2` fixed geo | `+0.119` (`+0.023`), `ARI = −0.050`, `+0.039` (`0.084`) | `+0.135` (`+0.039`), `ARI = 0.000`, `−0.011` (`0.728`) | Late `H3` Carpathian concentration does not retrodict an early sub-block |

## Scientific interpretation and scope limits

Study 2 clarifies what late internal structure can and cannot reconstruct about earlier configurations (`Q4`):

- **Surviving physical `cis` LD is genuinely retrodictive.** Because recombination erodes linked blocks asymmetrically over time, late `cis` LD inside a `1.5–6 cM` window retains a clear signature of which adjacent sub-blocks were coupled millennia earlier (`60%–61%` top-edge accuracy vs. `36%` for physical gap, `AUROC = 0.76–0.78`), even under exact sample-size parity. This does not recover extinct sister branches or fine four-point quartet trees on split marker halves.
- **Cross-chromosome (`trans`) retrodiction succeeds only where the underlying demographic partition persisted.** On stable global continental divisions (`hpat_e7a7b55f1bc9` under fixed geography), late structure reconstructs the early split symmetrically (`ARI = 1.000`); where Holocene admixture dissolved an early regional structure (`hpat_47457fdc7b69` in `WestEurasia`) or where `LOCO PC1..PC10` removes macro-ancestry (`WestEurasia Tier 3`), backward reconstruction collapses to chance.

## Verification and reproduction

Two independent runs of `audits/retrodiction.py` on Linux (`Python 3.13.18`, `NumPy 2.5.5`, Discovery `0.9.0 / 0.2.6 / 0.5.0` at `ffe1594`, `OPENBLAS_NUM_THREADS=1`, `-B -W error`) at `--workers 12` (`178.8 s`) and `--workers 8` (`219.9 s`) produced byte-identical canonical JSON outputs (`cmp` exit `0`, `24,092` bytes, SHA-256 `963ab1a217b8df4d5d9f747810be6987e67443a4afebf2fbb562034252d18d1c`).

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
OUT=$(mktemp -d "$PWD/work/retrodiction.XXXXXXXX")
nice -n 10 python3 -B -W error -m audits.retrodiction \
  --store work/archives/atlas-catalog/store \
  --release-dir "$RELEASE" --panel-dir "$PANEL" \
  --hierarchical-json audits/hierarchical.json \
  --out "$OUT/primary.json" --workers 12
nice -n 10 python3 -B -W error -m audits.retrodiction \
  --store work/archives/atlas-catalog/store \
  --release-dir "$RELEASE" --panel-dir "$PANEL" \
  --hierarchical-json audits/hierarchical.json \
  --out "$OUT/repeat.json" --workers 8
cmp "$OUT/primary.json" "$OUT/repeat.json"
cmp audits/retrodiction.json "$OUT/primary.json"
```
