# Constituent Replacement and the Operational Horizon of Pattern Identity

Measuring how much constituent loss or replacement a pattern sustains before losing predictive identity on held-out ancient families (`Module I1`) or graph-chain continuity across simulated transitions (`Module I2`) separates three distinct identity regimes across `13,152` dated ancient genomes.

1. **Shedding peripheral loci preserves adjusted predictive identity far longer than replacing constituents with distractors, while core loci carry disproportionate residual weight (`Module I1a`).** Across `25` `Global` patterns (`24` biographies plus `hpat_a23560e85d63`), `20 / 25` exceed `99` stratified controls at baseline (`f = 0`) after `LOCO PC1..PC10`, assay, and coverage adjustment (median held-out SSE gain `+6.18%`), whereas `0 / 5` `WestEurasia` patterns pass once `PC1..PC10` is removed (median `+0.12%`). On the `20` passing `Global` patterns, progressive **dropout** retains predictive identity through a median `f_50 = 75%` and `f_null = 72.5%`, and removing low-cohesion peripheral members first outperforms removing high-cohesion core members first by `+2.80` percentage points at `25%` dropout (`18 / 25` patterns, `p = 0.002`) and `+4.42` points at `50%` dropout (`19 / 24`, `p = 0.001`)—an asymmetry absent in raw unadjusted scores (`p = 0.57–0.67`). By contrast, **replacing** dropped loci with frequency-matched same-chromosome substitutes cuts median `f_null` by more than half, to **`22%`** (random substitutes) and **`33%`** (ancestry-matched substitutes, cosine `0.91–0.99`).
2. **Macro-ancestry replacement exposes interchangeable demographic markers versus tighter sub-modules (`hpat_a23560e85d63` vs. `hpat_e7a7b55f1bc9`).** Without ancestry adjustment (`raw`), replacing `100%` of constituents with ancestry-matched same-chromosome substitutes leaves held-out prediction almost untouched (`hpat_e7a7b55f1bc9`: `+16.32% → +15.17%`; `hpat_a23560e85d63`: `+17.37% → +15.73%`; `hpat_47457fdc7b69`: `+1.25% → +3.99%`). After `PC1..PC10` adjustment, `hpat_e7a7b55f1bc9` drops below zero at baseline (`−0.14%`), whereas its embedded `4`-chromosome sub-module `hpat_a23560e85d63` (`5, 6, 7, 12`) holds `+2.21%` (`4 / 4` leave-one-out folds exceeding all `99` controls) before crossing `f_null = 33%` under both random and ancestry-matched replacement (dropping to `+0.01%` and `+0.64%` at `100%` replacement). Among the `20` adjusted-significant `Global` patterns, `16 / 20` are pure rare-cluster (`rc = 12–16`) definitions previously shown to carry faint residual probability correlations with sparse joint family flags ([PATTERN_LIVES.md](PATTERN_LIVES.md)); every embodied `local_combination`-majority pattern (`4 / 4`) hits random-replacement `f_null` by `17%–33%`.
3. **Overlap chaining hits a mathematical turnover-versus-false-bridge frontier, while predictive carrier identity drops to zero at complete replacement (`Module I2`).** Across `128` paired ancient-DNA simulations of a `6`-constituent pattern swapping `k = 0..4` loci per step versus independent false-bridge controls sharing `2 / 6` (`bridge_2`) or `3 / 6` (`bridge_3`) loci, exact `true carriers` expose a sharp trade-off: requiring `tau = 0.67` (`>= 4/6` overlap) blocks `0 / 128` false bridges on both `bridge_2` and `bridge_3` and chains `k = 1` (`16.7%` per step, `116 / 128`), yet collapses to `0 / 128` at `k >= 2` (`33.3%` per step). Lowering `tau` to `0.50` chains `k = 2–3` (`117–120 / 128`) but falsely chains `bridge_3` in `125 / 128` (`97.7%`) trials (`114 / 128` full false chains); lowering `tau` to `0.33` chains `k = 4` (`121 / 128`) but falsely chains both `bridge_2` (`123 / 128`) and `bridge_3` (`121 / 128`). Under authentic `sparse` `1240K` gaps and population replacement, `6`-member clique chaining collapses across all `k` (`0–5 / 128` full chains, `0 / 128` under biased site loss) while single-step false bridging still reaches `55–56 / 128` (`bridge_2`) and `26–27 / 128` (`bridge_3`) at `tau <= 0.50`. Meanwhile, held-out carrier-score correlation with the original `t = 0` group drops strictly to zero (`+0.008` true carriers, `+0.018` sparse) the moment `0 / 6` original constituents remain (`k = 2`, step `t = 3`), even when graph chaining links `t = 0` to `t = 4`.

All analyses follow the [pre-registered design](IDENTITY_HORIZON_DESIGN.md) (`a175bbd`) and are archived in [identity_horizon.json](identity_horizon.json) (SHA-256 `da27db9d94a9e8c9f7a21ef58cbfad6541d05b1a41b3186081a87bac513946d8`, byte-identical across `12`- and `8`-worker runs).

## Module I1: Empirical predictive-identity degradation curves

### I1a. Cross-chromosome (`trans`) dropout, replacement, and core-versus-periphery asymmetry

Evaluated on `8,273` `catalog` discovery families and `1,853` disjoint `fit_only` replication families using separate contiguous marker halves per constituent (`99` stratified country/period/assay predictor shuffles per step):

| Scope & regime | Patterns passing baseline (`f = 0`) | Median base gain | Dropout `f_50` / `f_null` median | Random-replace `f_50` / `f_null` median | Ancestry-replace `f_50` / `f_null` median | Periph − Core gain at `25%` (`p`) | Periph − Core gain at `50%` (`p`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Global` · `adjusted` (`PC10` + tech) | **`20 / 25`** | `+6.18%` | `0.75` / `0.73` | `0.44` / **`0.22`** | `0.84` / **`0.33`** | **`+2.80 pp`** (`0.002`) | **`+4.42 pp`** (`0.001`) |
| `Global` · `raw` (unadjusted) | `9 / 25` | `+10.77%` | `0.83` / `0.67` | `0.67` / `0.25` | `> 1.0` / `0.29` | `+0.33 pp` (`0.673`) | `−0.61 pp` (`0.572`) |
| `WestEurasia` · `adjusted` | **`0 / 5`** | `+0.12%` | — | — | — | `−0.06 pp` (`0.133`) | `−0.09 pp` (`0.449`) |
| `WestEurasia` · `raw` | `2 / 5` | `+1.34%` | `0.83` / `0.83` | `0.37` / `0.27` | `0.80` / `0.23` | `+0.30 pp` (`0.539`) | `−0.33 pp` (`0.739`) |

Separating the `20` adjusted-significant `Global` patterns by constituent type sharpens the operational boundary:

- **`16 / 20` are pure `rare_pair` definitions (`rc = 12` or `16`, `lc = 0`).** These include all three definitions that remain above controls at `>= 50%` random replacement (`hpat_9161b25f904e` `+20.63%`, `hpat_9f81ebe8c208` `+34.25%`, `hpat_4a20144f85de` `+17.14%`), whose adjusted associations were previously documented as residual probability covariance with minimal joint physical family carriage ([PATTERN_LIVES.md](PATTERN_LIVES.md)).
- **`4 / 20` are embodied `local_combination`-majority definitions.** All four lose adjusted predictive identity above controls by `17%–33%` random replacement: `hpat_cf7b47cd6965` (`L = 16`, `+0.32%`, `rand f_null = 0.17`, `anc f_null = 0.17`), `hpat_9b0bd72a54e9` (`L = 16`, `+2.39%`, `0.25` / `0.33`), `hpat_61eb71f9e898` (`L = 12`, `+1.64%`, `0.22` / `0.67`), and **`hpat_a23560e85d63`** (`L = 4`, `+2.21%`, `0.33` / `0.33`).

### Landmark predictive-degradation dossiers

| Pattern (`scope`, `L`, sub `PC10` cosine) | Mode | Base `f = 0` (`folds > null`) | Dropout `f_50` / `f_null` | Random replace `f = 0.33–0.50` → `1.00` (`f_null`) | Ancestry-matched replace `f = 0.33–0.50` → `1.00` (`f_null`) |
|---|---|---|---|---|---|
| **`hpat_e7a7b55f1bc9`** (`Global`, `16`, `0.983`) | `adjusted` | `−0.14%` (`1/4`) | — / — | `−0.39%` → `−0.07%` (—) | `−0.27%` → `−0.77%` (—) |
| **`hpat_e7a7b55f1bc9`** (`Global`, `16`, `0.983`) | `raw` | **`+16.32%`** (`4/4`) | `0.83` / `0.67` | `+7.65%` → `+0.16%` (`0.33`) | **`+16.95%` → `+15.17%`** (`0.67`) |
| **`hpat_a23560e85d63`** (`Global`, `4`, `0.990`) | `adjusted` | **`+2.21%`** (`4/4`) | `0.67` / `0.67` | `+1.58%` → `+0.01%` (`0.33`) | `+1.18%` → `+0.64%` (`0.33`) |
| **`hpat_a23560e85d63`** (`Global`, `4`, `0.990`) | `raw` | **`+17.37%`** (`3/4`) | `0.67` / `0.33` | `+8.45%` → `−0.74%` (`0.33`) | **`+16.95%` → `+15.73%`** (`0.33`) |
| **`hpat_45081b20fea5`** (`WE`, `6`, `0.980`) | `adjusted` / `raw` | `+0.15%` (`1/6`) / `+1.74%` (`4/6`) | — / `> 0.80` | `raw: +0.21% → −0.61%` (`0.20`) | `raw: +2.16% → +0.36%` (`0.20`) |
| **`hpat_47457fdc7b69`** (`WE`, `12`, `0.910`) | `adjusted` / `raw` | `+0.01%` (`1/4`) / `+1.25%` (`1/4`) | `0.11` / `0.67` | `raw: +0.74% → −0.08%` (`0.00`) | `raw: +2.69% → +3.99%` (`0.00`) |

Across `96` historical period-to-period transitions of the `24` worldwide biographies (`53` with nonzero active-set Jaccard turnover `1 − J`), cross-period held-out prediction gain correlates weakly negatively with turnover in `raw` mode (`r = −0.208`, `p = 0.049`, `ρ = −0.050`) and shows no degradation in `adjusted` mode (`r = +0.128`, `p = 0.211`), consistent with observed historical fluctuations remaining small (`median J = 0.917`) and concentrated in peripheral members.

### I1b. Single-chromosome (`cis`) `4`-window split-half degradation

Across `242` eligible unmasked `4`-window cis blocks (`>= 16` markers/window, predicting window `3` from the unweighted mean of windows `0, 1, 2` on disjoint contiguous marker halves under `PC10` adjustment), only `7 / 242` (`Global`) and `6 / 242` (`WestEurasia`) exceed all `99` controls at baseline (mean gain `−0.11%` / `−0.06%`), because unweighted averaging over `1–5 cM` dilutes the closest linked neighbor with distant windows. On those passing blocks, dropping or replacing a single predictor window (`1 / 3 = 33.3%`) reaches `f_null = 0.333` in both scopes.

## Module I2: Simulated Ship-of-Theseus turnover-versus-false-bridge phase boundary

Evaluated across `128` paired seeds (`4` catalog banks × `32` seeds, `12,747` ancestry markers, projection max error `2.84 × 10⁻¹⁴`) on a `6`-constituent pattern under `LOCO PC1..PC10` + assay + coverage adjustment:

| Scenario (`k` swapped / step or bridge overlap) | Regime | `tau = 0.67` chain (`br 1→2`) | `tau = 0.50` chain (`br 1→2`) | `tau = 0.33` chain (`br 1→2`) | `tau = 0.20` chain (`br 1→2`) | Held-out `corr(G_t, G_0)` across `t = 0..4` |
|---|---|---:|---:|---:|---:|---|
| `turn_k0` (`0%` / step) | `carriers` / `sparse` | `116/128` / `5/128` | `116/128` / `4/128` | `116/128` / `4/128` | `116/128` / `4/128` | `0.995, 0.995, 0.995, 0.995, 0.995` |
| `turn_k1` (`16.7%` / step) | `carriers` / `sparse` | **`116/128`** / `0/128` | `116/128` / `0/128` | `116/128` / `0/128` | `116/128` / `0/128` | `carriers: 0.995 → 0.531` (`sparse: → 0.428`) |
| `turn_k2` (`33.3%` / step) | `carriers` / `sparse` | `0/128` / `0/128` | **`117/128`** / `2/128` | `117/128` / `2/128` | `117/128` / `2/128` | `0.995, 0.839, 0.549, `**`0.008`**`, 0.534`* |
| `turn_k3` (`50.0%` / step) | `carriers` / `sparse` | `0/128` / `0/128` | **`120/128`** / `0/128` | `118/128` / `0/128` | `118/128` / `0/128` | `0.995, 0.719, `**`−0.002`**`, 0.728, 0.995`* |
| `turn_k4` (`66.7%` / step) | `carriers` / `sparse` | `0/128` / `0/128` | `0/128` / `2/128` | **`121/128`** / `2/128` | `121/128` / `2/128` | `0.995, 0.542, 0.545, 0.995, 0.531`* |
| **`bridge_2`** (`2/6` overlap, independent `H`) | `carriers` | **`0/128`** (`0/128`) | **`0/128`** (`4/128`) | **`113/128`** (**`123/128`**) | `113/128` (`123/128`) | `0.995, 0.995, 0.551, 0.545, 0.526` |
| **`bridge_2`** (`2/6` overlap, independent `H`) | `sparse` | `0/128` (`0/128`) | `1/128` (**`55/128`**) | `1/128` (**`56/128`**) | `1/128` (`56/128`) | `0.995, 0.995, 0.460, 0.452, 0.415` |
| **`bridge_3`** (`3/6` overlap, independent `H`) | `carriers` | **`0/128`** (`0/128`) | **`114/128`** (**`125/128`**) | `114/128` (`121/128`) | `114/128` (`121/128`) | `0.995, 0.995, 0.725, 0.724, 0.722` |
| **`bridge_3`** (`3/6` overlap, independent `H`) | `sparse` | `0/128` (`6/128`) | `1/128` (**`27/128`**) | `1/128` (`26/128`) | `1/128` (`26/128`) | `0.995, 0.995, 0.612, 0.612, 0.596` |
| `population_null` (replacement only) | all regimes | `0/128` (`0/128`) | `0/128` (`0/128`) | `0/128` (`0/128`) | `0/128` (`0/128`) | — |

*(\*In the `12`-locus modular turnover window, `turn_k2` reaches `0 / 6` original loci at `t = 3`, `turn_k3` at `t = 2`, and `turn_k4` wraps partially at later steps; at the first `100%`-replaced step, carrier-score correlation with `G_0` drops to `+0.008` [`turn_k2`, `t = 3`] and `−0.002` [`turn_k3`, `t = 2`] under true carriers, and `+0.018` / `+0.009` under sparse observations. Moderate coupling `mod_k1` / `mod_k2` yields `0 / 128` sparse chains and `2–4 / 128` true-carrier chains; biased site removal yields `0 / 128` full chains across every turnover case.)*

Two structural limits govern turnover identity:

1. **Set-overlap tracking cannot separate fast turnover from independent accidental overlap.** Any overlap threshold `tau` permitting per-step replacement `r = k / L` requires `tau <= 1 − r`, which immediately admits false chaining across any independent pattern sharing `>= 1 − r` of its loci (`bridge_3` at `tau = 0.50`: `125 / 128` false bridges; `bridge_2` at `tau = 0.33`: `123 / 128` false bridges). Under authentic `sparse` ancient coverage on a `6`-constituent clique (`15` pairwise edges per period), full five-period chaining fails even at `k = 0` (`4–5 / 128`) while single-step false bridging persists (`55 / 128` on `bridge_2` at `tau = 0.50`).
2. **Transitive chaining decouples completely from predictive carrier identity at `100%` replacement.** Even under noise-free true carriers where `tau = 0.50` chains `t = 0` through `t = 4` (`117–120 / 128`), the group's carrier score becomes statistically orthogonal to the original `t = 0` group (`r = −0.002` to `+0.008`) as soon as zero original constituents remain.

## Continuous-differentiation checkpoint

Per the [pre-registered stopping rule](IDENTITY_HORIZON_DESIGN.md#stopping-decision-and-verification-rules), no well-embodied empirical pattern (`local_combination`-majority or `WestEurasia` definition) maintained residual `PC10`-adjusted held-out predictive identity above `99` controls across `>= 50%` random constituent replacement (`0 / 5` in `WestEurasia`; `0 / 4` embodied `Global` patterns, with `hpat_a23560e85d63` reaching `f_null = 0.33` for both random and ancestry-matched replacement). The three `Global` patterns exceeding `50%` random replacement are pure `rare_pair` probability-residual clusters with sparse physical joint carriage. **Keep the continuous pattern differentiation study deferred** ([PATTERN_QUESTIONS.md](PATTERN_QUESTIONS.md)).

## Verification and reproduction

Two independent runs of `audits/identity_horizon.py` on Linux (`Python 3.13.18`, `NumPy 2.5.5`, Discovery `0.9.0 / 0.2.6 / 0.5.0` at `ffe1594`, `OPENBLAS_NUM_THREADS=1`, `-B -W error`) at `--workers 12` (`335.7 s`) and `--workers 8` (`436.2 s`) produced byte-identical canonical JSON outputs (`cmp` exit `0`, `92,333` bytes, SHA-256 `da27db9d94a9e8c9f7a21ef58cbfad6541d05b1a41b3186081a87bac513946d8`).

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
OUT=$(mktemp -d "$PWD/work/identity_horizon.XXXXXXXX")
nice -n 10 python3 -B -W error -m audits.identity_horizon \
  --store work/archives/atlas-catalog/store \
  --release-dir "$RELEASE" --panel-dir "$PANEL" \
  --evolution-json audits/evolution.json \
  --hierarchical-json audits/hierarchical.json \
  --out "$OUT/primary.json" --workers 12
nice -n 10 python3 -B -W error -m audits.identity_horizon \
  --store work/archives/atlas-catalog/store \
  --release-dir "$RELEASE" --panel-dir "$PANEL" \
  --evolution-json audits/evolution.json \
  --hierarchical-json audits/hierarchical.json \
  --out "$OUT/repeat.json" --workers 8
cmp "$OUT/primary.json" "$OUT/repeat.json"
cmp audits/identity_horizon.json "$OUT/primary.json"
```
