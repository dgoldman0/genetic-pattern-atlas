# Prospective Modularity, Fragmentation, and Partner Reuse Across `cis` and `trans` Scales

Testing whether a pattern's early internal organization (`H0–H1`, before `−1000` astronomical years, fitted strictly on `catalog`) predicts how that pattern evolves in held-out later families (`H2–H4`, `−1000` onward) exposes a sharp physical boundary between linked single-chromosome (`cis`) haplotypes and unlinked multi-chromosome (`trans`) constellations across `13,152` dated ancient genomes.

1. **In `cis`, early internal LD modularity strongly predicts late coupling and outperforms physical map order (`Modules M1a–M1b`).** Across `929` `local_combination` edges (`PC10`-adjusted), early discovery coupling adds `ΔR² = +0.439` (`WestEurasia`, partial Spearman `ρ = 0.639`, `p = 0.001`; `fit_only` `+0.365`) and `+0.493` (`Global`, `ρ = 0.624`, `p = 0.001`; `fit_only` `+0.426`) beyond genetic map distance (`gap_cm`, `log1p(gap_cm)`) and early carrier frequencies. Across `865` non-overlapping `4`-window cis blocks (`<= 6 cM`), early learned `2+2` sub-blocks match late held-out sub-blocks more often than physical adjacency (`226 / 379` [`59.6%`] vs. `177 / 379` [`46.7%`] in `WestEurasia`; `180 / 275` [`65.5%`] vs. `130 / 275` [`47.3%`] in `Global`, both `p = 0.001` and replicating on `fit_only`), and retain a roughly two-to-one advantage even on blocks where early coupling disagrees with physical adjacency (`101 / 209` vs. `52 / 209` in `WestEurasia`; `79 / 147` vs. `29 / 147` in `Global`, both `p = 0.001`).
2. **In `trans`, prospective continuity tracks fixed-geography macro-demography globally while inverting under West Eurasian admixture turnover (`Modules M2a–M2b`).** Under fixed geography (`Tier 2`), early coupling across `6,858` unique `Global` pairs strongly predicts late coupling (`partial ρ = 0.522`, `ΔR² = +0.213`, `p = 0.001`; `fit_only` `+0.188`), and `hpat_e7a7b55f1bc9`'s early `catalog` `H0–H1` spectral split (`[1, 2, 3, 10, 11, 15, 22]` vs. `[4, 5, 6, 7, 9, 12, 14, 16, 18]`, keeping `5, 6, 7, 12` together) reproduces its late held-out split at `ARI = 0.749` (`p = 0.001`). Removing `LOCO PC1..PC10` (`Tier 3`) reduces global pair `ΔR²` by `12×` (`+0.017`; `fit_only +0.003`) and collapses median parent `ARI` from `0.173` to `0.026`. Inside `WestEurasia` (`16` continuous countries), the relationship inverts: early `Tier 2` coupling predicts **steeper subsequent dissolution** (`partial ρ = −0.279` on `Z_Δζ`, `p = 0.001`; within-minus-cross `Z_Δζ = −0.669` across `34 / 35` parents, `p = 0.001`) because early Paleolithic/Mesolithic/Neolithic multi-chromosome sub-blocks were preferentially broken apart by later admixture.
3. **Detached fragments do not enter new combinations above null expectations in either `cis` or `trans` (`Modules M1c, M2c`).** Although catalog-dissolving `local_combination` edges replicate negatively on held-out families (`51 / 65` in `WestEurasia`, `64 / 82` in `Global`), their surviving parts form new `0.25–5.0 cM` `PC10`-adjusted flanking links no more often than stable parts or `19` horizon permutations (`2 / 130` parts in `WestEurasia`, perm null `[2.0, 4]`, `p = 0.65`, `AUC = 0.480`; `5 / 164` in `Global`, perm null `[4.0, 7]`, `p = 0.35`, `AUC = 0.496`). Across chromosomes, dissolving constituents also sit at or below the permutation null in every scope and tier (`p = 0.90–1.00`), with `0 / 5` and `0 / 7` fixed-geography branch-separated new partners for the two halves of `hpat_47457fdc7b69` and `0 / 4` for `hpat_a23560e85d63`.

All analyses follow the [pre-registered design](MODULARITY_FATE_DESIGN.md) (`a175bbd`) and are archived in [modularity_fate.json](modularity_fate.json) (SHA-256 `34215e37f6ab94adb2db577d7ac34b397a5d29658ba500c9859cf095702ab3cd`, byte-identical across `12`- and `8`-worker runs).

## Module M1 (`cis`): Physical modularity, fragment alignment, and partner reuse

### M1a. Early `cis` organization predicting late coupling and dissolution beyond map distance

Every test controls for `[gap_cm, log1p(gap_cm), min(p_early), max(p_early)]` and computes block- or chromosome-clustered `999`-permutation `p`-values strictly on `LOCO PC1..PC10`-adjusted held-out families:

| Cis object & scope | Predictor (`catalog` `H0–H1`) | Held-out outcome (`H2–H4`) | `n` pairs | Partial `ρ` (`heldout_all`) | `R²` base → full (`ΔR²`) | Perm `p` | `fit_only` `ΔR²` (partial `ρ`) |
|---|---|---|---:|---:|---|---:|---|
| `local_combination` · `WestEurasia` | `zeta_early_cat` | `late_zeta` | `916` | **`+0.6386`** | `0.0989 → 0.5377` (**`+0.4389`**) | `0.001` | `+0.3650` (`+0.5697`) |
| `local_combination` · `Global` | `zeta_early_cat` | `late_zeta` | `929` | **`+0.6238`** | `0.0971 → 0.5906` (**`+0.4935`**) | `0.001` | `+0.4257` (`+0.5657`) |
| `local_combination` · `WestEurasia` | `zeta_early_cat` | `Z_Δζ` | `916` | `−0.2315` | `0.0219 → 0.0809` (`+0.0590`) | `0.001` | `+0.0402` (`−0.1920`) |
| `local_combination` · `Global` | `zeta_early_cat` | `Z_Δζ` | `929` | `−0.2060` | `0.0271 → 0.0701` (`+0.0430`) | `0.001` | `+0.0287` (`−0.1476`) |
| `4`-window blocks · `WestEurasia` | `zeta_early_cat` | `late_zeta` | `5,114` | **`+0.2893`** | `0.0191 → 0.2374` (**`+0.2183`**) | `0.001` | `+0.1439` (`+0.2357`) |
| `4`-window blocks · `Global` | `zeta_early_cat` | `late_zeta` | `5,127` | **`+0.3325`** | `0.0187 → 0.2967` (**`+0.2780`**) | `0.001` | `+0.1891` (`+0.2716`) |
| `4`-window blocks · `WestEurasia` | `same_early_subblock` | `late_zeta` | `5,034` | **`+0.1447`** | `0.0195 → 0.0469` (`+0.0274`) | `0.001` | `+0.0216` (`+0.1334`) |
| `4`-window blocks · `Global` | `same_early_subblock` | `late_zeta` | `5,064` | **`+0.1650`** | `0.0194 → 0.0541` (`+0.0347`) | `0.001` | `+0.0253` (`+0.1413`) |

Two mechanisms govern `cis` edge fate. First, **absolute late coupling is heavily encoded in early local haplotype structure**: genetic map distance and allele frequencies explain `9.7%–9.9%` of late `local_combination` variance (`1.9%` in `4`-window blocks), whereas adding early `catalog` coupling raises explained variance to `53.8%–59.1%` (`23.7%–29.7%` in `4`-window blocks), replicating on strict `fit_only`. Second, **temporal change (`Z_Δζ`) relates negatively to early coupling** (`partial ρ = −0.232` to `−0.206` on `local_combination`s, `−0.088` on `4`-window blocks, all `p = 0.001`). That negative slope reflects a recombination ceiling: strongly linked early segments have coupling left to lose across millennia, whereas already uncoupled early pairs sit near zero and cannot dissolve further.

### M1b. Prospective `cis` fragment alignment versus physical map order

Across all `865` non-overlapping `4`-window cis blocks (`<= 6 cM`), restricting to blocks powered across all `6` pairs in both eras with late edge spread `>= 0.10` tests whether `2+2` sub-blocks discovered strictly on `catalog` `H0–H1` match late held-out `H2–H4` sub-blocks better than always pairing physically adjacent windows (`01|23`):

| Scope & subset | Eligible blocks | Learned match (`heldout_all`) | Physical match (`heldout_all`) | Learned vs. physical (`fit_only`) | Mean contrast gain `Δ(learned − phys)` (`p`) |
|---|---:|---:|---:|---:|---:|
| `WestEurasia` · all eligible | `379` | **`226 / 379`** (`59.6%`) | `177 / 379` (`46.7%`) | `212 / 379` vs. `163 / 379` | `+0.0179` (`0.001`) |
| `WestEurasia` · early differs from physical | `209` | **`101 / 209`** (`48.3%`) | `52 / 209` (`24.9%`) | `98 / 209` vs. `49 / 209` | `+0.0324` (`0.001`) |
| `Global` · all eligible | `275` | **`180 / 275`** (`65.5%`) | `130 / 275` (`47.3%`) | `174 / 275` vs. `124 / 275` | `+0.0212` (`0.001`) |
| `Global` · early differs from physical | `147` | **`79 / 147`** (`53.7%`) | `29 / 147` (`19.7%`) | `80 / 147` vs. `30 / 147` | `+0.0397` (`0.001`) |

Unlike the short `0.5 cM` split-marker quartet comparison in [CONCORDANCE.md](CONCORDANCE.md), where physical order outscored learned pairings (`716 / 1,339` vs. `610 / 1,339`), multi-window `1.5–6 cM` haplotype structure retains non-trivial sub-block identity over millennia: even when early coupling favors a non-adjacent pairing, that early sub-block recovers the late held-out sub-block roughly twice as often as physical adjacency.

### M1c. Post-dissolution `cis` partner reuse

Classifying `local_combination` edges strictly on **`catalog`** (`H0–H1 -> H2–H4`) avoids outcome-selection bias on held-out individuals (`51 / 65` catalog-dissolving edges retain negative `Z_Δζ` on `heldout_all` in `WestEurasia`, `14 / 65` at `<= −2.5`; `64 / 82` negative and `13 / 82` at `<= −2.5` in `Global`). Testing all neighboring unmasked `short_ld` leading windows (`0.25–5.0 cM`, same chromosome arm) on `heldout_all` and `fit_only` finds no excess new-partner formation for dissolving parts:

| Scope (`PC10`) | Dissolving parts with new partner (`total`) | `19`-perm horizon null `[med, max]` (`p`) | Stable parts with new partner (`total`) | Mann–Whitney `max Z_Δζ` (`AUC`, `p₂`) | Covariate-adjusted `partial r` (`p₂`) |
|---|---:|---|---:|---:|---:|
| `WestEurasia` | `2 / 130` (`2`; `fit 2/2`) | `[2.0, 4]` (`0.65`) | `24 / 1,030` (`24`; null `[22, 28]`) | `0.480` (`0.461`) | `−0.022` (`0.463`) |
| `Global` | `5 / 164` (`5`; `fit 5/5`) | `[4.0, 7]` (`0.35`) | `28 / 1,164` (`28`; null `[26, 36]`) | `0.496` (`0.616`) | `−0.015` (`0.592`) |

Surviving `< 0.5 cM` fragments persist when their `1–2.5 cM` combinations dissolve, yet they do not systematically lock onto new `0.25–5.0 cM` partners above the background turnover rate of intact templates. Recombination breaks combinations into free-floating local segments rather than driving deterministic reassembly into new high-LD blocks.

## Module M2 (`trans`): Cross-chromosome modularity, demographic turnover, and partner reuse

### M2a–M2b. Deduplicated pair fate and within-parent sub-block alignment

Evaluating all `324` persistent `L >= 6` `Global` nodes (`6,858` unique cross-chromosome pairs; `258` `L >= 8` parents) and `35` persistent `WestEurasia` nodes (`2,065` unique pairs; `35` `L >= 8` parents) across progressive control tiers separates global demographic stability from West Eurasian admixture disruption:

| Scope & tier | Pair `late_zeta` partial `ρ` (`ΔR²`, `p`) | Pair `Z_Δζ` partial `ρ` (`ΔR²`, `p`) | Parent median `ARI` (`held` / `fit`) | Parents sig contrast `p <= 0.05` | Parent within − cross `late_zeta` (`p`) | Parent within − cross `Z_Δζ` (`p`) |
|---|---|---|---|---:|---:|---:|
| `Global` · `Tier 1` raw | `+0.3905` (`+0.073`, `0.001`) | `−0.1755` (`+0.031`, `0.001`) | — | — | — | — |
| `Global` · `Tier 2` fixed geo (`11` panels) | **`+0.5218`** (**`+0.213`**, `0.001`) | `−0.0285` (`+0.0001`, `0.449`) | **`0.1733`** / `0.0333` | `89 / 258` | **`+0.0345`** (`0.001`) | `−0.044` (`0.130`) |
| `Global` · `Tier 3` `PC10` | `+0.1241` (`+0.017`, `0.001`) | `−0.0001` (`+0.0002`, `0.351`) | `0.0263` / `−0.0125` | `33 / 258` | `+0.0009` (`0.278`) | `+0.004` (`0.892`) |
| `WestEurasia` · `Tier 1` raw | `−0.2356` (`+0.029`, `0.001`) | `−0.3524` (`+0.082`, `0.001`) | — | — | — | — |
| `WestEurasia` · `Tier 2` fixed geo (`16` countries) | **`−0.1665`** (`+0.016`, `0.001`) | **`−0.2787`** (`+0.051`, `0.001`) | `−0.0212` / `−0.0322` | `5 / 35` | `−0.0031` (`0.302`) | **`−0.669`** (`0.001`) |
| `WestEurasia` · `Tier 3` `PC10` | `+0.0141` (`+0.0003`, `0.559`) | `−0.0674` (`+0.005`, `0.015`) | `−0.0223` / `−0.0366` | `1 / 35` | `+0.0032` (`0.020`) | `+0.060` (`0.371`) |

Three landmark dossiers illustrate the exact physical contrast:

- **`hpat_e7a7b55f1bc9` (`Global`, `L = 16`, enclosing `5, 6, 7, 12`):** Under `Tier 2` fixed geography, the early `catalog` `H0–H1` bipartition splits `[1, 2, 3, 10, 11, 15, 22]` from `[4, 5, 6, 7, 9, 12, 14, 16, 18]`—grouping all four `hpat_a23560e85d63` chromosomes together—and matches the late held-out split (`[1, 2, 3, 9, 10, 11, 15, 22]` vs. `[4, 5, 6, 7, 12, 14, 16, 18]`) at **`ARI = 0.749`** on both `heldout_all` and `fit_only` (`late contrast = +0.191`, `p = 0.001`). Under `Tier 3 PC10`, `heldout_all` retains `ARI = 0.531` (`contrast = +0.020`, `p = 0.001`) while strict `fit_only` drops to `ARI = −0.044`.
- **`hpat_47457fdc7b69` (`WestEurasia`, `L = 12`, dissolving hunter-gatherer core):** Under `Tier 2` fixed geography, early sub-blocks retain only modest overlap with late splits (`ARI = 0.183`, `fit_only 0.177`, `contrast = +0.025`, `p = 0.009`) while *both* within-block and cross-block edges experience steep dissolution (`mean Z_Δζ = −2.82` within vs. `−2.55` across). Under `Tier 3 PC10`, `heldout_all` `ARI = 0.392` fails both contrast calibration (`p = 0.257`) and `fit_only` (`ARI = −0.059`).
- **`hpat_685c92bd9ef3` (`WestEurasia`, `L = 16`, `H3` Carpathian concentration):** Early `H0–H1` internal structure does not anticipate the late `H3` organization under either `Tier 2` (`ARI = −0.044`, `contrast p = 0.223`) or `Tier 3` (`heldout_all ARI = −0.050`, `p = 0.162`).

### M2c. Cross-chromosome post-dissolution partner reuse

Testing whether constituents of `catalog`-dissolving cross-chromosome edges gain branch-separated new cross-chromosome partners (`z_early < 1.5`, `z_late >= 2.5`, `Z_Δζ >= +2.5`, and `|zeta_late(w, dropped)| <= 0.60 * |zeta_late(u, w)|`) yields no excess over `19` horizon permutations or stable constituents:

| Scope & tier | Dissolving parts with new partner (`total`; `fit +`) | `19`-perm horizon null `[med, max]` (`p`) | Stable parts with new partner (`total`) | Mann–Whitney `max Z_Δζ` (`AUC`, `p₂`) | Landmark fragment dossiers |
|---|---|---|---:|---:|---|
| `Global` · `Tier 2` fixed geo | `87 / 210` (`187`; `56 / 187`) | `[567.0, 763]` (`1.00`) | `47 / 75` (`143`) | `0.525` (`0.530`) | `hpat_a23560e85d63`: `0 / 4` (`0` partners) |
| `Global` · `Tier 3` `PC10` | `175 / 257` (`629`; `350 / 629`) | `[2092.0, 2249]` (`1.00`) | `17 / 22` (`79`) | `0.571` (`0.376`) | `hpat_a23560e85d63`: `2 / 4` (`2` partners, `fit 1/2`) |
| `WestEurasia` · `Tier 2` fixed geo | `4 / 52` (`16`; `11 / 16`) | `[63.0, 118]` (`1.00`) | `41 / 43` (`404`) | `0.033` (`0.001`)* | `hpat_47457fdc7b69`: `0 / 5` and `0 / 7` |
| `WestEurasia` · `Tier 3` `PC10` | `25 / 59` (`53`; `44 / 53`) | `[72.0, 111]` (`0.90`) | `16 / 24` (`45`) | `0.409` (`0.312`) | `hpat_47457fdc7b69`: `1 / 5` (`fit 1/1`) and `2 / 7` (`fit 2/2`) |

*(\*In `WestEurasia Tier 2`, dissolving constituents form substantially **fewer** new partners than stable constituents [`4 / 52` vs. `41 / 43`, `AUC = 0.033`], because dissolving hunter-gatherer loci lost population-level covariance while late-expanding regional constellations added edges.)*

## Scientific interpretation and scope limits

Study 1 resolves `Q1–Q3` with an explicit regime separation:

- **Physical modularity (`cis`) persists prospectively beyond map order, without driving reassembly.** Across `1.5–6 cM`, early local haplotype sub-blocks predict late coupling and sub-block structure well above genetic distance alone, yet when `1–2.5 cM` links dissolve by recombination, their surviving `< 0.5 cM` pieces scatter across diverse backgrounds rather than preferentially forming new linked combinations.
- **Demographic modularity (`trans`) reflects macro-regional persistence or regional turnover, not modular particle recombination.** Globally, stable continental sub-structure preserves early sub-blocks (`ARI = 0.749` on `hpat_e7a7b55f1bc9` under fixed geography) before largely vanishing after `LOCO PC1..PC10` removal. Inside `WestEurasia`, major Holocene admixture preferentially broke apart the strongest early multi-chromosome sub-blocks without systematically recruiting their detached loci into new branch-separated combinations.
- **Scope limits.** Catalog `short_ld` templates and `hierarchical.json` node sets were originally discovered on all `catalog` families; prospective isolation here applies strictly to early-vs.-late coupling estimation (`catalog H0–H1`) and held-out family evaluation (`heldout_all` and `fit_only`).

## Verification and reproduction

Two independent runs of `audits/modularity_fate.py` on Linux (`Python 3.13.18`, `NumPy 2.5.5`, Discovery `0.9.0 / 0.2.6 / 0.5.0` at `ffe1594`, `OPENBLAS_NUM_THREADS=1`, `-B -W error`) at `--workers 12` (`176.7 s`) and `--workers 8` (`209.0 s`) produced byte-identical canonical JSON outputs (`cmp` exit `0`, `39,447` bytes, SHA-256 `34215e37f6ab94adb2db577d7ac34b397a5d29658ba500c9859cf095702ab3cd`).

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
OUT=$(mktemp -d "$PWD/work/modularity_fate.XXXXXXXX")
nice -n 10 python3 -B -W error -m audits.modularity_fate \
  --store work/archives/atlas-catalog/store \
  --release-dir "$RELEASE" --panel-dir "$PANEL" \
  --hierarchical-json audits/hierarchical.json \
  --out "$OUT/primary.json" --workers 12
nice -n 10 python3 -B -W error -m audits.modularity_fate \
  --store work/archives/atlas-catalog/store \
  --release-dir "$RELEASE" --panel-dir "$PANEL" \
  --hierarchical-json audits/hierarchical.json \
  --out "$OUT/repeat.json" --workers 8
cmp "$OUT/primary.json" "$OUT/repeat.json"
cmp audits/modularity_fate.json "$OUT/primary.json"
```
