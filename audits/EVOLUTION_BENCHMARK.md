# Multi-Chromosome Pattern Evolution: Identifiability Benchmark Results

Evaluating the [pre-registered seven-regime benchmark](EVOLUTION_BENCHMARK_DESIGN.md) across `1,116` real `atlas-catalog` loci, `13,152`-genome horizon sample schedules, authentic ancient callability masks, and `LOCO PC1..PC10` covariates (`3,488` held-out evaluation replicates across `Grids M1–M4`, `5,408` ladder-replicates plus `224` disjoint calibration replicates, verified byte-identical across `16`- and `12`-worker runs) establishes where multi-chromosome pattern identity through change is resolvable on ancient DNA—and where phase ambiguity and sparsity enforce strict abstention.

1. **Null control, ghost-refuge abstention, and unanchored Ship-of-Theseus tracking clear their `L3` gates, while overall `L3` precision misses the `90%` Phase 2 gate (`94 / 164`, `57.3%`).** On `Grid M1` (`Mixed` tier, `L = 4` chromosomes, `C = 12` candidates, `L3` authentic ancient sparsity), `EvolutionTracker` passed `5 / 6` pre-registered gates: **`0 / 64`** false histories on synthetic smooth PC drift (`N1a`), **`0 / 64`** on the real-genome empirical permutation null (`N1b`, vs. `45 / 64` false histories for `Unadjusted_Raw`), **`32 / 32`** proper `ABSTAIN_GAP` and **`0 / 32`** false reassembly calls on hard unsampled-refuge gaps (`N2a`), and **`19 / 42` (`45.2%`)** recall on unanchored Ship-of-Theseus histories (`H1b`: `14 / 21` `H1b_loc`, `5 / 21` `H1b_all`, vs. `1 / 42` for `AnchoredCore`). Overall precision among non-abstained `H1–H5` calls reached **`94 / 164` (`57.3%`)**, missing the `>= 90%` gate (`Gate 3`).
2. **A single failure mode drives most `L3` precision errors: pseudohaploid `K = 2 → K = 1` collapse turns Fusion (`H3`) and Branching (`H2a`) into apparent continuous descent (`H1`).** On phased diploid `L1`, `EvolutionTracker` achieved `268 / 310` (`86.5%`) precision and `0.823` macro F1 (`H2a` `55/64` recall / `90.2%` precision; `H3` `46/64` / `93.9%`; `H4` `55/64` / `94.8%`; `H5` `60/64` / `84.5%`; `H1b` `37/42` [`88.1%`]). Moving to complete pseudohaploid `L2` (zero missingness, losing only copy phase) collapsed `H2a` recall from `55/64` to `9/64` (`35/64` miscalled `H1`) and `H3` from `46/64` to `20/64` (`35/64` miscalled `H1`); adding ancient sparsity (`L3`) further reduced `H2a` to `0/64` and `H3` to `1/64`, with `38/64` `H3` and `9/64` `H2a` trials falling into `H1` (`47 / 70` of all positive errors). By contrast, Disintegration + Reassembly (`H4`: `50/64` recall, `84.8%` precision on `M1 L3`; `31/32` recall, `31/32` [`96.9%`] precision on `Rare_L4`) and disjoint-locus convergence (`H5a`: `22/32` recall on `M1 L3`; `16/17` [`94.1%`] precision on `Mixed_L6`) remained well-separated.
3. **Multi-chromosome breadth (`L = 2 → 4 → 6`) and rare-anchored soft pooling govern practical ancient resolution.** In `Grid M2` (`3 × 3` tier × breadth on `L3`), two-chromosome pairs (`L = 2`) sat at or below the resolution floor (`0/160` recall for `Common` and `Mixed`; `0.274` macro F1 for `Rare`). Expanding from `L = 2` to `L = 4` to `L = 6` chromosomes lifted `Mixed` macro F1 from `0.000 → 0.305 → 0.520` (`H1b` recall `0/21 → 7/21 → 15/21` [`71.4%`]; `H2a` `0/32 → 0/32 → 12/32` with `12/12` called correct; `H5` `16/17` called correct; `0/32` `N1` false histories; `16/16` `N2a` abstain). Soft multi-locus pooling beat `HardBinary` (`P >= 0.8`) by **`+0.2741` macro F1** (`95%` paired bootstrap CI `[+0.2278, +0.3178]`), `AnchoredCore` by **`+0.1344`** (`[+0.1007, +0.1656]`), and `Unadjusted_Raw` by **`+68.75` pp** in `N1` specificity (`[+57.33, +80.00]` pp).
4. **Higher-order four-cell conditional interactions (`Tier S2`, `Grid M3`) require phased diploid data.** On phased diploid `L1`, `EvolutionTracker` resolved `H2b` (structural inversion at constant composition), `H4b` (interaction decay and reassembly), and `H5a_S2` (disjoint isomorphic interaction) with **`170 / 170` called correct (`F1 = 0.936`)** on `Common` and **`152 / 153` (`99.4%`, `F1 = 0.876`)** on `Mixed` (`0/64` `N1_S2` false histories). Removing *cis* phase in complete pseudohaploid `L2` dropped recall to `3/192` (`1.6%`) on `Common` and `0/192` on `Mixed`, and `L3` ancient sparsity yielded `0/192` recall (`0/64` false histories).

All counts follow the [pre-registered design](EVOLUTION_BENCHMARK_DESIGN.md) without post-hoc threshold retuning and are pinned in [evolution_benchmark.json](evolution_benchmark.json) (SHA-256 `d303a56be1397084d82a5acbf1571a2c4d8bbe8137503a2eed7a5e5eafe0b24c`).

## Calibration (disjoint Calibration half, `L3`)

Across the `5` pre-specified threshold tuples evaluated strictly on the disjoint Calibration half (`split_half = 0`, `n = 32` replicates per regime on `L3`, `224` total replicates), all five candidates achieved `0 / 32` (`0.0%`) `N1a` FPR and `0 / 16` (`0.0%`) false `H4` calls on `N2a`:

| Candidate (`theta_adj`, `theta_k2`) | `N1a` FPR | `N2a` abstain / false `H4` | Precision (called) | Recall (`H1–H5`) | Macro F1 | `H1b` recall |
|---|---:|---:|---:|---:|---:|---:|
| **`(4.0, 3.0)` (selected)** | `0.0%` | `100.0%` / `0.0%` | `62.5%` | `31.3%` | **`0.3545`** | `38.1%` |
| `(5.5, 4.0)` | `0.0%` | `100.0%` / `0.0%` | `64.3%` | `28.1%` | `0.3374` | `38.1%` |
| `(7.0, 5.0)` | `0.0%` | `100.0%` / `0.0%` | `67.7%` | `27.5%` | `0.3349` | `33.3%` |
| `(9.0, 6.5)` | `0.0%` | `100.0%` / `0.0%` | `72.7%` | `25.0%` | `0.3208` | `33.3%` |
| `(12.0, 8.0)` | `0.0%` | `93.8%` / `0.0%` | `76.5%` | `24.4%` | `0.3159` | `33.3%` |

Because no candidate cleared `>= 90%` calibration precision on `L3` (due to `K = 2 → K = 1` collapse on `H2a`/`H3`), the calibration rule selected `(theta_adj = 4.0, theta_raw = 5.0, theta_k2 = 3.0, theta_decouple = 2.8, theta_flank_cont = 2.0, theta_flank_orth = -2.0)` by highest composite calibration F1 + abstention and froze it before touching the Evaluation half.

## Grid M1: Observation ladder (`L1 → L2 → L3`), confusion structure, and baselines

Evaluating the frozen tracker on the strictly disjoint Evaluation half (`split_half = 1`, `n = 64` per regime, `448` replicates per ladder, `Mixed` tier, `L = 4`, `C = 12`) separates finite-sample identifiability (`L1`), copy/phase loss (`L1 → L2`), and ancient missingness (`L2 → L3`):

| Ladder / Comparator (`Grid M1`) | Precision (called `k/n`) | Recall (`k/320`) | Macro F1 (`H1–H5`) | `H1b` recall (`k/42`) | `N1a` FPR (`k/64`) | `N2a` abstain (`k/32`) | `N2a` false `H4` | `N2b` rescued `H1` (`k/32`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`L1` Phased diploid (100%)** | `268/310` (`86.5%`) | `268/320` (`83.8%`) | **`0.8230`** | `37/42` (`88.1%`) | `0/64` (`0.0%`) | `31/32` (`96.9%`) | `1/32` | `27/32` (`84.4%`) |
| **`L2` Complete pseudohaploid (100%)** | `154/243` (`63.4%`) | `154/320` (`48.1%`) | `0.5210` | `28/42` (`66.7%`) | `3/64` (`4.7%`) | `32/32` (`100%`) | `0/32` | `28/32` (`87.5%`) |
| **`L3` Authentic ancient sparsity** | `94/164` (`57.3%`) | `94/320` (`29.4%`) | **`0.3183`** | **`19/42` (`45.2%`)** | **`0/64` (`0.0%`)** | **`32/32` (`100%`)** | **`0/32`** | `14/32` (`43.8%`) |
| ↳ `AnchoredCore` (`L3`) | `54/111` (`48.7%`) | `54/320` (`16.9%`) | `0.1839` | `1/42` (`2.4%`) | `0/64` (`0.0%`) | `32/32` (`100%`) | `0/32` | `14/32` |
| ↳ `HardBinary` (`P>=0.8`, `L3`) | `9/18` (`50.0%`) | `9/320` (`2.8%`) | `0.0442` | `0/42` (`0.0%`) | `4/64` (`6.3%`) | `32/32` (`100%`) | `0/32` | `0/32` |
| ↳ `Unadjusted_Raw` (no PCs, `L3`) | `92/151` (`60.9%`) | `92/320` (`28.8%`) | `0.2868` | `17/42` (`40.5%`) | **`44/64` (`68.8%`)** | `32/32` (`100%`) | `0/32` | `15/32` |
| ↳ `SingleLocus_Marginal` (`L3`) | `0/0` (`—`) | `0/320` (`0.0%`) | `0.0000` | `0/42` (`0.0%`) | `0/64` (`0.0%`) | `32/32` (`100%`) | `0/32` | `0/32` |

On the **empirical real-genome permutation null (`N1b`, `64` replicates on `L3`)**, `EvolutionTracker` produced **`0 / 64` (`0.0%`)** false histories (`58` `N1`, `6` `ABSTAIN`), whereas `Unadjusted_Raw` produced **`45 / 64` (`70.3%`)** false evolutionary histories.

### Full `7 × 7` confusion and abstention matrices (`Grid M1`)

#### `L1` Phased diploid (`n = 64` per top-level regime)

| True \ Predicted | `H1` | `H2` | `H3` | `H4` | `H5` | `N1` | `ABSTAIN` | Key subtype breakdown |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`H1` Continuous descent** | **`52`** | `5` | `3` | `0` | `2` | `0` | `2` | `H1a` `15/22`; `H1b_all` `19/21`; `H1b_loc` `18/21` |
| **`H2` Branching (`H2a`)** | `6` | **`55`** | `0` | `0` | `0` | `0` | `3` | `55/64` (`85.9%` recall, `90.2%` precision) |
| **`H3` Fusion** | `16` | `1` | **`46`** | `0` | `0` | `0` | `1` | `H3a` `30/32`; `H3b` `16/32` (`14` → `H1`) |
| **`H4` Disint. + Reassem.** | `0` | `0` | `0` | **`55`** | `8` | `0` | `1` | `55/64` (`85.9%` recall, `94.8%` precision) |
| **`H5` Indep. emergence** | `0` | `0` | `0` | `1` | **`60`** | `0` | `3` | `H5a` `29/32`; `H5b` `31/32` |
| **`N1` PC-cline null (`N1a`)** | `0` | `0` | `0` | `0` | `0` | **`44`** | `20` | `0/64` false histories (`0.0%` FPR) |
| **`N2` Ghost refuge** | `27` | `0` | `0` | `2` | `1` | `0` | `34` | `N2a` **`31/32` `ABSTAIN`** (`1` `H4`); `N2b` **`27/32` `H1`** (`1` `H4`) |

#### `L3` Authentic ancient sparsity (`n = 64` per top-level regime)

| True \ Predicted | `H1` | `H2` | `H3` | `H4` | `H5` | `N1` | `ABSTAIN` | Key subtype breakdown |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`H1` Continuous descent** | **`19`** | `1` | `0` | `1` | `3` | `0` | `40` | `H1a` `0/22` (`21` abstain); `H1b_all` `5/21`; `H1b_loc` **`14/21`** |
| **`H2` Branching (`H2a`)** | `9` | **`0`** | `2` | `1` | `8` | `0` | `44` | `K=2` collapses to `K=1` or `ABSTAIN` at `L=4` |
| **`H3` Fusion** | `38` | `0` | **`1`** | `5` | `0` | `0` | `20` | `H3a` `1/32` (`13`→`H1`); `H3b` `0/32` (`25`→`H1`) |
| **`H4` Disint. + Reassem.** | `0` | `0` | `0` | **`50`** | `0` | `0` | `14` | `50/64` (`78.1%` recall, `84.8%` precision) |
| **`H5` Indep. emergence** | `0` | `0` | `0` | `2` | **`24`** | `0` | `38` | `H5a` **`22/32`** (`68.8%`); `H5b` `2/32` (`29` abstain) |
| **`N1` PC-cline null (`N1a`)** | `0` | `0` | `0` | `0` | `0` | **`54`** | `10` | `0/64` false histories (`0.0%` FPR) |
| **`N2` Ghost refuge** | `14` | `0` | `0` | `0` | `0` | `0` | `50` | `N2a` **`32/32` `ABSTAIN`** (`0` `H4`); `N2b` **`14/32` `H1`** (`0` `H4`) |

Two mechanistic diagnostics stand out in `M1 L3`:
- **Why `H1a` (`0/22`, `21` abstained) trailed `H1b_loc` (`14/21`):** In `Mixed` `L = 4`, the cyclic slot assignment (`short_ld`, `short_ld`, `local_combination`, `rare_pair`) placed both anchored slots of `H1a` on `short_ld`, so epoch `H2` (`slots 0, 1, 4, 5`) contained four `short_ld` windows and zero rare or `local_combination` loci—dropping that epoch below `theta_adj` and triggering `ABSTAIN_GAP`. By contrast, every epoch of `H1b_loc`'s sliding window retained one rare cluster and one `local_combination`. Under ancient sparsity, sustaining continuous multi-chromosome tracking requires at least one high-specificity rare or mesoscale constituent per epoch.
- **Why `H5b` dropped from `31/32` (`L1`) to `19/32` (`L2`) to `2/32` (`L3`):** Orthogonal *cis* flank swaps become statistically indistinguishable from recombination decay once flanking `short_ld` markers face `~50%` ancient missingness and pseudohaploid copy sampling; `29 / 32` trials properly abstained rather than making wrong calls.

### Paired `10,000`-resample bootstrap lifts over baselines (`Grid M1 L3`)

| Comparison (`EvolutionTracker` minus baseline) | Macro F1 diff (`95% CI`) | `N1` specificity diff (`95% CI`) |
|---|---:|---:|
| vs. `HardBinary` (`P >= 0.8`) | **`+0.2741`** (`[+0.2278, +0.3178]`) | **`+0.0625`** (`[+0.0141, +0.1290]`) |
| vs. `AnchoredCore` | **`+0.1344`** (`[+0.1007, +0.1656]`) | `0.0000` (`[0.0000, 0.0000]`) |
| vs. `SingleLocus_Marginal` | **`+0.3183`** (`[+0.2796, +0.3531]`) | `0.0000` (`[0.0000, 0.0000]`) |
| vs. `Unadjusted_Raw` | **`+0.0315`** (`[+0.0031, +0.0606]`) | **`+0.6875`** (`[+0.5733, +0.8000]`) |

## Grid M2: Frequency-tier × chromosome-breadth resolution map (`L3`)

Across all `9` cells (`n = 32` replicates per regime per cell, `2,016` evaluation replicates on `L3`), multi-chromosome breadth and rare-cluster specificity jointly control ancient-DNA identifiability:

| Cell (`Tier_L_C`, `L3`) | Precision (called) | Recall (`H1–H5`) | Macro F1 | `N1` FPR (`k/32`) | `N2a` abstain / false `H4` | `H1b` (`k/21`) | `H2` (`k/32`, prec) | `H3` (`k/32`, prec) | `H4` (`k/32`, prec) | `H5` (`k/32`, prec) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Common_L2_C8` | `—` | `0.0%` | `0.000` | `0/32` | `16/16` / `0` | `0/21` | `0` (`—`) | `0` (`—`) | `0` (`—`) | `0` (`—`) |
| `Common_L4_C12` | `75.0%` | `1.9%` | `0.033` | `0/32` | `16/16` / `0` | `3/21` | `0` (`—`) | `0` (`—`) | `0` (`—`) | `0` (`—`) |
| `Common_L6_C16` | `72.4%` | `13.1%` | `0.188` | `3/32` | `16/16` / `0` | `8/21` | `0` (`—`) | `0` (`—`) | `4` (`1.00`) | `6` (`0.67`) |
| `Mixed_L2_C8` | `0.0%` | `0.0%` | `0.000` | `0/32` | `16/16` / `0` | `0/21` | `0` (`—`) | `0` (`—`) | `0` (`—`) | `0` (`—`) |
| `Mixed_L4_C12` | `58.9%` | `26.9%` | `0.305` | `0/32` | `16/16` / `0` | `7/21` | `0` (`—`) | `0` (`—`) | `20` (`0.87`) | `16` (`0.67`) |
| **`Mixed_L6_C16`** | **`74.8%`** | **`48.1%`** | **`0.520`** | **`0/32`** | **`16/16` / `0`** | **`15/21`** | **`12` (`1.00`)** | `1` (`1.00`) | **`23` (`0.82`)** | **`16` (`0.94`)** |
| `Rare_L2_C8` | `46.3%` | `23.1%` | `0.274` | `0/32` | `16/16` / `0` | `1/21` | `0` (`—`) | `7` (`1.00`) | `21` (`0.62`) | `7` (`0.50`) |
| `Rare_L4_C12` | `56.9%` | `41.3%` | `0.439` | `0/32` | `16/16` / `0` | `6/21` | `2` (`1.00`) | `4` (`0.57`) | **`31` (`0.97`)** | `14` (`0.82`) |
| `Rare_L6_C16` | `59.8%` | `43.8%` | `0.479` | `0/32` | `13/16` / `3` | `8/21` | `6` (`1.00`) | **`15` (`0.75`)** | `25` (`0.71`) | `8` (`0.73`) |

Three structural boundaries emerge from `Grid M2`:
- **Two chromosomes (`L = 2`) are insufficient on `L3`:** `Common_L2` and `Mixed_L2` recover `0 / 160` histories, and even `Rare_L2` stalls at `0.274` F1 (`1/21` `H1b`, `0/32` `H2a`). Pooling across `4–6` chromosomes drives a steep resolution jump (`Mixed` F1 `0.000 → 0.305 → 0.520`).
- **Soft rare-cluster pooling outperforms `short_ld`-only templates despite lower prevalence:** At `L = 4`, `Rare_L4` ($\rho \in [0.02, 0.04]$) reaches `0.439` F1 (`31/32` `H4` at `96.9%` precision) versus `0.033` for `Common_L4` ($\rho \in [0.11, 0.22]$), because each observed rare minor allele supplies `20–50×` sharper carrier likelihood ratios under sparse pseudohaploid draws than common `K <= 4` templates.
- **`Mixed_L6` unlocks `H2a` Branching (`12/32` at `100%` precision) and `Rare_L6` unlocks `H3` Fusion (`15/32` at `75%` precision)** while `Mixed_L6` reaches `15/21` (`71.4%`) recall on unanchored `H1b` Ship-of-Theseus chains (`0/32` `N1` FPR, `16/16` `N2a` abstain). Note that `Rare_L6` also marks the onset of rare-gap slippage (`3/16` `N2a` false `H4`).

## Grid M3: Tier S2 higher-order conditional interactions (`L1 → L2 → L3`)

Evaluated across `n = 64` replicates per regime (`H2b`, `H4b`, `H5a_S2`, `N1_S2`; `512` replicates × `3` ladders), comparing `5`-horizon per-epoch tracking against a coarsened `3`-horizon split (`H0+H1`, `H2`, `H3+H4`):

| Tier & Ladder | Horizon split | Precision (called) | Recall (`k/192`) | Macro F1 | `H2b` (`k/64`) | `H4b` (`k/64`) | `H5a_S2` (`k/64`) | `N1_S2` FPR (`k/64`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `S2_Common` · **`L1`** | `5`-horizon | **`100.0%`** | **`88.5%`** | **`0.9356`** | `60/64` | `47/64` | `63/64` | `0/64` |
| `S2_Common` · `L1` | `3`-horizon | `100.0%` | `77.1%` | `0.8406` | `60/64` | `25/64` | `63/64` | `0/64` |
| `S2_Common` · **`L2`** | `5`-horizon | `100.0%` | **`1.6%`** | `0.0299` | `3/64` | `0/64` | `0/64` | `0/64` |
| `S2_Common` · **`L3`** | `5`-horizon | `—` | **`0.0%`** | `0.0000` | `0/64` | `0/64` | `0/64` | `0/64` |
| `S2_Mixed` · **`L1`** | `5`-horizon | **`99.4%`** | **`79.2%`** | **`0.8759`** | `62/64` | `44/64` | `46/64` | `0/64` |
| `S2_Mixed` · `L1` | `3`-horizon | `99.2%` | `68.2%` | `0.7805` | `62/64` | `23/64` | `46/64` | `0/64` |
| `S2_Mixed` · **`L2` / `L3`** | `5`- & `3`-horizon | `—` | **`0.0%`** | `0.0000` | `0/64` | `0/64` | `0/64` | `0/64` |

The drop occurs almost entirely at the **`L1 → L2` phase boundary** (`88.5% → 1.6%` on `Common`; `79.2% → 0.0%` on `Mixed`), before any ancient missingness enters: without *cis* copy phase, `trans` heterozygotes across two flanking windows dilute the four-cell diagonal contrast (`AXC / BXD` vs. `AXD / BXC`) below detection even at `100%` coverage. Coarsening from `5` to `3` horizons did not rescue `L2`/`L3` and lowered `L1` `H4b` recall (`47/64 → 25/64`) by blending `H0`'s intact signal with `H1`'s decoupled valley.

## Grid M4: Full-autosome decoy and sparse-tail stress checks (`L3`)

| Stress test (`Mixed`, `L = 4`, `L3`, `n = 32`/regime) | Precision (called) | Recall (`H1–H5`) | Macro F1 | `N1` FPR (`k/32`) | `N2a` abstain / false `H4` | `H1b` (`k/21`) | `H4` (`k/32`, prec) | `H5` (`k/32`, prec) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Baseline `Grid M2` (`C = 12`, `5` horizons) | `58.9%` | `26.9%` | `0.3049` | `0/32` | `16/16` / `0` | `7/21` | `20/32` (`0.87`) | `16/32` (`0.67`) |
| **`FullAutosome_C22`** (`C = 22` autosomes blind) | `56.9%` | `25.6%` | `0.2897` | `2/32` (`6.3%`) | `16/16` / `0` | `7/21` | `22/32` (`0.69`) | `11/32` (`0.79`) |
| **`SparseTail_8Era`** (`Paleo_Meso=349`, `Post_Med=374`) | `53.2%` | `15.6%` | `0.2075` | `0/32` | `16/16` / `0` | `6/21` | `7/32` (`0.70`) | `12/32` (`0.71`) |

Searching all `22` autosomes without active-chromosome hints (`C = 22`) preserved `95%` of `C = 12` macro F1 (`0.2897` vs. `0.3049`) with a modest `N1` FPR uptick (`2/32`), whereas unmerged sparse tail eras (`Paleo_Meso`/`Post_Med`) cut `H4` recall nearly threefold (`20/32 → 7/32`) while keeping false histories at `0/32` and `N2a` abstention at `16/16`.

## Phase 2 gate: what is empirically resolvable on `atlas-catalog` today

Applying the pre-registered gating rule strictly without post-hoc retuning partitions multi-chromosome pattern evolution on current unphased ancient DNA into three clear tiers:

| Regime / Tier | Current `L3` ancient-DNA status | Evidence & required upgrade to advance |
|---|---|---|
| **Null vs. discrete multi-chrom signal (`N1a`, `N1b`), ghost-refuge abstention (`N2a`)** | **Gate passed** (`0/64` `N1a`, `0/64` `N1b`, `32/32` `N2a` abstain, `0/32` false `H4`) | PC-tilted soft composite EM controls smooth macro-ancestry and real ancient background LD tightly. |
| **Disintegration + Reassembly (`H4a`) on `Rare` (`L = 4`) & Disjoint-locus Convergence (`H5a`) on `Mixed` (`L = 6`)** | **Admitted in narrow rare-anchored / `L >= 6` regime** (`H4a` `96.9%` prec on `Rare_L4`; `H5a` `94.1%` prec on `Mixed_L6`) | Requires `>= 4` rare-anchored or `>= 6` mixed chromosomes (`H0..H4` 5-horizon schedule). |
| **Branching (`H2a`) when called at `L = 6`** | **High called accuracy (`12/12` on `Mixed_L6`, `6/6` on `Rare_L6`), low recall (`12/32`, `6/32`); unresolvable at `L <= 4`** | Requires `L >= 6` chromosomes or diploid/imputed genotypes to prevent `K = 2 → K = 1` collapse. |
| **Unanchored Ship-of-Theseus (`H1b`) vs. Fusion (`H3`) / Branching (`H2a`) discrimination** | **Abstain-only on unphased `L = 4` (`H1` precision `23.8%` on `M1 L3`, `45.5%` on `Mixed_L6`)** | Although `H1b_loc` is recovered (`14/21` at `L=4`, `15/21` `H1b` at `L=6`), collapsed `H3` (`38/64`) and `H2a` (`9/64`) trials mimic `H1`. Separating `H1` from `H2a`/`H3` on ancient DNA requires either diploid imputed cohorts (approaching `L1`'s `86.5%` precision) or a dedicated pairwise pre-vs.-post exclusivity/fusion test that does not depend on single-epoch `K = 2` EM. |
| **Higher-order conditional interactions (`Tier S2`: `H2b`, `H4b`, `H5a_S2`) & orthogonal-flank origins (`H5b`)** | **Abstain-only on unphased pseudohaploid ancient DNA (`0/192` `S2` recall, `2/32` `H5b` on `L3`)** | Phase-limited (`L1` achieves `170/170` and `152/153` called accuracy, `F1 = 0.88–0.94`); directly motivates testing on phased diploid ancient imputations (`GLIMPSE2`) or modern phased controls (`1000G`). |

## Post-v1 patch verification: cross-epoch Fisher-`z` effect-size detector

To test whether aggregating within-epoch cross-chromosome residuals across early (`H0–H1`) versus late (`H2–H4`) periods resolves the `K = 2 → K = 1` Fusion (`H3`) and Branching (`H2a`) collapse without altering the frozen v1 benchmark record, we added a discovery-nominated, replication-scored Fisher-`z` effect-size change detector (`Z_Δζ = (ζ_late − ζ_early) / sqrt(1/W_early + 1/W_late)`) to `pattern_atlas/models/evolution.py`. Each test enforces explicit minimum joint observability weights (`min_pair_w = 80`, `min_excl_w = 20`) alongside exact-mask vectorized pairwise caching (`<= 10⁻¹²` parity with two-pass scalar correlations). Comparing inverse-variance-weighted correlation effect sizes rather than raw z-score growth—and refusing to treat unobserved pairs as zero correlation—prevents false evolutionary calls across all five synthetic negative controls in `tests/test_evolution.py`: static two-branch coexistence with `3×` sample growth, constant association with `N_early = 32` or `96` vs. `N_late = 1,024–1,500`, zero early joint observation across halves, and uneven `55%` vs. `0%` SNP missingness.

Re-calibrating strictly on the disjoint Calibration half (`split_half = 0`, `9` candidate tuples) and evaluating on both the paired v1 `Grid M1` seeds and a fresh unseen `evo-bench-v2` Evaluation split (`audits/evolution_benchmark_patch.json`, SHA-256 `075f968f851ca288a698b59f53683d9f537ad5e1f212d2e2e5f6512b6551c8f7`, verified byte-identical across `16`-worker `731.6 s` and `12`-worker `900.4 s` runs) yields the following updated resolution map:

| Evaluation slice (`patch v2`) | Precision (called `k/n`) | Recall (`k/n`) | Macro F1 (`H1–H5`) | `H2` (`k/n`, prec) | `H3` (`k/n`, prec) | `H4` (`k/n`, prec) | `H1b` (`k/n`) | `N1a` / `N1b` FPR | `N2a` abstain / false `H4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Paired v1 `Grid M1` · `L1` | `292/310` (`94.2%`) | `292/320` (`91.3%`) | **`0.8900`** | `60/64` (`60/62`, `96.8%`) | `61/64` (`61/63`, `96.8%`) | `55/64` (`55/58`, `94.8%`) | `37/42` | `0/64` / `—` | `31/32` / `1` |
| Paired v1 `Grid M1` · `L2` | `186/244` (`76.2%`) | `186/320` (`58.1%`) | `0.6380` | `19/64` (`19/23`, `82.6%`) | `42/64` (`42/44`, `95.5%`) | `50/64` (`50/57`, `87.7%`) | `28/42` | `3/64` / `—` | `32/32` / `0` |
| Paired v1 `Grid M1` · `L3` | `125/174` (`71.8%`) | `125/320` (`39.1%`) | `0.4564` | `1/64` (`1/1`) | `30/64` (`30/31`, `96.8%`) | `50/64` (`50/58`, `86.2%`) | `20/42` | `0/64` / `0/64` | `32/32` / `0` |
| **Unseen v2 `M1_L3` (`Mixed`, `L=4`)** | `127/166` (`76.5%`) | `127/320` (`39.7%`) | `0.4887` | `6/64` (`6/6`) | `29/64` (`29/30`, `96.7%`) | `44/64` (`44/48`, `91.7%`) | `16/42` | `0/64` / `0/64` | `31/32` / `1` |
| **Unseen v2 `Mixed_L6` (`L=6`, `L3`)** | **`106/119` (`89.1%`)** | `106/160` (`66.3%`) | **`0.7231`** | **`29/32` (`29/30`, `96.7%`)** | **`21/32` (`21/24`, `87.5%`)** | `21/32` (`21/26`, `80.8%`) | `13/21` | `2/32` / `—` | `16/16` / `0` |
| **Unseen v2 `Rare_L4` (`L=4`, `L3`)** | `103/128` (`80.5%`) | `103/160` (`64.4%`) | **`0.6930`** | `9/32` (`9/9`) | **`29/32` (`29/30`, `96.7%`)** | **`31/32` (`31/34`, `91.2%`)** | `10/21` | `0/32` / `—` | `16/16` / `0` |

On the unseen `evo-bench-v2` `M1_L3` split, `EvolutionTracker` beats `HardBinary` by `+0.4497` macro F1 (`95%` CI `[+0.3939, +0.5013]`), `AnchoredCore` by `+0.1464` (`[+0.1119, +0.1799]`, `H1b` `16/42` vs. `1/42`), `SingleLocus_Marginal` by `+0.4887` (`[+0.4361, +0.5369]`), and `Unadjusted_Raw` by `+62.50` pp in `N1a` specificity (`0/64` vs. `40/64`; `0/64` vs. `42/64` on `N1b`).

**Updated Phase 2 empirical gate:** Across `L3` ancient sparsity, the patched detector lifts macro F1 by `+0.14` to `+0.25` without inflating empirical `N1b` false histories (`0/64` on both `v1` and `v2`) or weakening `N2a` abstention (`32/32` on `v1`, `31/32` on `v2`, `16/16` on `Mixed_L6` and `Rare_L4`). Aggregate `Mixed L = 4` precision (`76.5%`) still sits below `90%` because `16/64` `H3` and `8/64` `H2a` trials fall back into `H1` when one parent relies on common `short_ld` windows. By contrast, **rare-anchored `L >= 4` (`Rare_L4`) and broad `L >= 6` (`Mixed_L6`) constellations** achieve `80.5–89.1%` overall precision—including `29/30` (`96.7%`) on `H2a` (`Mixed_L6`), `29/30` (`96.7%`) on `H3` (`Rare_L4`), and `31/34` (`91.2%`) on `H4a` (`Rare_L4`)—defining the concrete operating envelope for Phase 2 empirical evaluation on `atlas-catalog` (with `Tier S2`, `H5b`, and `L <= 3` remaining strictly abstain-only on unphased 1240K data).

## Decoupled existence and history confidence calibration

Static lookup over the small-`n` Phase 1 confusion tables (`n = 32` per regime in `Mixed_L6`, `n = 16` for `N2_gap`) conflates two distinct inferences—whether a multi-chromosome pattern exists in one or more periods versus which evolutionary trajectory generated it—and caps smoothed `Mixed_L6` continuity posteriors at `76.18%` regardless of signal strength or active competitor refutation. To resolve both limits without altering the frozen Phase 1 classification tree, `pattern_atlas/models/evolution.py` separates **Axis 1 (Pattern Existence)** from **Axis 2 (Evolutionary History)**, adds discovery-selected held-out refutation probes for Fusion (full-constellation weakest early balanced bipartition cut across all powered chromosomes, with carrier-active column masking and Kish effective carrier gating `min_cut_carriers = 8.0`) and Branching (most-exclusive late tripartition), and fits two bounded, regularized continuous calibrators strictly on the disjoint Phase 1 Calibration half (`split_half = 0`, `n = 960` replicates across `Mixed_L4`, `Rare_L4`, `Mixed_L6`, and `Mixed_L10`—with `H1b_loc` and `H1b_all` verified to enforce exact `0/L` endpoint overlap across all four strata—including intact `H1_intact`, static parallel `H1_static_k2`, and single-epoch `H_pulse` controls; `5`-fold CV L2 and temperature scaling).

Evaluating the frozen calibrator strictly out-of-sample on the unseen Evaluation half (`split_half = 1`, `960` simulated replicates plus `64` empirical `N1b` permutations, archived in [evolution_calibration.json](evolution_calibration.json), SHA-256 `f6e76114634fe0d6c15eb56c3f3fff5d5678528b980aa07e0375dcfce243c2e4`, verified byte-identical across `16`-worker `516.4 s` and `12`-worker `627.7 s` runs) yields:

| Out-of-sample metric (`split_half = 1`, `L3`) | Continuous calibrator | Legacy static table |
|---|---:|---:|
| Axis 1 Existence balanced Brier / NLL (`n = 960`) | **`0.0164`** / **`0.0661`** | `—` |
| Axis 1 `N1a` / `N1b` false `STRONG_EVIDENCE` existence | **`0/128`** / **`0/64`** | `—` |
| Axis 1 single-epoch `H_pulse` strong existence (`k/64`) | **`55/64`** (`51/64` history unresolved) | `—` |
| Axis 2 History balanced NLL / Brier (`n = 749` evaluable) | **`0.5642`** / **`0.2361`** | `0.9428` / `0.4333` |
| Axis 2 called ECE (`n = 514` called `H1–H5`) | **`0.0193`** | `0.1100` |
| Axis 2 `STRONG_EVIDENCE` (`P >= 0.85`) empirical precision | **`408/412` (`99.0%`)** | `88/89` (`98.9%`) |
| ↳ `H1` `STRONG_EVIDENCE` (`P >= 0.85`) empirical precision | **`99/100` (`99.0%`)** | `0/0` (`—`, max `0.776`) |
| ↳ `WEAK_EVIDENCE` (`P < 0.85`) empirical precision | `41/102` (`40.2%`; `36/37` false `H1` caught `< 0.85`) | `361/425` (`84.9%`) |

Every reliability bin tracks observed accuracy closely (`[0.00, 0.50)`: mean `0.169` vs. `11/66` [`0.167`]; `[0.50, 0.70)`: `0.589` vs. `11/16` [`0.688`]; `[0.70, 0.85)`: `0.777` vs. `19/20` [`0.950`]; `[0.85, 0.93)`: `0.898` vs. `39/41` [`0.951`]; `[0.93, 1.00)`: `0.988` vs. `369/371` [`0.995`]). On unseen `H1_intact`, `H1_static_k2`, and `H1b_loc` replicates, median calibrated `P(H1)` reaches `0.956`, `0.956`, and `0.993` (`19/19` strong on `H1b_loc`), while false `H1` calls from true `H2–H5` sit at median `P(H1) = 0.164` (`1/37` above `0.85`). All continuous SNR features saturate at the Phase 1 upper envelope (`max_dll = 250`, `sum_pos_dll = 600`, `L = 12`) and explicitly raise `out_of_envelope_high_snr = true` whenever real constellations exceed simulated SNR.

## Verification and reproduction

Two independent runs on the pinned Linux compute environment (Python `3.13.18`, NumPy `2.5.5`, Discovery `0.4.1`/`0.8.5`/`0.2.5`, `OPENBLAS_NUM_THREADS=1`) with `--workers 16` (`851.2 s`, `7,014.2 MiB` peak RSS) and `--workers 12` (`1,046.7 s`, `7,014.8 MiB` peak RSS) produced byte-identical v1 JSON reports (`cmp` exit `0`, `57,013` bytes, SHA-256 `d303a56be1397084d82a5acbf1571a2c4d8bbe8137503a2eed7a5e5eafe0b24c`). The post-v1 `--patch-eval` runs (`--workers 16`, `731.6 s`, `7,018.6 MiB`; `--workers 12`, `900.4 s`, `7,019.7 MiB`) likewise produced byte-identical JSON reports (`cmp` exit `0`, `34,679` bytes, SHA-256 `075f968f851ca288a698b59f53683d9f537ad5e1f212d2e2e5f6512b6551c8f7`), and the `--calibrate-evidence` runs (`--workers 16`, `516.4 s`, `7,013.8 MiB`; `--workers 12`, `627.7 s`, `7,014.0 MiB`) produced byte-identical canonical JSON calibration reports (`25,297` bytes, SHA-256 `f6e76114634fe0d6c15eb56c3f3fff5d5678528b980aa07e0375dcfce243c2e4`).

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
nice -n 15 python3 -B -W error -m audits.evolution_benchmark \
  --store work/archives/atlas-catalog/store \
  --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/evolution-primary.json --workers 16
nice -n 15 python3 -B -W error -m audits.evolution_benchmark \
  --store work/archives/atlas-catalog/store \
  --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/evolution-repeat.json --workers 12
cmp work/evolution-primary.json work/evolution-repeat.json
cmp audits/evolution_benchmark.json work/evolution-primary.json

# Post-v1 patch verification (paired v1 M1 + unseen evo-bench-v2)
nice -n 15 python3 -B -W error -m audits.evolution_benchmark --patch-eval \
  --store work/archives/atlas-catalog/store \
  --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/evolution-patch-primary.json --workers 16
nice -n 15 python3 -B -W error -m audits.evolution_benchmark --patch-eval \
  --store work/archives/atlas-catalog/store \
  --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/evolution-patch-repeat.json --workers 12
cmp work/evolution-patch-primary.json work/evolution-patch-repeat.json
cmp audits/evolution_benchmark_patch.json work/evolution-patch-primary.json

# Decoupled Existence/History continuous calibration (split_half=0 fit, split_half=1 eval)
nice -n 15 python3 -B -W error -m audits.evolution_benchmark --calibrate-evidence \
  --store work/archives/atlas-catalog/store \
  --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/evolution-cal-primary.json --workers 16
nice -n 15 python3 -B -W error -m audits.evolution_benchmark --calibrate-evidence \
  --store work/archives/atlas-catalog/store \
  --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/evolution-cal-repeat.json --workers 12
cmp work/evolution-cal-primary.json work/evolution-cal-repeat.json
cmp audits/evolution_calibration.json work/evolution-cal-primary.json
```
