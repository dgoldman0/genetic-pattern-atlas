# Weighted Hypergraph Morphology and Higher-Order Coupling Across `cis` and `trans` Scales

[Study design](HYPERGRAPH_DESIGN.md) · [Results and input digests](hypergraph.json)

Replacing binary quartet isomorphism with an exact 8-state weighted hypergraph model across `865` linked `4`-window `cis` blocks (`3,460` triples), `10` three-part `local_combination` chains, and all `35` persistent `WestEurasia` (`16,244` triples) plus `324` persistent `Global` (`62,200` triples) cross-chromosome constellations separates pairwise LD from higher-order structure across `13,152` dated ancient genomes.

1. **In `cis` (`<= 6.0 cM`), pairwise LD accounts for essentially all reproducible multi-window prediction (`Module H1`).** Across `3,460` `PC10`-adjusted triples, the pairwise model `M_pair` improves held-out marginal log-likelihood over single-locus `M_0` by `+2,429.0` nats in `WestEurasia` (`fit_only +1,865.7`) and `+4,309.9` nats in `Global` (`fit_only +2,424.1`). Adding a 3-way hyperedge term `K_ABC` lowers aggregate held-out log-likelihood in both scopes (`−168.9` nats `WestEurasia`, `−97.2` nats `Global`; `decision = NOT_MET` in both, replicating on `fit_only` and `min(cf) >= 0.50`), and early `catalog` `K_early` adds negligible prospective power for late `H2–H4` coupling beyond early pairwise `J` and map distance (`ΔR² <= 0.0022`). Under exact regional sample-size parity (`H1c`), linked `4`-window blocks exhibit gradual recombination decay (`cohesion` decreases, `effective_rank` rises, and `|K|` declines, all `p_hperm = 0.05` in `WestEurasia`) while `modularity_q` and `centralization` stay flat (`p_hperm >= 0.60`).
2. **Along the continuously sampled `WestEurasia` `16`-country Holocene transect (`Module H2a`), multi-chromosome centralization drops sharply in `0–999 CE`.** Under exact country-matched sample-size parity (`498` `heldout_all` and `226` `fit_only` families per era), pattern-level Gini `centralization` falls from `0.3625` to `0.2115` in `Tier 2` (`Δ = −0.1510`, `p_pair = 0.001`, `p_hperm = 0.05`; `fit_only −0.1547`, `p = 0.001`) and from `0.3906` to `0.2337` in `Tier 3` `PC10` (`Δ = −0.1569`, `p_pair = 0.001`, `p_hperm = 0.05`; `fit_only −0.1747`, `p = 0.001`), accompanied by higher `Tier 2` `modularity_q` (`+0.0457`, `p_hperm = 0.05`) and lower `Tier 3` `effective_rank` (`−0.0219`, `p_hperm = 0.05`). Five-horizon constant-geography tracking across the four countries present in every period (`Germany, Hungary, Russia, Turkey`) localizes that drop specifically to `H3` (`0–999 CE`, Migration Period / Avar–Carpathian horizon), where broad multi-chromosome activation equalizes node strengths before rebounding in `H4`.
3. **In `trans`, 3-way hyperedges beyond pairwise + `PC10` track unmodeled discrete sub-populations rather than autonomous locus interactions, with an exact sign phase transition (`Module H2b`).** In `WestEurasia Tier 3`, aggregate `ΔLL_tri` clears the pre-registered `H2b` gate (`+1,934.0` nats `heldout_all`, `fam_p = 0.005`; `+1,600.3` `fit_only`, `fam_p = 0.001`), **yet `M_pair` itself overfits by `−8,365.1` nats relative to `M_0`** (`fit_only −2,849.8`), so aggregate `M_tri` remains `−6,431.1` nats worse than single-locus `PC10` priors; `80.7%` (`67 / 83`) of individually replicated `Tier 3` triples disappear at `|z| >= 2.0` under `Tier 4` (`PC20 + panel + country`), leaving `16 / 83` (`7 / 83` at `|z| >= 2.5`) concentrated in within-country Avar-period Austria/Hungary admixture (`11 / 15` top dossiers) and Northern/Central European regional clusters (`4 / 15`). In `Global`, `M_pair` remains strongly positive at `Tier 3` (`+34,346.7` nats) and `M_tri` adds `+1,721.3` nats (`HO_share = 4.77%`, `fam_p = 0.001`; `fit_only +608.6`, `HO_share = 10.7%`, `fam_p = 0.035`, missing the `<= 0.01` `fit_only` gate on `n = 422` continuous-panel families). Escalating `799` replicated `Global Tier 3` triples to `Tier 4` (`PC20 + panel`) retains `528 / 799` (`66.1%`) at `|z| >= 2.0` (`372 / 799` at `|z| >= 2.5`, `+863.5` nats held / `+311.1` fit, both `p = 0.001`), with `15 / 15` top dossiers driven by unmodeled intra-continental structure inside the single `americas` panel.

All analyses follow [HYPERGRAPH_DESIGN.md](HYPERGRAPH_DESIGN.md) (`SHA-256: 860b35f556821c4a8af06fc1ca939c42017c71f65a816f744ded9233a4018c16`) and are archived in [hypergraph.json](hypergraph.json) (`107,448` bytes, `SHA-256: a56ffc31c6dce89fcf1ada0664c00dbb77cb713644e59b5b0949d6b2d007b384`, byte-identical across `12`- and `8`-worker runs).

## Model calibration on synthetic data

Naive third cumulants (`E[z_A z_B z_C]`) fire strongly positive (`mean > +0.30`) on purely pairwise rare-allele data (`K_ABC = 0`) because marginal rarity induces right skewness. The nested 8-state latent binary log-linear model (`M_0 ⊂ M_pair ⊂ M_tri` in `pattern_atlas.models.hypergraph`) integrates over uncertain ancient carrier status `(g_A, g_B, g_C) ∈ {0, 1}^3` using Bayes-inverted per-locus observation log-likelihood ratios and `catalog`-fitted exact 1-locus marginal-likelihood baselines.

Before scoring real genotypes, six planted-truth unit tests in [test_hypergraph.py](../tests/test_hypergraph.py) checked the model on synthetic data under variable pseudohaploid coverage (`cf ∈ [0.15, 1.0]`):

- **Pure pairwise Ising null (`K = 0`, `40` replicates, `J = (1.8, 1.8, 1.2)`):** naive coskewness averaged `+0.320`, whereas held-out `ΔLL_tri` stayed at or below zero on average and the sandwich score test `|z_K_held| >= 2.5` remained calibrated (`<= 8%` Monte Carlo bound).
- **Smooth `PC1..PC5` ancestry plus pairwise LD (`K = 0`):** `M_0` and `M_pair` absorbed smooth ancestry and pairwise coupling (`ΔLL_pair > +15`), leaving `ΔLL_tri < +1.0` and `|z_K_held| < 2.5`.
- **Planted 3-way hyperedges (`K = +2.4` synergistic, `K = −2.4` hollow-triangle, and a discrete `10%` sub-cluster on top of smooth PCs):** all three recovered strong held-out `ΔLL_tri > +5.0`, matching signs on `K_cat` and `K_held`, and `|z_K_held| > 3.0`.

## Module H1 (`cis`): Linked higher-order coupling and morphology

### H1a. Pooled 3-way hyperedges beyond pairwise LD and `PC10`

All `3,460` triples across `865` non-overlapping `4`-window blocks (`<= 6.0 cM`, `gap <= 2.5 cM`) met `catalog` eligibility (`0` abstentions) and converged (`3,460 / 3,460`) in both scopes:

| Scope (`Tier 3 PC10`) | Eligible triples | `ΔLL_pair` held (`fit_only`) | `ΔLL_tri` held (`fit_only`) | `HO_share` held (`fit`) | Block `p` held (`fit`) | `min(cf) >= 0.50` `ΔLL_tri` held (`fit`) | Sign concordance (`p`) | Replicated `|z| >= 2.5` (`+` / `−`) | Decision |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `WestEurasia` `4`-window | `3,460 / 3,460` | `+2,429.0` (`+1,865.7`) | `−168.9` (`−46.5`) | `−7.47%` (`−2.56%`) | `1.000` (`0.999`) | `−143.2` (`−37.2`) | `1,830 / 3,460` (`52.9%`, `0.002`) | `12` (`5` / `7`) | `NOT_MET` |
| `Global` `4`-window | `3,460 / 3,460` | `+4,309.9` (`+2,424.1`) | `−97.2` (`−3.3`) | `−2.31%` (`−0.14%`) | `0.998` (`0.568`) | `−105.7` (`−12.4`) | `1,903 / 3,460` (`55.0%`, `0.001`) | `43` (`14` / `29`) | `NOT_MET` |
| `WestEurasia` `3`-part `LC` | `10 / 10` | `+52.24` | `−0.96` (`+0.18`) | `−1.87%` | — | — | — | `0` | — |
| `Global` `3`-part `LC` | `10 / 10` | `+45.48` | `−3.19` (`−0.30`) | `−7.53%` | — | — | — | `0` | — |

Splitting `4`-window triples by the sign of `K_cat` exposes a consistent asymmetry. In `Global`, positive `K_cat > 0` triples (`n = 1,664`) lose `−105.2` nats on `heldout_all` (`fit_only −4.9`) with sign concordance below chance (`787 / 1,664 = 47.3%`), whereas negative `K_cat < 0` triples (`n = 1,796`, sub-additive / hollow-triangle depletion) gain `+8.04` nats (`fit_only +1.51`) with `62.1%` sign concordance (`1,116 / 1,796`, mean `z_K_held = −0.285`). `WestEurasia` repeats the same directional split (`45.1%` sign match for `K_cat > 0` vs. `60.0%` for `K_cat < 0`, though both signs remain net negative on aggregate `ΔLL_tri`). Even among the `10` three-part `local_combination` chains specifically constructed for conditional flank-middle-flank combinations, pairwise coupling supplies almost all held-out signal (`+52.2` / `+45.5` nats), with only one chain (`vtx_d0d07995367e192a` on `chr13`, `Global`) showing modest positive `ΔLL_tri` (`+1.03` held, `+0.49` fit, `z = +2.20`).

### H1b. Prospective early-to-late `cis` prediction (`H0–H1 -> H2–H4`)

Fitting `(J_early, K_early)` strictly on `catalog H0–H1` and evaluating on held-out `H2–H4` (`3,460 / 3,460` eligible triples) yields strong pairwise transfer (`ΔLL_pair = +515.5` nats `WestEurasia`, `+1,204.0` `Global`) alongside negative 3-way transfer (`ΔLL_tri = −173.8` `WestEurasia`, `−215.8` `Global`, both block `p = 1.000`; `fit_only −65.5` and `−85.6`). Controlling for early pairwise `(J_AB, J_BC, J_AC)`, genetic span, maximum adjacent gap, and early carrier frequencies leaves early `K_early` with near-zero incremental variance explained for every late outcome:

| Scope | Prospective predictor → held-out late outcome | `n` | Partial `ρ` | `ΔR²` | `β_std` | Block perm `p₂` |
|---|---|---:|---:|---:|---:|---:|
| `WestEurasia` | `K_early` → `K_late` (`heldout_all` / `fit_only`) | `3,460` | `+0.0233` / `+0.0185` | `+0.00050` / `+0.00013` | `+0.0223` / `+0.0113` | `0.251` / `0.513` |
| `WestEurasia` | `K_early` / `|K_early|` → `mean(J_late)` | `3,460` | `−0.0057` / `−0.0002` | `+0.00001` / `+0.00002` | `+0.0036` / `+0.0049` | `0.733` / `0.872` |
| `WestEurasia` | `K_early` → `Δmean(J)` | `3,460` | `+0.0125` | `+0.00037` | `+0.0194` | `0.190` |
| `Global` | `K_early` → `K_late` (`heldout_all` / `fit_only`) | `3,460` | `+0.0447` / `+0.0291` | `+0.00219` / `+0.00155` | `+0.0468` / `+0.0393` | `0.032` / `0.094` |
| `Global` | `K_early` / `|K_early|` → `mean(J_late)` | `3,460` | `−0.0266` / `−0.0128` | `+0.00037` / `+0.00004` | `−0.0191` / `−0.0065` | `0.312` / `0.577` |
| `Global` | `K_early` → `Δmean(J)` | `3,460` | `−0.0003` | `+0.00001` | `+0.0023` | `0.841` |

### H1c. Linked `4`-window morphology under regional sample-size parity

Matching sample sizes and geographic strata exactly between `Early (H0–H1)` and `Late (H2–H4)` across `20` parity draws (`498` `heldout_all` / `226` `fit_only` families per era across `840` blocks in `WestEurasia`; `179` / `57` per era across `844` blocks in `Global`) separates gradual recombination decay from unchanging block topology:

| Scope & metric | Early mean (`held`) | Late mean (`held`) | `Δ(Late − Early)` `held` (`p_pair`, `p_hperm`) | `Δ(Late − Early)` `fit_only` (`p_pair`) |
|---|---:|---:|---:|---:|
| `WestEurasia` · `cohesion` | `0.02940` | `0.02726` | **`−0.00213`** (`0.003`, `0.05`) | `−0.00083` (`0.387`) |
| `WestEurasia` · `effective_rank` | `0.99277` | `0.99387` | **`+0.00110`** (`0.001`, `0.05`) | `+0.00040` (`0.130`) |
| `WestEurasia` · `abs_k_mean` | `0.23617` | `0.19984` | **`−0.03633`** (`0.001`, `0.05`) | **`−0.01973`** (`0.001`) |
| `WestEurasia` · `hollow_k_neg` | `0.12054` | `0.09854` | **`−0.02200`** (`0.001`, `0.05`) | **`−0.01629`** (`0.001`) |
| `WestEurasia` · `modularity_q` | `0.02450` | `0.01961` | `−0.00489` (`0.375`, `0.60`) | `−0.00002` (`0.999`) |
| `WestEurasia` · `centralization` | `0.40892` | `0.41324` | `+0.00432` (`0.440`, `0.65`) | `+0.00067` (`0.901`) |
| `Global` · `cohesion` | `0.04535` | `0.04217` | **`−0.00317`** (`0.004`, `0.05`) | `−0.00006` (`0.967`) |
| `Global` · `effective_rank` | `0.98271` | `0.98546` | **`+0.00275`** (`0.001`, `0.05`) | `+0.00132` (`0.091`) |
| `Global` · `modularity_q` / `centralization` | `0.0271` / `0.4124` | `0.0244` / `0.4118` | `−0.0027` (`0.75`) / `−0.0007` (`1.00`) | `−0.0030` / `+0.0006` |

Over millennia, linked `4`-window blocks loosen slightly—pairwise cohesion and `|K|` decline while spectral effective rank inches toward `1`—without shifting their modular or centralization geometry.

## Module H2 (`trans`): Regional transect morphology and fine-scale higher-order geometry

### H2a. Multi-chromosome hypergraph morphology on continuous transects

Restricting `WestEurasia` to its `16` continuous countries (`catalog 3,613`, `heldout_all 1,883`, `fit_only 997`) and `Global` to its `11` continuous panels (`catalog 2,267`, `heldout_all 986`, `fit_only 422`) eliminates single-era continent swaps. Under `20` exact country/panel parity draws (`Early H0–H1` vs. `Late H2–H4`), the dominant morphological transition is a sharp decline in `WestEurasia` pattern `centralization` across both `Tier 2` and `Tier 3`:

| Scope & tier (parity `N/era`) | Metric | Early mean (`held`) | Late mean (`held`) | `Δ(Late − Early)` `held` (`p_pair`, `p_hperm`) | `Δ(Late − Early)` `fit_only` (`p_pair`) |
|---|---|---:|---:|---:|---:|
| `WestEurasia` `Tier 2` (`498` / `226`) | `centralization` | `0.3625` | `0.2115` | **`−0.1510`** (`0.001`, `0.05`) | **`−0.1547`** (`0.001`) |
| `WestEurasia` `Tier 2` | `modularity_q` | `0.0587` | `0.1044` | **`+0.0457`** (`0.015`, `0.05`) | **`+0.0388`** (`0.019`) |
| `WestEurasia` `Tier 2` | `cohesion` / `effective_rank` | `0.0901` / `0.9290` | `0.0871` / `0.9087` | `−0.0031` (`0.95`) / `−0.0203` (`0.45`) | `−0.0031` / `−0.0338` |
| `WestEurasia` `Tier 3 PC10` | `centralization` | `0.3906` | `0.2337` | **`−0.1569`** (`0.001`, `0.05`) | **`−0.1747`** (`0.001`) |
| `WestEurasia` `Tier 3 PC10` | `effective_rank` | `0.9750` | `0.9531` | **`−0.0219`** (`0.006`, `0.05`) | **`−0.0488`** (`0.002`) |
| `WestEurasia` `Tier 3 PC10` | `modularity_q` / `cohesion` | `0.1690` / `0.0310` | `0.1663` / `0.0358` | `−0.0027` (`0.85`) / `+0.0048` (`0.55`) | `−0.0053` / `+0.0119` |
| `Global` `Tier 2` (`179` / `57`) | `centralization` | `0.1815` | `0.1584` | **`−0.0231`** (`0.001`, `0.05`) | **`−0.0273`** (`0.001`) |
| `Global` `Tier 3 PC10` | `centralization` | `0.2524` | `0.2219` | `−0.0305` (`0.001`, `0.15`) | **`−0.0203`** (`0.001`) |

Resolving `WestEurasia` across all five horizons on the strict four-country constant-geography core present in every period (`Germany, Hungary, Russia, Turkey`, weighted to constant country proportions; all `16` reweighted countries match the same profile) pinpoints when that drop occurs:

| Horizon (`WestEurasia` `core5` `n_held` / `n_eff`) | `Tier 2` `cohesion` | `Tier 2` `modularity_q` | `Tier 2` `centralization` | `Tier 2` `effective_rank` | `Tier 3` `centralization` | `Tier 3` `effective_rank` |
|---|---:|---:|---:|---:|---:|---:|
| `H0`: `< −3000` (`262` / `185.1`) | `0.1088` | `0.0843` | `0.4052` | `0.8977` | `0.4326` | `0.9420` |
| `H1`: `−3000..−1001` (`180` / `88.5`) | `0.0747` | `0.1430` | `0.4603` | `0.9377` | `0.4865` | `0.9528` |
| `H2`: `−1000..−1` (`35` / `34.0`) | `0.1339` | `0.2753` | `0.4000` | `0.7682` | `0.4130` | `0.7531` |
| `H3`: `0..999` (`291` / `103.3`) | `0.1105` | `0.1218` | **`0.2314`** | `0.8576` | **`0.2489`** | `0.9218` |
| `H4`: `>= 1000` (`117` / `50.1`) | `0.0712` | `0.2465` | `0.3979` | `0.8691` | `0.4095` | `0.8683` |

Centralization stays near `0.40–0.49` throughout the prehistoric and Iron Age horizons (`H0–H2`), drops by nearly half in `H3` (`0–999 CE`) as Migration-Period / Avar-era constellations activate evenly across all `12–16` chromosomes inside Central Europe (especially Austria and Hungary), and returns to `~0.40` in `H4`. Note that `H2` has small effective sample size (`n_eff = 34.0`), which increases sampling variance in pairwise `zeta` and contributes to its elevated `H2` cohesion and modularity estimates.

### H2b. Cross-chromosome 3-way excess and `Tier 4` (`PC20 + panel/country`) escalation

All `16,244` unique within-pattern triples in `WestEurasia` (`0` abstentions) and `62,183 / 62,200` in `Global` (`17` abstentions) entered `Tier 2` and `Tier 3` evaluation:

| Scope & tier | Eligible triples | `ΔLL_pair` held (`fit_only`) | `ΔLL_tri` held (`fit_only`) | `HO_share` held (`fit`) | Family `p` held (`fit`) | `min(cf) >= 0.50` `ΔLL_tri` held (`fit`) | Sign concordance (`p`) | Replicated `|z| >= 2.5` (`+` / `−`) | `Tier 3` gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `WestEurasia` `Tier 2` | `16,244` | `+208,230.8` (`+111,198.3`) | `−768.9` (`−632.0`) | `−0.37%` (`−0.57%`) | `0.825` (`0.797`) | `−1,612.7` (`−842.0`) | `12,861 / 15,853` (`81.1%`, `0.001`) | `165` (`133` / `31`) | — |
| `WestEurasia` `Tier 3` | `16,244` | **`−8,365.1`** (`−2,849.8`) | **`+1,934.0`** (`+1,600.3`) | `n/a`* | `0.005` (`0.001`) | `+1,581.2` (`+1,310.5`) | `10,112 / 16,244` (`62.3%`, `0.001`) | `83` (`10` / `73`) | `PASS`* |
| `Global` `Tier 2` | `62,183` | `+2,893,375.4` (`+1,130,311.6`) | `+39,239.7` (`+15,257.8`) | `1.34%` (`1.33%`) | `0.001` (`0.001`) | `+29,005.1` (`+11,398.5`) | `44,473 / 62,183` (`71.5%`, `0.001`) | `2,578` (`699` / `1,879`) | — |
| `Global` `Tier 3` | `62,183` | `+34,346.7` (`+5,069.4`) | **`+1,721.3`** (`+608.6`) | `4.77%` (`10.72%`) | `0.001` (`0.035`) | `+694.0` (`+180.0`) | `33,948 / 62,183` (`54.6%`, `0.001`) | `799` (`385` / `410`) | `NOT_MET` |

*(\*In `WestEurasia Tier 3`, `ΔLL_pair` is strongly negative relative to `M_0`, so `M_pair + M_tri` still sits `−6,431.1` nats below single-locus `M_0` [`fit_only −1,249.5`] and `HO_share` is undefined. Positive `ΔLL_tri` comes entirely from negative `K_cat < 0` triples [`+2,037.6` nats vs. `−103.5` for `K_cat > 0`], which partially cancel `M_pair`'s catalog-ascertained triple overshoot.)*

**`Tier 4` (`LOCO PC1..PC20 + panel/country`) escalation immediately separates regional stratification from unmodeled sub-panel clusters:**

| Scope | Escalated from `Tier 3` | Retained at `Tier 4` (`|z| >= 2.0`, `+` / `−`) | Retained at `Tier 4` (`|z| >= 2.5`) | `Tier 4` total `ΔLL_tri` held (`fit_only`) | Family `p` held (`fit`) | Top `15` dossiers with `M_tri > M_0` | Dominant geographic driver in top `15` |
|---|---:|---:|---:|---:|---:|---:|---|
| `WestEurasia` | `83` | **`16 / 83`** (`19.3%`; `5` / `11`) | `7 / 83` (`8.4%`) | `+30.9` (`+39.2`) | `0.003` (`0.001`) | `11 / 15` | Austria & Hungary (`11 / 15`, mostly `K < 0`); Germany/Poland/Denmark/Russia (`4 / 15`, all `K > 0`) |
| `Global` | `799` | **`528 / 799`** (`66.1%`; `260` / `268`) | `372 / 799` (`46.6%`) | `+863.5` (`+311.1`) | `0.001` (`0.001`) | `15 / 15` | `americas` single continental panel (`15 / 15`: `K < 0` at `15%–64%`, `K > 0` at `84%–89%`) |

### Why discrete sub-populations generate both negative and positive 3-way Ising terms

Across `Global Tier 2`, `Global Tier 3`, `Global Tier 4`, and `WestEurasia Tier 3`, negative `K < 0` triples account for most aggregate `ΔLL_tri` (`+37,895` of `+39,240` in `Global Tier 2`; `+1,908` of `+1,721` in `Global Tier 3`; `+2,038` of `+1,934` in `WestEurasia Tier 3`), while specific high-frequency triples show strongly replicated positive `K > 0`. That split reflects an exact mathematical property of finite population mixtures under a log-linear Ising model.

Consider a `10%` unmodeled sub-population carrying three unlinked alleles independently at within-subpopulation frequency `q` against a `5%` background (`p_0 = 0.05`). Because shared cluster membership induces strong positive pairwise couplings `J_AB, J_BC, J_AC > 0`, the multiplicative pairwise Ising prediction for `(1, 1, 1)` scales with the cube of the pairwise lift. At intermediate within-cluster frequency (`q = 0.35–0.65`), that pairwise cube overshoots actual joint carriage `0.10 q³`, forcing **`K_ABC < 0`** (`−0.10` to `−0.26`, deepening further at lower `p_0`) as a sub-additive saturation correction. Once within-cluster frequency approaches fixation (`q >= 0.75`), `(1, 1, 1)` dominates `(1, 1, 0)` and the exact 3-way term flips strongly positive (**`K_ABC > 0`**, reaching `+1.03` at `q = 0.85` and `+2.30` at `q = 0.92`).

The empirical `Tier 4` dossiers match this sign phase transition directly:

- **Inside `Global` `americas` (`n ≈ 312–321` held-out families):** A single continental panel indicator leaves North American, Mesoamerican, Andean, Amazonian, and Caribbean sub-populations pooled together. Triples with near-fixed joint carriage inside `americas` (`chr[1, 10, 14]` `exp_p111 = 284.6 / 321` [`88.7%`], `chr[1, 14, 15]` `286.6 / 320` [`89.6%`], `chr[2, 10, 22]` `269.1 / 321` [`83.8%`]) all exhibit replicated positive `K_t4` (`+0.98` to `+1.12` cat / `+1.66` to `+2.09` held, `M_tri − M_0 = +7.4` to `+9.4` nats). Triples at intermediate frequency inside `americas` (`chr[4, 17, 22]` `67.7 / 317` [`21.4%`], `chr[8, 16, 22]` `120.3 / 321` [`37.5%`], `chr[3, 17, 22]` `58.8 / 319` [`18.4%`]) all exhibit replicated negative `K_t4` (`−0.60` to `−0.90` cat / `−1.35` to `−2.58` held, `M_tri − M_0 = +5.7` to `+7.8` nats).
- **Inside `WestEurasia` (`16` continuous countries):** Once `PC1..PC20`, panel, and country indicators are conditioned out, `80.7%` of `Tier 3` hits vanish. The `16` remaining `Tier 4` survivors localize mainly to **Austria and Hungary** (`11 / 15` top dossiers, reflecting Avar-period Steppe/East-Asian admixture concentrated in specific cemeteries within those countries; e.g., `chr[1, 2, 8]` `M_tri − M_0 = +4.15`, `chr[3, 17, 20]` `+3.41`, `chr[12, 13, 18]` `+1.90`) plus four positive-`K` Northern/Central European regional triples (led by `chr[2, 15, 16]` in Germany/Poland/Denmark, `z = +2.87`, `M_tri − M_0 = +3.59`).

## Interpretation and scope limits

Taken together, Modules H1 and H2 define clear empirical boundaries for weighted hypergraph analysis in the Atlas:

- **Linked `cis` blocks (`<= 6.0 cM`) are well-described by pairwise weighted LD.** Pairwise weights carry virtually all held-out multi-window predictive information and prospective early-to-late transfer; 3-way hyperedges add no aggregate predictive gain and only rare locus-specific deviations (`12 / 3,460` in `WestEurasia`, `43 / 3,460` in `Global`), while parity-matched time trajectories capture modest recombination decay.
- **Unlinked `trans` hypergraphs serve as sensitive detectors of demographic phase shifts and unmodeled discrete sub-population structure, not autonomous genetic morphology.** On a fixed `16`-country West Eurasian transect, pattern centralization drops specifically during the Migration Period (`0–999 CE`) under exact sample-size parity. At the triple level, exact 8-state 3-way excess beyond pairwise coupling and `PC10` flags discrete sub-clusters that linear PCs smooth over (Avar-period Austria/Hungary cemeteries and intra-continental `americas` structure), with the sign of `K_ABC` governed by within-cluster allele frequency rather than epistatic interaction.
- **Scope limits.** Underlying `short_ld`, `rare_pair`, `local_combination`, and `hierarchical.json` definitions were originally ascertained on `catalog` across all horizons, which explains why catalog-fitted `M_pair` overfits on `WestEurasia Tier 3` where residual cross-chromosome coupling is weak. All evaluations remain observational and cannot infer epistasis, causal selection, or genealogical continuity between periods.

## Verification and reproduction

Two independent runs of [audits/hypergraph.py](hypergraph.py) on Linux (`Python 3.13.18`, `NumPy 2.5.5`, Discovery `ffe1594e551a1f5f306ce1114f6decdd2987febe` [`0.9.0 / 0.2.6 / 0.5.0`], single-threaded BLAS, `-B -W error`) at `--workers 12` (`411.6 s`) and `--workers 8` (`580.1 s`) produced byte-identical canonical JSON outputs (`cmp` exit `0`, `107,448` bytes, `SHA-256: a56ffc31c6dce89fcf1ada0664c00dbb77cb713644e59b5b0949d6b2d007b384`).

Set `ARCHIVE` to the verified local archive root, `REGISTRY` to the read-only Genetic Networks checkout, and `TOOLKIT` to an export of Discovery revision `ffe1594e551a1f5f306ce1114f6decdd2987febe`:

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONPATH="$PWD:$TOOLKIT:$TOOLKIT/genetic_kinship:$TOOLKIT/adaptive_kinship"
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
OUT=$(mktemp -d "$PWD/work/hypergraph.XXXXXXXX")
nice -n 10 python3 -B -W error -m audits.hypergraph \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --hierarchical-json audits/hierarchical.json \
  --out "$OUT/primary.json" --workers 12
nice -n 10 python3 -B -W error -m audits.hypergraph \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --hierarchical-json audits/hierarchical.json \
  --out "$OUT/repeat.json" --workers 8
cmp "$OUT/primary.json" "$OUT/repeat.json"
cmp audits/hypergraph.json "$OUT/primary.json"
python3 -B -W error -m unittest discover -s tests -p 'test_hypergraph.py'
```
