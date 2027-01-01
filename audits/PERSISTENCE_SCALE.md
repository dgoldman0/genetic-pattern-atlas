# At What Scale Does a Genetic Pattern Persist?

Genetic patterns in sparse ancient genomes occupy distinct rungs of biological and social organization, separated by whether their constituent markers sit together on one chromosome or lie across different chromosomes. Tightly linked single-chromosome patterns persist on individual chromosome copies: they stay coherent across relatives who inherited the same physical segment, even when buried at different sites, and fade among unrelated neighbors in the same cemetery. Unlinked multi-chromosome constellations instead persist across broad regional populations or, where marriage boundaries divide neighboring settlements, at the scale of a local community, with no excess family cohesion beyond shared ancestry. Pooling all children of a carrier parent recovers more of that parent's unlinked parts than inspecting a single child, yet comparing those families against expected parent-to-child inheritance indicates passive segregation across multiple offspring rather than special family-level cohesion.

[Pre-registered design](PERSISTENCE_SCALE_DESIGN.md) · [Complete numerical ledger](persistence_scale.json) · [Runner](persistence_scale.py) · [Standalone verifier](verify_persistence_scale.py)

---

## Study scope, inputs, and verification

This study executes **Modules A, B, and D** pre-registered in [PERSISTENCE_SCALE_DESIGN.md](PERSISTENCE_SCALE_DESIGN.md) (`SHA-256` `78ce1ed32f6402dd49e07c10d6b76678b7b453e10c0e37ace1ef594ff3997466`, committed before empirical scoring) read-only on frozen `atlas-catalog` (`91f503e7...`, `13,152` dated individuals) and `genetic-networks` release `5b5f6c49...`. Copy-constrained single-chromosome sparsity repair (**Module C**) remains a separate follow-up so measurement repair stays distinct from multi-scale pattern persistence.

- **Strict split isolation:** Every haplotype model (`fit_rare_cluster`, `fit_short_ld_two_copy`, `fit_chain_model`) and standardization baseline was fitted strictly on `catalog` (`8,273` individuals; `7,847` connected-component representatives for nuisance residualization). `LOCO PC1..PC10` models were fitted strictly on `reference` (`2,069` individuals). Every primary kin pair (`S0`, `S1`, `S2`, `S3`) comes strictly from held-out `fit` (`2,810` individuals, uniting `623` directed parent–child edges, `441` accepted full-sibling pairs, and `7,024` measured IBD segments inside `10,529` conservative connected components). Unrelated community (`S4`) and regional (`S5`) comparators draw strictly from disjoint `fit` components plus `reference`—never `catalog`—with a separate `fit`-only check excluding `reference`.
- **Verification and determinism:** All ten planted-truth synthetic and architecture tests in [test_persistence_scale.py](../tests/test_persistence_scale.py) and [test_architecture.py](../tests/test_architecture.py) passed under `-W error` before scoring. The full 22-autosome run (`10` workers, `OPENBLAS_NUM_THREADS=1`, `670.7 s`, `8.30 GiB` peak RSS) matched byte-identical per-chromosome digests against in-process serial re-scoring on chromosomes `21` and `22` (`serial_determinism.all_byte_identical == true`). All counts, hashes, and pre-registered invariants reconcile under `python3 -B audits/verify_persistence_scale.py`.

---

## Module A — Nested cross-constituent scale profile across all four pattern regimes

Replacing naive union presence with cluster-equalized cross-constituent correlation $R_{\text{cross}}(S)$ across disjoint relationship scales (`S0` chromosome copy $\to$ `S1` individual $\to$ `S2` nuclear family $\to$ `S3` extended kin network $\to$ `S4` local cemetery $\to$ `S5` regional population) separates four regimes on the exact same held-out individuals (`1,000` component-clustered block bootstraps; Holm-adjusted over the step-down ladder per class).

### 1. All three `cis` regimes localize to single chromosome copies (`S0_copy`)

Across all `47` admitted predictive mini-Y cores, all `123` Study 73 Tier-1 regional rare clusters (`m >= 3`), and all `919` unmasked `1–2.5 cM` `local_combination` chains, cross-half correlation peaks on individual genomes (`S0_self`) and IBD-overlapping relative pairs (`S0_ibd`), exceeds non-IBD relatives inside the exact same family components (`S0_non_ibd`), and decays steeply into unrelated same-site neighbors (`S4`). Every `cis` class calls `S0_copy` in both raw and `LOCO PC1..PC10`-adjusted modes across all four sensitivity slices (`primary`, `fit_only`, `leave_carpathian_out`, and `pair_uniform`).

| `cis` regime (`n` patterns) · mode | `S0_self` | `S0_ibd` | `S0_non_ibd` | `S2` (nuclear) | `S3` (network) | `S3_cross_site` | `S4` (cemetery) | `S5` (region) | $\Delta(\text{IBD} - \text{non-IBD})$ (`Holm p`; `% > 0`) | $\Delta(\text{S3}_{\text{cross}} - \text{S4})$ (`Holm p`) | Scale call |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|
| `mini_y_47` (`47`) · `raw` | `+0.6267` | `+0.3419` | `+0.1996` | `+0.3228` | `+0.1705` | `+0.1078` | `+0.0555` | `+0.0762` | `+0.1422` (`0.0080`; `74.5%`) | `+0.0523` (`0.1059`) | **`S0_copy`** |
| `mini_y_47` (`47`) · `adj` | **`+0.6067`** | **`+0.2759`** | `+0.1593` | `+0.2920` | `+0.1203` | **`+0.0934`** | `+0.0155` | `+0.0106` | **`+0.1166`** (`0.0090`; `72.3%`) | **`+0.0779`** (`0.0090`) | **`S0_copy`** |
| `study73_tier1` (`123`) · `raw` | `+0.4406` | `+0.2444` | `+0.1563` | `+0.2027` | `+0.1513` | `+0.1310` | `+0.0801` | `+0.0846` | `+0.0880` (`0.0080`; `61.0%`) | `+0.0509` (`0.0080`) | **`S0_copy`** |
| `study73_tier1` (`123`) · `adj` | **`+0.4124`** | **`+0.2331`** | `+0.0933` | `+0.1671` | `+0.0781` | **`+0.0815`** | `+0.0210` | `+0.0256` | **`+0.1398`** (`0.0080`; `70.7%`) | **`+0.0605`** (`0.0080`) | **`S0_copy`** |
| `local_comb_cis` (`919`) · `raw` | `+0.1837` | `+0.1381` | `+0.1030` | `+0.1172` | `+0.0974` | `+0.0789` | `+0.0686` | `+0.1037` | `+0.0352` (`0.0080`; `57.6%`) | `+0.0103` (`0.4056`) | **`S0_copy`** |
| `local_comb_cis` (`919`) · `adj` | **`+0.1232`** | **`+0.0583`** | `+0.0350` | `+0.0611` | `+0.0239` | **`+0.0175`** | `+0.0048` | `+0.0016` | **`+0.0233`** (`0.0080`; `55.5%`) | **`+0.0127`** (`0.0080`) | **`S0_copy`** |

Decoupling kinship from geography across the `70` multi-site kin networks (`123,940` directed `S3_cross_site` pairs across `551` individuals) supports physical linkage directly: after `LOCO PC1..PC10` adjustment, relatives buried at *different* sites retain `3.6×` to `6.0×` stronger cross-half coherence than unrelated people buried in the *same* cemetery (`S4`), with `Holm p = 0.0080–0.0090` across all three `cis` regimes. Excluding all `carpathian_migration` individuals preserves every `S0_copy` call and slightly strengthens `mini_y_47` (`adj` $\Delta = +0.1516$, `p = 0.001`) and `study73_tier1` (`+0.1411`, `p = 0.001`).

### 2. Multi-chromosome `trans` constellations separate into `S5_population` and ancestry-driven `S4_community`

Across unlinked chromosomes, same-constituent correlation $R_{\text{same}}(S)$ still tracks textbook Mendelian kinship decay in every `trans` class (for example `active_wired_biographies` `adj` `SAME`: `S1 = +1.000`, `S2_pc = +0.253`, `S2_fs = +0.309`, `S3 = +0.144`, `S4 = +0.057`; `matched_null_trans` `adj` `SAME`: `S1 = +1.000`, `S2 = +0.272`, `S3 = +0.105`, `S4 = +0.025`). Cross-constituent coherence $R_{\text{cross}}(S)$, however, shows no excess at nuclear (`S2`) or extended-network (`S3`) scales above local community background (`S4`):

| `trans` class (`n` patterns) · mode | `S1` | `S2` (nuclear) | `S3` (network) | `S3_cross_site` | `S4` (cemetery) | `S5` (region) | $\Delta(\text{S2} - \text{S4})$ (`Holm p`) | $\Delta(\text{S4} - \text{S5})$ (`Holm p`) | Scale call |
|---|---:|---:|---:|---:|---:|---:|---|---|---|
| `active_wired_biographies` (`20`) · `raw` | `+0.2472` | `+0.1987` | `+0.2423` | `+0.1695` | `+0.2218` | `+0.2351` | `-0.0232` (`1.0000`) | `-0.0132` (`1.0000`) | **`S5_population`** |
| `active_wired_biographies` (`20`) · `adj` | `+0.0371` | `+0.0232` | `+0.0250` | `-0.0078` | `+0.0291` | `+0.0561` | `-0.0059` (`1.0000`) | `-0.0270` (`1.0000`) | **`S5_population`** |
| `carpathian_6chr_core` (`1`) · `raw` | `+0.3268` | `+0.3266` | `+0.3189` | `+0.4173` | **`+0.3092`** | `+0.2471` | `+0.0173` (`1.0000`) | **`+0.0621`** (`0.0080`) | **`S4_community`** |
| `carpathian_6chr_core` (`1`) · `adj` | `+0.0063` | `-0.0140` | `+0.0252` | `+0.0718` | `+0.0102` | `-0.0023` | `-0.0242` (`1.0000`) | `+0.0125` (`0.5355`) | `S3_floor` (`null` after `PC10`) |
| `rare_wired_biographies` (`8`) · `raw` | `+0.1622` | `+0.1071` | `+0.1604` | `+0.1660` | `+0.0829` | `+0.1186` | `+0.0243` (`1.0000`) | `-0.0357` (`1.0000`) | **`S5_population`** |
| `study73_regional_trans` (`7`) · `raw` | `+0.0538` | `+0.0392` | `+0.0623` | `+0.0438` | `+0.0508` | `+0.0705` | `-0.0116` (`1.0000`) | `-0.0196` (`1.0000`) | **`S5_population`** |
| `matched_null_trans` (`105`) · `raw` | `+0.0103` | `+0.0073` | `+0.0107` | `+0.0100` | `+0.0106` | `+0.0087` | `-0.0033` (`1.0000`) | `+0.0019` (`0.8881`) | Null (`R ≈ 0.01`) |
| `matched_null_trans` (`105`) · `adj` | `+0.0014` | `+0.0000` | `+0.0008` | `+0.0034` | `+0.0017` | `+0.0012` | `-0.0017` (`1.0000`) | `+0.0005` (`0.7732`) | Null (`R < 0.004`) |

Three findings govern the `trans` regime:

1. **Broad `S5_population` persistence and the opposite kinship-vs.-geography polarity:** Pooled across the `20` active wired biographies (`>= 5` `fit` carriers at `>= 2` constituents), raw cross-constituent coherence stays flat from individuals (`+0.247`) to unrelated cemeteries across the macro-region (`+0.235`), and `LOCO PC1..PC10` removes `85%–90%` of that coupling. In direct contrast to `cis` patterns, cross-site kin (`S3_cross_site`) show *lower* cross-constituent coherence than same-site unrelated neighbors (`S4`: `raw` `-0.0524`, `adj` `-0.0369`), indicating that multi-chromosome constellations track geography and shared population pools rather than biological kin edges across space.
2. **Ancestry-driven `S4_community` boundaries:** Among individual multi-chromosome targets in raw mode, four pass Benjamini–Hochberg FDR on `S4 > S5` and localize to `S4_community`: the `6`-chromosome Carpathian shared core `hpat_45081b20fea5` ($\Delta = +0.0621$, `BH q = 0.0093`, component-preserving site-label permutation `p = 0.001`; replicating under `fit_only` `+0.0566`, `p = 0.008`, and `leave_carpathian_out` `+0.0767`, `p = 0.001`), the `16`-chromosome Carpathian biography `hpat_685c92bd9ef3` ($\Delta = +0.0510$, `BH q = 0.0093`, site-label permutation `p = 0.001`), `s73_reg:East_SE_Asia` ($\Delta = +0.0334$, `BH q = 0.0093`), and `s73_reg:Americas` ($\Delta = +0.0176$, `BH q = 0.0140`). Removing `LOCO PC1..PC10` collapses the `S4 > S5` community contrast on all four (`hpat_45081b20fea5` site-label permutation `p = 0.774`; `hpat_685c92bd9ef3` `p = 0.233`), showing that community-scale persistence reflects sharp cemetery-level ancestry sorting rather than non-ancestry cross-chromosome coupling.
3. **Calibration and weighting diagnostics:** Under `matched_null_trans` (`105` prevalence-matched uncorrelated constellations), adjusted $R_{\text{cross}}$ stays within `[-0.0001, +0.0034]` at every scale, and nuclear `S2_vs_S4` empirical FPR is `4.8%` at $\alpha = 0.05$. Individual-pattern `S4_vs_S5` bootstrap FPR is elevated (`21.0%` `adj`, `38.1%` `raw`) because site-equalized `S4` and region-equalized `S5` weight different geographic mixes; by contrast, the pooled `matched_null_trans` contrast remains null (`p = 0.13`) and the component-preserving site-label permutation controls site composition directly, making site-label permutation the stricter gate for `S4_community`. In `sensitivity_pair_uniform`, the single `289`-person Mödling–Csokorgasse component contributes roughly one-third of all `S3` pairs and depresses `carpathian_6chr_core` `S3` to `+0.023`, underscoring why component-equalized weighting is required.

---

## Module B — Distributed pedigree persistence vs. exact Mendelian gene-dropping

Evaluating all `159` held-out multi-child parents (`408` directed children) across the active multi-chromosome biographies and `hpat_45081b20fea5` yields **`142` qualifying `(parent, pattern)` cases** (`38` unique parents inside `10` independent components; `103` site-matched and `39` panel-fallback `Null 2` draws; `39` couple cases across `3` components eligible for `Null 3b`).

| Scope & pattern set (`cases / parents / comps`) | Single child (`Null 1`) | Sibship union (`>= 2`) | `Spec_raw` obs vs. `Null 2` (`p_gt`) | `Spec_adj` obs vs. `Null 2` (`p_gt`) | `Spec_raw` obs vs. `Null 3a` (`p_2s`) | `S_union` obs vs. `Null 3a` (`p_2s`) | Couple `Spec_single` obs vs. `Null 3b` (`p_2s`) |
|---|---:|---:|---|---|---|---|---|
| **Full archive · active bios** (`142 / 38 / 10`, comp-eq) | `0.2691` | `0.4348` | `+0.3837` vs. `+0.2098` (`0.001`) | `+1.1057` vs. `+0.1634` (`0.001`) | `+0.3837` vs. `+0.4017` (`0.677`) | `0.4348` vs. `0.3402` (`0.262`) | `+0.3494` vs. `+0.3044` (`0.412`) |
| **Full archive · active bios** (`142 / 38 / 10`, unweighted) | `0.2101` (`29.8`) | `0.4296` (`61/142`) | `+0.3613` vs. `+0.1444` (`0.001`) | `+1.0899` vs. `+0.1415` (`0.001`) | `+0.3613` vs. `+0.3940` (`0.286`) | `0.4296` vs. `0.2762` (`0.008`) | `+0.2767` vs. `+0.2678` (`0.771`) |
| **Leave-Carpathian-out · active bios** (`29 / 7 / 7`, comp-eq) | `0.3500` | `0.5143` | `+0.3773` vs. `+0.2522` (`0.017`) | `+0.8539` vs. `+0.1701` (`0.025`) | `+0.3773` vs. `+0.4135` (`0.557`) | `0.5143` vs. `0.4087` (`0.342`) | `+0.5310` vs. `+0.4017` (`0.346`) |
| **Full archive · `matched_null_trans`** (`238 / 68 / 20`, comp-eq) | `0.0665` | `0.2172` | **`+0.5014`** vs. `+0.1997` (`0.001`) | **`+2.0585`** vs. `+0.2460` (`0.001`) | — | — | — |
| **Study 73 regional rare `trans`** (`5 / 5 / 5`, comp-eq) | `0.3000` (`1.5`) | `0.6000` (`3/5`) | `+0.6718` vs. `+0.0630` (`0.001`) | — | `+0.6718` vs. `+0.4577` (`0.080`) | `0.6000` vs. `0.2046` (`0.076`) | — |

Case-level provenance (`module_b.full_archive.active_biographies.cases` in [persistence_scale.json](persistence_scale.json)) highlights why component-equalized weighting matters alongside pooled totals: the `61` sibship-union recoveries span `24` of `38` eligible parents across `6` of `10` family components, while two large Carpathian components—Kunszállás component `51` (`34 / 78` cases) and Rákóczifalva component `8235` (`10 / 32` cases)—supply `110` of all `142` trials. Excluding those two components alone leaves `17 / 32` recoveries across `8` parents (versus `12.5` single-child expected, distinct from leaving out the entire Carpathian region). Weighting all ten components equally moves the observed `S_union` rate barely (`0.4296` pooled vs. `0.4348` component-equalized) while raising the `Null 3a` Mendelian expectation from `0.2762` to `0.3402`, shifting the two-sided probability from `0.008` (pooled) to `0.262` (component-equalized).

Module B resolves the distributed-family question with two convergent controls:

1. **Sibships recover more of a parent's carried subset than single children or unrelated same-site groups (`Null 1` and `Null 2`), and *passive Mendelian transmission accounts for that lift* (`Null 3a` and `matched_null_trans`).** Pooling children lifts binary `>= 2` recovery from `29.8 / 142` (`21.0%`) to `61 / 142` (`43.0%`, `+50` cases gained) and exceeds matched unrelated same-site $k$-groups on parent-specific subset retention (`Spec_raw` `+0.384` vs. `+0.210`, `p = 0.001`; `Spec_adj` `+1.106` vs. `+0.163`, `p = 0.001`; replicating outside the Carpathian Basin at `p = 0.017`). Yet `matched_null_trans`—built from uncorrelated chromosomes—shows an *even larger* lift over `Null 2` (`Spec_raw` `+0.501` vs. `+0.200`, `p = 0.001`; `Spec_adj` `+2.059` vs. `+0.246`, `p = 0.001`), because any set of chromosomes a parent carries segregates across offspring at `50%` per locus, regardless of whether those chromosomes form a population pattern. Exact marker-level Mendelian gene-dropping with random local spouses (`Null 3a`) matches observed `Spec_raw` directly (`+0.384` vs. `+0.402`, `p_2s = 0.677`; leave-Carpathian-out `+0.377` vs. `+0.414`, `p_2s = 0.557`) and agrees with component-equalized `S_union` (`0.4348` vs. `0.3402`, `p_2s = 0.262`).
2. **Assortative co-parent ancestry accounts for excess single-child `>= 2` binary retention.** Under `Null 3a`, each co-parent's chromosomes are drawn independently from local site marginal frequencies, which underpredicts single-child `>= 2` binary co-occurrence (`0.210` observed vs. `0.093` `Null 3a`, unweighted `p = 0.001`) because real co-parents in admixed or Avar cemeteries carry multi-chromosome ancestry streams together. Conditioning on **both recorded parents (`Null 3b`)** across the `39` multi-child couple cases brings unweighted `s_single` (`0.131` vs. `0.080`, `p_2s = 0.214`), `s_union` (`0.410` vs. `0.301`, `p_2s = 0.346`), `Spec_raw` (`0.402` vs. `0.439`, `p_2s = 0.546`), and `Spec_single` (`0.277` vs. `0.268`, `p_2s = 0.771`) within Mendelian expectations. (On component-equalized couples, `n = 3` components yields one elevated non-Carpathian component with `2` cases, leaving component-equalized `s_single` `0.251` vs. `0.092` while `Spec_raw` and `Spec_single` match `Null 3b` at `p_2s = 0.41–0.43`.)
3. **Pre-unblinding `3+`-generation reassembly power gate (`underpowered_descriptive_only`).** Across all `154` directed `3`-generation chains (`222` qualifying `G0 >= 2` cases concentrated in just **`5` independent components**; `8` cases in `2` components outside the Carpathian Basin), synthetic power at $\alpha = 0.05$ reaches only **`9.7%`** at `3.0×` assortative spouse odds (`7.7%` outside the Carpathian Basin), well below the pre-registered `80%` threshold. Descriptive `3`-generation trajectories—`26 / 222` remaining `>= 2` in `G1`, `196 / 222` dropping `< 2` in `G1`, `47 / 222` showing `G1 < 2 -> G2 >= 2`, and `64 / 222` retaining one constituent in `G2` after `G1 < 2`—therefore supply worked observations without confirmatory power.

---

## Module D — Worked community-transition dossier: Rákóczifalva and the Carpathian four-cemetery contrast

Keeping Rákóczifalva separated from pan-archive inference shows how a pattern's *apparent* scale depends on whether a community is ancestry-homogeneous or undergoing demographic transition.

### 1. Four-cemetery Carpathian contrast (strictly held-out `fit + reference`)

Note that `site.startswith("Rákóczifalva")` combines `304` Atlas individuals from `Rákóczifalva-Bagi-földek` and `16` from neighboring `Rákóczifalva-Bivaly-Tó` (`320` total; all `35` Module B multi-child cases sit inside `Rákóczifalva-Bagi-földek`). Within-site `S1/S2/S3` correlation requires at least two active held-out `fit` components, so `Kunszállás` (`1` component) and `Leobersdorf` (`1` `fit` component plus `3` `reference` components) appear as `—` on those rungs.

| Cemetery | Atlas total (`fit / cat / ref`) | Held-out components | `hpat_685c92bd9ef3` `>= 2` (`>= 4`; max) | `hpat_45081b20fea5` `>= 2` (max) | Within-site `9ef3` raw `S1 / S2 / S3 / S4` | Within-site `9ef3` `adj` `S1 / S2 / S3 / S4` |
|---|---:|---:|---|---|---|
| `Kunszállás` | `56` (`43 / 10 / 3`) | `1` | **`32 / 46`** (`14`; `9`) | `6 / 46` (`4`) | `— / — / — / —` (`1` component) | `— / — / — / —` |
| `Leobersdorf` | `110` (`87 / 19 / 4`) | `4` | **`46 / 91`** (`16`; `6`) | `14 / 91` (`3`) | `— / — / — / -0.016` | `— / — / — / +0.003` |
| `Rákóczifalva` | `320` (`234 / 71 / 15`) | `33` | **`35 / 249`** (`4`; `7`) | `3 / 249` (`3`) | **`+0.135 / +0.132 / +0.136 / +0.008`** | `+0.001 / +0.042 / +0.006 / +0.008` |
| `Mödling` | `332` (`272 / 45 / 15`) | `19` | **`0 / 287`** (`0`; `1`) | **`0 / 287`** (`1`) | `+0.319 / — / +0.235 / +0.277` (all `< 2`, uniform negative `z_raw`) | `+0.031 / — / -0.037 / -0.003` |

Placed alongside published pedigrees and community boundaries at Rákóczifalva ([Gnecchi-Ruscone et al., 2024](https://www.nature.com/articles/s41586-024-07312-4)) and neighboring Leobersdorf and Mödling ([Wang et al., 2025](https://www.nature.com/articles/s41586-024-08418-5)), `hpat_685c92bd9ef3` and `hpat_45081b20fea5` behave globally as **`S4_community` patterns**: `Kunszállás` (`32 / 46`, `69.6%`, drawn from `1` held-out component) and `Leobersdorf` (`46 / 91`, `50.5%`, across `4` components) carry at least two constituent chromosomes across each cemetery while `Mödling` (`20 km` from Leobersdorf) records `0 / 287` (its positive raw products reflect uniform negative `z_raw` against the global catalog mean and collapse to `-0.037..+0.031` under `PC10`). Inside heterogeneous `Rákóczifalva` (`33` held-out components spanning pre-`550 CE` [`0 / 10` `>= 2`], early `<= 650 CE` [`13 / 114` across `3` components], and late `> 650 CE` [`22 / 135` across `4` components]), unrelated Rákóczifalva families show near-zero cross-constituent correlation (`S4 = +0.008` for `9ef3`, `+0.012` for `hpat_45081b20fea5`) while within-lineage `S1–S3` stays elevated (`+0.132` to `+0.241` raw, collapsing to `~0.00–0.04` after `PC10`). When two ancestries co-reside inside one transitioning cemetery, an ancestry-driven community pattern transiently concentrates inside specific represented kin components before admixture erases it—tracking cemetery family composition without identifying an explicit marriage rule or intact 16-chromosome transmission through any single family.

### 2. Rákóczifalva distributed transmission, `RKF028`, and record-flag sensitivity

Across `Rákóczifalva-Bagi-földek`, `35` qualifying multi-child `(parent, pattern)` cases (`14` parents, `2` connected components) recover `>= 2` parental constituents in `1.0` single-child expected case versus **`10` sibship-union cases** (all `10` inside component `8235`: `RKF218` `6` cases, `RKF185` `2`, `RKF028` `1`, `RKC033` `1`). Restricting strictly to individuals with `review == "none"` drops `4` cases (`31` cases across `13` parents in `2` components) and retains **all `10` union recoveries**. Both all-record (`Spec_raw = +0.437` vs. `Null 2` `+0.105`, `p = 0.001`; vs. `Null 3a` `+0.373`, `p_2s = 0.342`; vs. `Null 3b` `+0.486`, `p_2s = 0.963`; `s_union = 0.156` vs. `Null 3a` `0.151`, `p_2s = 0.849`) and clean-review (`Spec_raw = +0.424` vs. `Null 3a` `+0.370`, `p_2s = 0.432`) subsets align with passive Mendelian segregation. Mother **`RKF028`** (`hpat_e7a7b55f1bc9`, chromosomes `2` and `15`, sons `RKF010` and `RKF218`, `review == "none"`) illustrates this mechanism directly: `s_single = 0.0`, `s_union = 1.0`, `Spec_raw = +0.803` (`Null 2 = +0.137`, `Null 3a = +0.375`, `Null 3b = +0.427`; simulated `Null 3b` union rate `0.162`).

### 3. Read-only Study 37 / Study 66 date-gap sensitivity layer

Re-evaluating Study 37's Carpathian export rule (`main_leads.tsv` + `main_windows.tsv`) strictly read-only reproduces all **`508`** original exported Rákóczifalva pairs. Applying only the already-committed Study 66 `mean_ce` corrections from `5b5f6c49` makes **`63`** additional Rákóczifalva pairs qualify (`62` with both individuals in `atlas-catalog`, `62 / 62` in `fit`, `22` known directed parent–child pairs). **Zero (`0 / 62`) connect distinct frozen conservative components**, because existing pedigree arms and measured links in `5b5f6c49` already unite those pairs, showing that the primary Modules A–B component partition remains unchanged by the Study 37 date gap.

For the `RKC021`–`RKC039` pair bridging earlier and later pedigrees (`priority_votes = 20 / 20`, original `date_gap_yr = 1300` corrected to overlapping `650–800 CE`), the candidate chromosome `3` interval (`116,935,323–128,741,642 bp`) overlaps **`20` catalog patterns** (`7` `local_combination`s, `13` `rare_pair` haplotypes, `0` admitted mini-Y cores). None reaches the `>= 0.80` carrier threshold in both men (highest single-sided posteriors: `lc:vtx_1821793147693536` `0.423` in `RKC021` vs. `0.058` in `RKC039`; `rcl_8df8119abc952dc8:h1` `0.400` vs. `0.026`; `rcl_b006507ea031d108:h1` `0.026` vs. `0.443`). No frozen catalog pattern presently traces a confident shared haplotype across that interval, and chromosome-copy identity remains unresolved.

---

## Synthesis and open limits

Taken together, Modules A, B, and D map pattern persistence onto two distinct mechanisms rather than one continuous hierarchy. Physical linkage anchors single-chromosome `cis` patterns (`mini_y_47`, `study73_tier1`, `local_comb_cis`) to `S0_copy`, keeping cross-half coherence `3.6×–6.0×` higher among relatives buried at different sites than among unrelated neighbors in the same cemetery. Across unlinked chromosomes, recombination breaks family-level co-inheritance within a single generation: sibship pooling raises constituent recovery above single children and unrelated same-site groups solely through passive Mendelian segregation (`Null 3a`/`Null 3b` and `matched_null_trans`), so lasting multi-chromosome patterns live either at `S4_community` (when marriage boundaries sort ancestries across neighboring cemeteries, as in the Avar-period Carpathian contrast) or at `S5_population` across macro-regions.

For a pattern-centered atlas, this defines both the leverage and the boundary of importing known person relationships. On single chromosomes, known pedigrees and measured shared segments act as an observational amplifier and copy anchor—letting linked relatives fill in sparse coverage, clarify single-copy phase versus two-copy overlap, and separate living descent from shared place. Across unlinked chromosomes, those relationships act instead as a calibration ruler and boundary condition: offspring pooling helps reconstruct what a sparsely sequenced ancestor carried through passive inheritance, while comparing families against unrelated neighbors pins the social scale that sustains the constellation without treating a pedigree link as independent support that separate loci belong together.

Two empirical limits frame follow-up work. First, `3+`-generation multi-chromosome reassembly remains underpowered (`9.7%` max synthetic power across `5` independent components) until broader multi-generation pedigrees enter public panels outside the Carpathian Basin. Second, single-chromosome `S0_copy` patterns still suffer from high marker missingness in individual ancient genomes, leaving **Module C** (copy-constrained sparsity repair and family-pooled mini-Y observation recovery) as the natural separate next audit.

---

## Reproduction

Run the standalone standard-library verifier from the repository root:

```sh
python3 -B audits/verify_persistence_scale.py
```

To regenerate [persistence_scale.json](persistence_scale.json) on a Linux compute host using the pinned Discovery toolkit (`ffe1594e551a1f5f306ce1114f6decdd2987febe`, Python `3.13.18`, NumPy `2.5.5`), supply the verified read-only input paths as explicit arguments:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
nice -n 10 python3 -B -W error -m audits.persistence_scale \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --history-dir "$HISTORY_F7734405" --study73-tsv "$STUDY73_TSV" \
  --study37-leads "$STUDY37_LEADS" --study37-windows "$STUDY37_WINDOWS" \
  --chroms 1-22 --verify-serial-chroms 21,22 --workers 10 \
  --n-boot 1000 --n-perm 1000 --n-rep 1000 \
  --out work/persistence_scale.json
```
