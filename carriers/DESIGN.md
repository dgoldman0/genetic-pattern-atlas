# Multi-contributor reconstructed-pattern carrier search across 45 panels

The [parental reconstruction expansion](../expansion/README.md) tested allele prediction in held-out children using two contributors and flank orientation. Two-contributor predictions outperformed cohort frequencies, simple averaging and single contributors, while joint three-person coupling fell short against equal pooling of two independent single-contributor models. That left the second question of the [atlas design](../DESIGN.md) untested: whether reconstructing a single multi-person haplotype pattern from three or more contributors (`k ≥ 3`) improves **carrier discovery** over pairwise search and pairwise pooling while controlling false nominations.

This study pre-registers and freezes a multi-contributor carrier-search evaluation across the 45-panel canonical registry (`a836c695`, [Discovery 0.8.4](https://github.com/dgoldman0/genetic-network-discovery/tree/e01ce82b08ea845d57103420a6a15d8e45112898) and [Genetic Kinship 0.2.4](https://github.com/dgoldman0/genetic-network-discovery/blob/e01ce82b08ea845d57103420a6a15d8e45112898/genetic_kinship/RECONSTRUCTION.md)) and the Study 71 45-panel packed genotype matrix (`merged_45panel`), strictly before reading or scoring any historical test-locus genotypes. All earlier Atlas experiments (`benchmark/`, `sparse_anchors/`, `calibration/`, `tracking/`, `reconstruction/` and `expansion/`) remain untouched.

## Inputs, identity screening and component-disjoint pools

Read all external inputs strictly read-only and verify every byte size and SHA-256 digest in [inputs.tsv](inputs.tsv). Apply `genetic_network.identity.Registry` on release `a836c695d7c894c16a7893174d265b37286dad636b4b9d9513a86b7bc6a9509c` (commit `70c55cbeae21a28edb5b0ffb96b4620944fdbb24`) before selecting any locus or building any pool:

* Retain only unreserved, unheld, review-clean `PRIMARY` profiles whose `master_id` matches `Registry.masters` exactly (`11,215` eligible individuals across `merged_45panel`, excluding all `76` endpoints of the `39` held pairs globally and dropping all `3` retired duplicate assays).
* Retain unrestricted canonical `source_networks` membership, matching `canonical-registry-v1`, Discovery's cohort selector and `expansion/`.
* Build global connected components over all eligible profiles using close-family links (`parent_child`, `full_sibling` in `context/merged/relationships.tsv`) together with standard-map (`grch37_1240k_std`) regional-candidate pairs (`context/merged/regional_intervals.jsonl`).
* For every canonical cohort `H` touched by any test case, exclude every connected component touched by any case in either testbed to form the screened outside cohort set `outside_H`. From `outside_H`, reserve three deterministic isolated profiles (degree zero in `a836c695`, preferring `snps_1240k ≥ 300,000`, tie-broken lexically by `genetic_id`) as distinct donor fixtures (`u_splice` for candidate partial-match splicing, `u_half_contrib` for half-truncated contributor splicing, and `u_out` for mixed-copy contamination). Partition the remaining connected components of `outside_H` into two equal halves (`ref_pool` and `search_pool`) stratified by dominant archaeological `site` so that no family or regional component crosses between `ref_pool`, `search_pool`, `reserve_pool` and the testbed components.

Because neither the held-out target `T` nor any decoy in `search_pool` enters `ref_pool`, every candidate — carrier and decoy alike — is scored strictly out-of-sample against identical reference frequencies.

## Historical testbeds and stress regimes

Evaluate `16 cM` windows (`16` left-closed, right-open blocks of `1 cM`) on autosomal transversions of the AADR v66.p1 GRCh37 2M compatibility map, excluding chromosome 6 at 25–35 Mb and chromosome 8 at 7–13 Mb inclusive. Scan candidate intervals on a `4 cM` grid without reading genotypes. For each unique target individual `T`, select one locus deterministically by metadata alone:

| Testbed | Target `T` and contributor geometry (`L = 16 cM`, `k ≥ 3`) | Regimes | Purpose |
|---|---|---|---|
| `clique_carriers` (primary) | Non-immediate-kin member `T` of a maximal `≥ 4`-person regional clique (`k = 3..6` clique contributors none of whom is a `parent_child` or `full_sibling` of `T`), sharing canonical cohort `H`. Maximize `(k, cohort_size, -chrom, -start)`. | `observed`, `sparse`, `complementary`, `mixed_copy` | Tests held-out carrier discovery among `64–479` real ancient cohort decoys across natural, low-coverage, non-overlapping-block and mixed-copy regimes (`150` unique targets across `21` components and `8` cohorts; `59` outside `carpathian_migration`). |
| `parent_withheld` (unlinked discovery) | Eligible child `T` whose recorded parent `P` has `k ≥ 3` non-kin regional neighbors sharing cohort `H` (`P` is withheld completely from contributors and pools). Exclude any contributor linked as immediate kin of `T` or another known parent. Maximize `(k, contributor_edge_density, cohort_size, -chrom, -start)` without conditioning on `T`'s own edges. | `observed` (stratified by `unlinked` = `0` direct edges from contributors to `T` vs. `linked` = `≥ 1` edge) | Tests realistic unlinked carrier discovery when the connecting parent is missing and contributors sit across a star (`143` unique children across `23` components and `7` cohorts; `83` unlinked, `60` linked; `42` outside `carpathian_migration`). Because `T` inherits only one of `P`'s two chromosome copies, roughly half of unbiased stars transmit the copy shared with the dominant contributor cluster. |

The four `clique_carriers` regimes test distinct failure modes on the exact same `150` held-out targets and full `search_pool` decoys (which always keep their full natural ancient coverage):

1. **`observed`:** Unmodified ancient genotypes for all `k` contributors and `T`.
2. **`sparse`:** Low-coverage ancient-DNA stress test. Measure empirical marker observation densities strictly across `ref_pool` profiles. For each contributor and `T`, if observed locus coverage exceeds `20%`, intersect its observations with a deterministically assigned real `ref_pool` missingness mask whose density targets `~15%` final observed coverage; profiles already at `≤ 20%` keep their natural observations. Decoys remain at full natural coverage.
3. **`complementary`:** Direct test of the [atlas design](../DESIGN.md) non-overlapping-block scenario. Mask contributor `i ∈ {0, …, k − 1}` to retain only the `6 cM` sub-window `[lo_i, lo_i + 6)` with `lo_i = round(i · 10 / (k − 1))`, so no single contributor spans more than `37.5%` of the locus while `T` and decoys keep full natural coverage.
4. **`mixed_copy`:** Contributor-set contamination. Keep contributors `0 .. k − 2` intact, splice contributor `k − 1` to carry its own genotypes on blocks `0..7` (`8 cM`) and reserve donor `u_half_contrib` on blocks `8..15`, and append reserve non-carrier donor `u_out` as contributor `k`.

Require at least `40` eligible reference markers (`ref.common | (counts.minor_profiles >= 2)` with `n_ref ≥ 10`) in the window, at least `1` observed eligible marker in `T`, and at least `2` contributors with `≥ 1` observed eligible marker; otherwise abstain across all methods.

## Calibrated model and contenders

All five methods share the exact frequency model empirically calibrated on screened outside pools in `expansion/` (`mode="integrated"`, `FrequencyModel(error=0.005, reference_error=0.005, drift=0.015, log_cap=2.0)`, default Jeffreys prior, `minor_profiles ≥ 2`), identical `1 cM` block reduction (`0.25×` tempering, rare marker LLR capped at `±2.0`, block sum clipped at `±6.0`), and locus genotypes only (zero network-path or metadata bonuses).

Hyperparameters of the multi-contributor haplotype model (`em_prior = 0.92`, `hmm_stay = 0.90`, `n_em = 4`, 20-point Gauss–Legendre angle quadrature on `p = sin²(θ)`) were tuned strictly on `100` odd-chromosome phased 1000 Genomes windows (`EUR` + `EAS`, `12 cM`) and validated once without adjustment on `80` held-out even-chromosome windows (`SAS` + `EUR`, `12 cM` and `16 cM`) using `3,434` natural and `930` sparse ancient outside masks against `100` decoys including `20` same-subpopulation decoys. On held-out `16 cM` windows, `pattern_hmm` improved over `max_pair` across all six regimes (`+6.3` to `+48.8` top-1 percentage points; `+27.6` to `+43.7` points on `rec@5%` across natural, mixed and complementary regimes), outperformed or matched `mean_pair` and `weighted_pair` on `MRR` and `rec@5%` (`+10.0` top-1 points on `k5_sparse`, `+8.7` `rec@5%` points on `k5_mixed`, `+5.0` points on `k3_nat`), and roughly halved `8 cM` partial-match false nominations (`8.8%` vs. `18.8%` on `k5_nat`, `11.2%` vs. `18.8%` on `k5_mixed`, `3.8%` vs. `7.5%` on `k5_comp`), while `14 cM` (`7/8`) partial matches remained difficult (`36%–79%`) across every method.

| Method | Definition | Isolates |
|---|---|---|
| `max_pair` | Best single contributor's summed pairwise block LLR | Pairwise Discovery baseline |
| `mean_pair` | Unweighted mean of the `k` pairwise contributor scores | Naive multi-contributor pooling |
| `weighted_pair` | Block-weighted mean of the `k` pairwise scores using the EM contributor weights `w_{i,b}` | Copy/breakpoint weighting without haplotype inference |
| `pattern_sum` | Exact joint `(x_m, p_m)` quadrature reconstructed haploid posterior, summed block LLR | Reconstructed single-pattern scoring (additive) |
| `pattern_hmm` | Exact joint `(x_m, p_m)` quadrature reconstructed haploid posterior, exact 3-state log-space full-interval sharing log-odds | Primary Atlas contender: reconstructed pattern with continuous-interval partial-match guard |

## Controls, metrics and pre-registered decision rules

Every search records five complementary diagnostics on the identical candidate set:

1. **Ranking on the full cohort search pool:** `top-1`, `top-5`, mean reciprocal rank (`MRR`), and rank percentile `1 − (rank − 1) / search_n`.
2. **Out-of-sample false-nomination recall (`rec@5%`):** For every trial, the maximum score across all `search_n` screened outside decoys defines the empirical `no_carrier` search maximum. Compute each case's `5%` family-wise false-nomination threshold `tau_5%` strictly **leave-one-component-out** (95th percentile of `max_decoy` over all trials outside that case's global connected component), and record `rec@5%` (fraction of targets with `score > tau_5%`, reported with raw counts `k/n`) alongside realized `no_carrier_fp`.
3. **Same-site decoy false nominations (`same_site_fp`):** Among trials with at least one screened outside decoy sharing the target's exact archaeological `site` (`137/150` in `clique_carriers`, `140/143` in `parent_withheld`), fraction where the strongest same-site decoy exceeds `tau_5%`.
4. **Real spliced partial-match controls (`half_fp`, `p78_fp`):** Score two spliced controls per trial using `T`'s real genotypes over blocks `0..7` (`8 cM`, `half`) or `0..13` (`14 cM`, `p78`) and reserve donor `u_splice` on the remainder, recording how often each exceeds `tau_5%`.
5. **Known-inheritance synthetic controls (`controls`):** Generate one seeded draw per `clique_carriers` locus across all four regimes (`seed = [90502, regime_idx, case_idx]`), drawing local frequencies `p ~ Beta(M μ, M(1 − μ))` with `M = (1 − 0.015) / 0.015`, independent founder alleles, `0.5%` symmetric error, exact historical missingness masks for contributors, target and `100` `search_pool` decoys, plus explicit `opp` (opposite-copy), `half`, and `p78` ground-truth controls.

Compute paired 95% percentile confidence intervals for `pattern_hmm` (and `pattern_sum`) minus each baseline (`max_pair`, `mean_pair`, `weighted_pair`) by resampling entire global connected components `4,000` times with replacement (NumPy `default_rng(90503)`), preserving target weighting.

Pre-register two distinct decision gates before scoring any historical genotype:

* **Adequacy floor:** At least `60` supported targets across at least `12` global connected components, including at least `15` supported targets outside `carpathian_migration`. Tests below this floor are `unresolved`.
* **Gate 1 (Multi-contributor value over pairwise Discovery `max_pair`):** Passes for a `(track, regime)` if `pattern_hmm` beats `max_pair` on either `MRR` or `rec@5%` with 95% component-bootstrap `low > 0` AND positive gain outside `carpathian_migration`, while keeping `same_site_fp ≤ 0.08`.
* **Gate 2 (Reconstructed-pattern value over pairwise pooling `mean_pair` and `weighted_pair`):** Passes for a `(track, regime)` if `pattern_hmm` beats **both** `mean_pair` and `weighted_pair` on either:
  * **Discovery gain:** positive `MRR` or `rec@5%` gain with 95% component-bootstrap `low > 0` against both pooling baselines AND positive gain outside `carpathian_migration`, OR
  * **Partial-match control without recall loss:** `half_fp` reduction with 95% component-bootstrap `low > 0` (`other - pattern_hmm > 0`) against both pooling baselines AND positive reduction outside `carpathian_migration`, while maintaining `MRR` and `rec@5%` within `−0.01` of both pooling baselines.
* **Known-inheritance control check:** On `controls`, require `pattern_hmm` to exceed `max_pair` in `MRR` across all four regimes, keep `opp_fp ≤ 0.05` on `mixed_copy`, and verify empirical leave-one-component-out `no_carrier_fp` stays within `[0.02, 0.08]`.

Run the fixed scoring pipeline once with `6` workers (`--verify-npz`) and repeat with `4` workers. Require byte-identical compressed trial archives and summary tables across both runs. Stop after this comparison; label any subsequent analysis separately as exploratory.
