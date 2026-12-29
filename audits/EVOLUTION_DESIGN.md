# Multi-Chromosome Pattern Evolution on `atlas-catalog`: Pre-Registered Empirical Design

## Question and scope

The [Phase 1 identifiability benchmark](EVOLUTION_BENCHMARK.md) (`d54ee53`) mapped where multi-chromosome pattern identity through change is resolvable under authentic ancient DNA sparsity (`L3`) and where phase loss or low dimensionality forces abstention. With the Fisher-`z` effect-size change detector and observability gates verified across all five synthetic negative controls and an unseen `evo-bench-v2` split (`0/64` false histories on both synthetic `N1a` and empirical `N1b` nulls; `80.5–89.1%` overall called precision and `0.69–0.72` macro F1 on `Rare_L4` and `Mixed_L6`), this Phase 2 study applies the frozen methodology read-only to the real ancient genomes in `atlas-catalog`.

The central empirical question splits into two explicitly separated hypotheses:

1. **Beyond macro-ancestry (`Track A`, `LOCO PC1..PC10`-adjusted + `PC1..PC20 + panel` sensitivity audit):** Across `13,152` dated ancient genomes spanning `43,925 BCE` to `1890 CE`, do real multi-chromosome constellations (`L >= 4` rare-anchored or `L >= 6` mixed distinct chromosomes) exhibit cross-chromosome coupling and evolutionary trajectories (`H1`, `H2a`, `H3`, `H4a`, `H5a`) that replicate on independent held-out nuclear families above an end-to-end genome-wide permutation null (`N1b`)? If replicated signals survive `LOCO PC1..PC10`, how much of their cohesion persists after further conditioning on `LOCO PC1..PC20` and fine `owning_panel` deme indicators?
2. **Ancestry-inclusive composite trajectories (`Track B`, explicitly unadjusted for PCs):** When macro-ancestry structure is retained rather than regressed out, how do the dominant multi-chromosome pattern constellations of real human prehistory transform across Composition ($J_{\text{state}}$, $J_{\text{locus}}$, anchored vs. unanchored turnover), Structure ($\Delta \ell_{\text{raw}}$, $\Phi_{\text{struct}}$, $K=1$ vs. $K=2$), and Genealogy across the five chronological horizons `H0..H4`, and what fraction of each constellation's cohesion decomposes into continental `PC1..PC10` clines, fine `PC11..PC20` / `owning_panel` founder structure, and intra-panel residual coupling?

### Frozen inputs and Phase 1 gate compliance

All pinned public inputs remain strictly read-only:
- Working catalog `atlas-catalog` (`manifest.json` SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`, package `0.1.0`, `schema: 1`),
- `genetic-networks` release `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`,
- Verified 45-panel bundle `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`,
- Pinned Discovery toolkit (`genetic_network 0.8.5`, `genetic_kinship 0.2.5`, `adaptive_kinship 0.4.1`).

In strict compliance with the [Phase 1 gate](EVOLUTION_BENCHMARK.md):
- **Admitted operating envelope:** Only constellations spanning `L >= 4` distinct chromosomes in the high-specificity rare-anchored pool (`rare_pair` clusters + `local_combination`s) or `L >= 6` distinct chromosomes in the mixed-frequency pool (`rare_pair` + `local_combination` + `short_ld`) are eligible for genealogy classification using the exact frozen calibrated thresholds from `audits/evolution_benchmark_patch.json` (`theta_adj = 4.0`, `theta_raw = 5.0`, `theta_k2 = 3.0`, `theta_pair_within = 1.8`, `theta_pair_early_max = 1.2`, `theta_pair_late_min = 2.6`, `theta_pair_jump = 2.2`, `theta_br_anc = 1.8`, `theta_br_attach = 2.0`, `theta_br_excl = 1.8`, `theta_br_jump = 1.6`, `min_pair_w = 80.0`, `min_excl_w = 20.0`).
- **Excluded / abstain-only on unphased 1240K ancient data:** Higher-order four-cell conditional interactions (`Tier S2`: `H2b`, `H4b`, `H5a_S2`), same-locus orthogonal-flank origins (`H5b`), and `L <= 3` constellations are excluded from empirical genealogy claims.

## Splits, horizons, geographic scopes, and constituent pools

### Strict split isolation

- **Discovery (`catalog`, `8,273` dated individuals):** Fits all local two-copy haplotype profiles (`3,131` `rare_pair` clusters yielding `3,204` rare haplotypes, `935` `local_combination` chains, `short_ld` windows), fits all per-horizon `LOCO PC1..PC10` + assay/coverage logistic baselines, constructs genome-wide cross-chromosome residual graphs, nominates all candidate multi-chromosome constellations, and fits all composite EM models ($K = 1, 2$) and cross-epoch Fusion/Branching partitions.
- **Primary held-out replication (`heldout_all`, `3,915` independent nuclear `family_unit` representatives from `fit + reference`, zero family overlap with `catalog`):** Scores every pairwise tail enrichment, held-out composite likelihood gain ($\Delta \ell_{\text{raw}}$, $\Delta \ell_{\text{adj}}$), structural isomorphism ($\Phi_{\text{struct}}$), Jaccard turnover ($J_{\text{state}}, J_{\text{locus}}$), cross-epoch Fisher-`z` effect-size change ($Z_{\Delta\zeta}$), and `EvolutionTracker` classification.
- **Secondary strict replication (`fit_only`, `1,853` nuclear `family_unit` representatives that never entered `reference` PCA or MAF construction):** Re-evaluates held-out log-likelihood gains and replication rates for all surviving constellations to verify that `reference` PCA fitting introduced no optimistic bias.

### Chronological horizons and geographic scopes

Both tracks evaluate the exact five horizons pinned in Phase 1 (merging sparse boundary eras so every horizon clears the Phase 1 sample-size floor):

| Horizon | Constituent eras (`mean_ce`) | `Global` (`catalog` / `heldout_all` reps / `fit_only` reps) | `WestEurasia` (`catalog` / `heldout_all` reps / `fit_only` reps) |
|---|---|---:|---:|
| `H0` | `Paleo_Meso` + `Neolithic_CA` (`< -3000`) | `1,290` / `612` / `299` | `1,000` / `472` / `227` |
| `H1` | `Bronze_Age` (`[-3000, -1000)`) | `1,393` / `647` / `320` | `871` / `452` / `233` |
| `H2` | `Iron_Age` (`[-1000, 0)`) | `1,414` / `611` / `253` | `905` / `370` / `142` |
| `H3` | `Roman_LateAnt` + `Early_Med` (`[0, 1000)`) | `2,474` / `1,269` / `629` | `1,967` / `1,039` / `535` |
| `H4` | `High_Late_Med` + `Post_Med` (`>= 1000`) | `1,702` / `776` / `352` | `1,017` / `443` / `184` |
| **Total** | **`43,925 BCE` to `1890 CE`** | **`8,273` / `3,915` / `1,853`** | **`5,760` / `2,776` / `1,321`** |

Running both **`Global`** (`13,152` people) and **`WestEurasia`** (`9,365` people, using the exact deterministic panel/region mapping from [BIOGRAPHIES_DESIGN.md](BIOGRAPHIES_DESIGN.md)) tests whether multi-chromosome constellations reflect inter-continental macro-clines or persist inside a single dense continental transect with `>= 370` held-out family representatives in every horizon.

### Constituent pattern pools

Masked regions (`chr6` MHC `25–35 Mb` and `chr8p23` inversion `7–13 Mb`) are excluded throughout.

- **Pool R (High-specificity lineage pool):** All `3,204` rare cluster haplotypes (from `3,131` connected `rare_pair` clusters) plus all `935` `local_combination` chains = `4,139` patterns across all `22` autosomes, filtered strictly on `catalog` to patterns with actual carrier presence (`>= 5` `catalog` individuals at `P >= 0.25` and `>= 3` at `P >= 0.50`) and observed (`>= 25` individuals) in at least `2` horizons. Within each individual horizon `h`, patterns must also clear that same `catalog` actual-carrier floor before entering horizon `h`'s pairwise correlation matrix, preventing zero-carrier sequencing-depth prior shrinkage from generating spurious pairwise correlations.
- **Pool M (Mixed-frequency pool for `L >= 6` scan):** Pool R augmented with up to `20` well-powered multi-template `short_ld` windows per chromosome (`<= 440` windows total, selected deterministically on `catalog` by callability and non-overlapping `>= 2 cM` spacing without inspecting held-out data).
- **Adjacent *cis* flanks:** Whenever a locus enters a nominated constellation, its nearest adjacent (`0.5–2.5 cM`) `short_ld` window is attached for *cis*-flank continuity LLR (`H1_flank` / `N2b` checks).

## Pre-registered empirical modules

### Module E1: Genome-wide cross-chromosome excess coupling census vs. empirical permutation null (`N1b`)

Within each geographic scope (`Global`, `WestEurasia`) and each horizon `H0..H4`, compute per-pattern residuals on `catalog` and `heldout_all` from a ridge **logistic** regression (`LOCO PC1..PC10` fit strictly on `reference`, assay indicators `1240k`/`Shotgun`/`Twist`/`Other`, genome-wide call rate `cov_gw`, and per-pattern call fraction, fit strictly on `catalog`), zeroing out any pattern lacking actual `catalog` carriers in horizon `h`, then compute the exact-mask cross-chromosome pairwise Fisher-`z` matrix (`within-chrom = 0`, `min_n = 25`) across all eligible Pool R patterns via BLAS matrix products (`_epoch_pair_corr_mats`).

1. **Discovery-to-held-out tail replication:** Nominate the top `K = 500` cross-chromosome pairs per horizon (and all pairs clearing `|z_disc| >= 4.0`, `4.5`, `5.0`) strictly on `catalog`, and evaluate on independent `heldout_all` families: same-sign fraction, count clearing `z_rep >= 2.0` (one-sided in discovery sign), count clearing `z_rep >= 3.0`, and mean held-out correlation effect size $\bar{\zeta}_{\text{rep}}$.
2. **Matched real-genome permutation null (`N1b`, `19` replicates):** Repeat the exact same `catalog` nomination and `heldout_all` replication across `19` deterministic permutations shuffling chromosomes independently across individuals within `(horizon, LOCO-PC stratum, assay)` cells on both splits. Compare observed held-out replicated pair counts against the `19`-permutation median, maximum, and empirical one-sided `p`-value `(1 + #{perm >= obs}) / 20`.
3. **Fine-deme sensitivity audit (`LOCO PC1..PC20` + `owning_panel` fixed effects):** Re-score all held-out-replicated pairs (`z_rep >= 2.5`) after additionally conditioning on `LOCO PC1..PC20` and `owning_panel` fixed effects (fit strictly on `catalog`) to quantify how much beyond-`PC10` cross-chromosome coupling is attributable to unmodeled fine population/founder structure versus intra-panel association.

### Module E2: Track A — Beyond-`LOCO PC1..PC10` multi-chromosome pattern evolution

Using the `catalog`-only PC-adjusted cross-chromosome correlation graphs across `H0..H4`, nominate distinct-chromosome candidate constellations strictly on `catalog` across four complementary discovery paths (explicitly allowing unanchored `H1b`, diverging `H2a`, fusing `H3`, reassembling `H4a`, and convergent `H5a` patterns to enter without fixed-core bias):

1. **Per-horizon multi-chromosome hubs (`H0..H4`):** Greedy high-degree distinct-chromosome cliques (`L >= 4` in Pool R; `L >= 6` in Pool M) seeded within each horizon and expanded to uniform candidate pool size (`C = 12` for Pool R, `C = 16` for Pool M) by adding their highest cross-epoch co-occurring distinct-chromosome partners across all other horizons.
2. **Cross-epoch Fusion nominations:** Distinct-chromosome `2+2` or `3+3` blocks showing early (`H0–H1`) within-block coupling, low early between-block coupling, and strong late (`H2–H4`) between-block Fisher-`z` jump strictly on `catalog`.
3. **Cross-epoch Branching nominations:** Distinct-chromosome early ancestral cores (`H0–H1`) with two diverging late (`H2–H4`) branches exhibiting negative carrier-weighted exclusivity strictly on `catalog`.
4. **Adjacent-horizon chained turnover & disjoint convergence nominations:** Sequential hubs linked across adjacent horizons (`H0→H1→H2→H3→H4`) with zero endpoint overlap requirement, plus highest-coupling early (`H0–H1`) and disjoint late (`H3–H4`) hub pairs.

Deduplicate nominated candidate chromosome-pattern sets (locus Jaccard `< 0.50`), retain up to `48` top `catalog`-nominated constellations per `(scope, pool)` cell (`Global` and `WestEurasia` × Pool R `C = 12` and Pool M `C = 16`), and classify every constellation with the exact frozen `EvolutionTracker` (`d54ee53`) scoring strictly on `heldout_all` (and auditing `fit_only` separately).

- **End-to-end empirical null (`N1b`, `5` full genome-wide replicates):** Execute the exact same `catalog` nomination + deduplication + `EvolutionTracker` scoring pipeline on `5` chromosome-permuted real datasets (`(horizon, LOCO-PC stratum, assay)` strata) so empirical `H1..H5` discovery counts are calibrated against the full post-selection null distribution, not nominal per-test `p`-values.
- **Fine-deme sensitivity (`PC1..PC20 + owning_panel`):** Re-evaluate every Track A constellation receiving an `H1..H5` call after replacing `LOCO PC1..PC10` covariates with `LOCO PC1..PC20` + `owning_panel` indicators, reporting both original (`PC10`) and fine-deme-adjusted (`PC20+panel`) held-out $\Delta \ell_{\text{adj}}$ and classification labels side by side.

### Module E3: Track B — Ancestry-inclusive composite pattern biographies (`use_covariates=False`)

Nominate up to `32` top distinct-chromosome constellations per `(scope, pool)` (`Global` and `WestEurasia`, Pool R `C = 12` and Pool M `C = 16`) strictly from unadjusted `catalog` cross-chromosome correlation graphs across `H0..H4` using the same four discovery paths (hubs, fusion, branching, chained turnover/convergence), and classify them strictly on held-out `heldout_all` families with `EvolutionTracker(..., use_covariates=False)` (explicitly labeled **ancestry-inclusive**).

For every classified Track B constellation, decompose its held-out composite likelihood gain across three nested baseline models on the exact same held-out individuals:
- **Total raw composite cohesion:** $\Delta \ell_{\text{raw}}$ (epoch marginal baseline),
- **Beyond-`LOCO PC1..PC10` cohesion:** $\Delta \ell_{\text{PC10}}$ (macro-cline adjusted),
- **Beyond-`LOCO PC1..PC20 + owning_panel` cohesion:** $\Delta \ell_{\text{PC20+panel}}$ (fine-deme adjusted).

Report the full distribution of Track B classifications (`H1a`, `H1b_loc`, `H1b_all`, `H2a`, `H3`, `H4a`, `H5a`, `ABSTAIN`), composition turnover ($J_{\text{state}}, J_{\text{locus}}$), structural isomorphism ($\Phi_{\text{struct}}$), and variance-decomposition fractions across real prehistoric horizons.

### Module E4: Decoupled existence and history evidence, epistemic states, and worked biographies

Every nominated constellation in Track A and Track B retains a decoupled two-axis evidential ledger (`EvolutionEvidence`), separating:

1. **Pattern existence (`PatternExistenceEvidence`, Axis 1):** Independently evaluates whether a replicated multi-chromosome association manifests above the active baseline (`pc_adjusted` in Track A, `ancestry_inclusive` in Track B), per horizon (`H0..H4`) and overall (`PRESENT` with temporal span `single_epoch` / `multi_epoch` / `all_epochs`, `NULL_ANCESTRY`, or `UNRESOLVED`), with its own epistemic state (`STRONG_EVIDENCE`, `WEAK_EVIDENCE`, `INSUFFICIENT_EVIDENCE`) and monotone simulation-calibrated existence probability `p_present` fit strictly on Phase 1 `split_half = 0` ([evolution_calibration.json](evolution_calibration.json)).
2. **Evolutionary history (`EvolutionHistoryEvidence`, Axis 2):** Conditioned on multi-epoch manifestation (or powered cross-epoch Fusion/Branching tests), records non-discarded per-history support, contradiction, and observability across `H1`–`H5`, active discovery-selected held-out competitor-refutation probes (full-constellation weakest early balanced bipartition cut against `H3` Fusion with active-column masking and Kish effective carrier gating `min_cut_carriers = 8.0`; most-exclusive late tripartition and early-vs.-late exclusivity shift against `H2` Branching), an independent four-state epistemic label (`STRONG_EVIDENCE`, `WEAK_EVIDENCE`, `CONFLICTING_EVIDENCE`, `INSUFFICIENT_EVIDENCE`, requiring `STRONG_EVIDENCE` on Axis 1 before Axis 2 can claim `STRONG_EVIDENCE`, and escalating rule-tree vs. calibrated-posterior disagreements to `CONFLICTING_EVIDENCE` so narratives never favor a lower-probability history), case-specific calibrated posteriors over `{H1, H2, H3, H4, H5, N2_gap}` from the Phase 1 out-of-sample verified continuous calibrator, principal competitor, missing discriminators, and an explicit `out_of_envelope_high_snr` flag when real held-out signal exceeds the Phase 1 simulation envelope. Single-epoch manifestations (`single_epoch_manifestation`), null-explained patterns (`explained_by_null_baseline`), and phase-gated `H5b` proposals (`phase_limited_h5b`) keep their Axis 1 existence assessment intact while explicitly reporting History as `INSUFFICIENT_EVIDENCE` (`evaluable = false`).

For the top held-out-replicated constellations from Track A and Track B—alongside top active unresolved (`ABSTAIN`) constellations whose partial trajectories show where empirical discrimination stalls—export complete dossiers containing:
1. Exact constituent pattern IDs, chromosome coordinates (`Mb`), layer tiers, and marker counts;
2. Per-horizon (`H0..H4`) held-out $\Delta \ell_{\text{raw}}$, $\Delta \ell_{\text{PC10}}$, $\Delta \ell_{\text{PC20+panel}}$, `fit_only` $\Delta \ell$, active constituent sets, adjacent $J_{\text{state}}$ / $J_{\text{locus}}$, endpoint $\Phi_{\text{struct}}$, and cross-epoch `Z_Δζ` diagnostics;
3. Aggregate geographic/panel/era distribution of top held-out carrier families (no personal data);
4. **Direct vs. partial carrier audit:** Count of held-out family representatives per horizon carrying **direct multi-marker calls (`>= 2` observed minor alleles inside a rare cluster or `P_local >= 0.8`) on `>= 2` and `>= 3` active constituent chromosomes simultaneously**, separating directly observed multi-chromosome co-carriage from purely probabilistic partial-observation pooling.

## Verification, runtime scaling, and stopping rule

Before launching the full real-data scan, run a `< 30 s` pilot (`--pilot`) measuring load time, single-horizon `4,139 × 4,139` BLAS timing, per-constellation `EvolutionTracker` timing, and peak RAM, and ask for approval if full primary + byte-identical repeat execution would exceed `20 min` or write `> 10 GB` of temporary disk. Run the final empirical script (`audits/evolution.py`) twice on the pinned Linux compute host with distinct worker counts (e.g., `--workers 12` and `--workers 8`, `OPENBLAS_NUM_THREADS=1`, `nice -n 15`, `-B -W error`) into a dedicated output directory and require byte-identical canonical JSON outputs (`cmp`). Keep `atlas-catalog` (`91f503e7...`), `studies/`, `SCHEMA_VERSION = 1`, and package version `0.1.0` unchanged, and do not retune thresholds or discovery filters after inspecting held-out `atlas-catalog` results.
