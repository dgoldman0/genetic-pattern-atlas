# Autosomal Branch Longevity on `atlas-catalog`

Across `13,152` dated ancient genomes and all `22` autosomes, no local (`<= 0.9 cM`), longer linked (`<= 2.5 cM`), or cross-chromosome (`2–22` chromosomes) autosomal pattern meets the pre-registered criteria for two distinguishable branches sharing a common core across `1,000` years or longer (`0` splits at `D = 1,000`, `2,000`, `4,000`, or `8,000` years across `14` local/mesoscale tiers and `4` widened cross-chromosome pools). The empirical answer divides sharply by frequency regime rather than collapsing into a single null. For rare variants (`< 3%` reference MAF on `500`-year windows), the blind census and synthetic benchmarks show that current ancient sample density cannot power two-branch tracking across a millennium (`0 / 7,223` intervals expected-adequate under `< 3%` reference MAF on strict `fit_only`, `0 / 200` synthetic recovery at `pi = 0.015`), leaving genuinely rare autosomal branches unresolved rather than absent. Where the study is powered—intermediate-frequency local patterns (`< 25%` MAF, `197 / 200` synthetic recovery at `pi = 0.15`), longer linked combinations (`<= 2.5 cM`, `194 / 200` synthetic recovery), and widened `2–22`-chromosome constellations (`125 / 200` to `200 / 200` blind synthetic recovery across `2, 3, 4, 6, 12` chromosomes)—shared cores routinely persist over `500` to `2,000` years while branch-specific outer flanks decay through recombination and partner exchange (`M3_recomb` is the strongest competing explanation on `13–15 / 25` top `2.5 cM` spans). A single exploratory intermediate-MAF interval on chromosome `10` (`iv_c10_g0_s0_b0055`, `49.5–50.4 cM`) passes all-window positivity and site-cluster bootstrap over `500` years in the broader West Eurasian held-out cohort (`[-500, 0)` to `[500, 1000)` CE, weaker-branch gain `+0.006836` nats/call, `12 / 12` nominated dating draws positive, `0 / 5` matched controls), yet loses bootstrap and dating support at `1,000` years (`[-500, 0)` to `[1000, 1500)` CE), fails on strict `fit_only`, and sits near the 95th percentile of unconditional recombining-null maxima (`max p = 0.052` across `5,994` complete simulated-null searches).

All analyses follow [AUTOSOMAL_BRANCHES_DESIGN.md](AUTOSOMAL_BRANCHES_DESIGN.md) read-only on the frozen catalog snapshot (`91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`), using the shared two-copy branch models in [branch_models.py](../pattern_atlas/models/branch_models.py) and runners [autosomal_branches.py](autosomal_branches.py), [autosomal_branches_scan.py](autosomal_branches_scan.py), and [autosomal_branches_scale3.py](autosomal_branches_scale3.py). Compact tables, candidate ledgers, synthetic calibration curves, post-scan controls, and simulated-null family-wise error distributions are archived in [autosomal_branches.json](autosomal_branches.json) (`1,040,073` bytes, SHA-256 `4e4be454b0498601d7db13366705c2688d16aea5367c3cb01d2b95ecc6b7d180`).

## Summary of findings

1. **Blind operating ceilings split the study into an underpowered rare regime and powered intermediate, linked, and cross-chromosome regimes.** On strict `WestEurasia fit_only` (`1,853` families), `< 3%` reference MAF on `500`-year windows (`Scale 1a`) yields `0 / 7,223` expected-adequate intervals across `D = 1,000` years, and `D = 8,000` years has `0 / 3` demographically feasible grid pairs. Expanding to `< 25%` MAF (`Scale 1b`, `6,641 / 7,709` expected-adequate on `WE_fit`), `1,000`-year endpoints (`Scale 1c`, `2,262 / 7,223` on `GL_held`), `<= 2.5 cM` spans (`Scale 2`, `2,849 / 2,849`), and `2–22`-chromosome constellations (`Scale 3`) supplies the powered tests needed to interpret empirical nulls.
2. **Fresh-seed synthetic benchmarks (`5,000` trials) measure discovery power and null rates.** Across `3,400` local/mesoscale trials (`17` specs × `200` seeds), all `6` nulls produce `0 / 1,200` full passes while persistent splits at `pi = 0.15` reach `194–197 / 200` adequate recovery (`127–160 / 200` full passes). Across `1,600` end-to-end Scale 3 trials embedded in `380` multi-chromosome distractors, blind `5`-fold `2`-core discovery produces `0 / 600` false nominations across `3` cross-chromosome nulls and recovers `62.5–100%` (`125 / 200` to `200 / 200`) of planted `2, 3, 4, 6,` and `12`-chromosome topologies including multi-locus same-chromosome configurations.
3. **Full `22`-autosome local and mesoscale scans (`1,061,255` unit-starts) recover persistent cores alongside outer-flank recombination, with `0` splits qualifying at `D >= 1,000` years.** All `< 3%` MAF tracks and `138` archived `M >= 6` rare clusters yield `0` adequate comparisons (the motivating chromosome `10` cluster `rcl_c0320066f77f841e` fits two disjoint flanks sharing `0` core markers). Across powered `Scale 1b` (`251` nominations) and `Scale 2` (`429` nominations), shared cores beat ancestry (`M1 > M0`) in `8 / 13` to `25 / 25` (`61.5–100%`) top adequate spans, while recombination decay (`M3_recomb`) and late-window partner exchange dominate end-window comparisons.
4. **A single exploratory `500`-year local split (`iv_c10_g0_s0_b0055`) survives local sensitivity checks on `WE_held` but decays by `1,000` years.** On `scale1b_optA_WE_held_500yr` (`[-500, 0)` to `[500, 1000)` CE), `iv_c10_g0_s0_b0055` passes site-cluster bootstrap (`+0.006836`), assay/site/country sensitivity checks, `12 / 12` nominated dating draws, and `0 / 5` matched controls; extending to `D = 1,000` years or restricting to strict `WE_fit_500yr` removes bootstrap and dating support.
5. **Widened Scale 3 discovery (`99,592` evaluations across `2–22` chromosomes), Carpathian direct-marker scoring, and `5,994` complete simulated-null searches yield `0` persistent cross-chromosome splits and quantify the genome-wide error budget.** Screening `77,852` blind `2`-core communities (`5` folds, including `5,854` across `2–4` chroms and `63,912` multi-locus same-chrom sets) plus `21,740` hierarchy/intersection tests yields `1` adequate `D = 500`-year Global split (`15` chroms, `24` loci) that collapses against `M3_recomb` and bootstrap (`+0.000517`, `p = 0.649`), while direct hidden-allele scoring of the `11`-member Carpathian intersection (`163,812` calls) is negative in every period. Across `999` independent complete searches per null, `NULL_OPPOSITE_COPY` (`83 / 999` all-windows-positive without bootstrap, reduced to `1 / 999` with bootstrap) and `NULL_RECOMB_EXCHANGE` (adequate-max `q95 = +0.006898`) bound the empirical tail.

## Scope, partitions, and blind operating ceilings

The study operates read-only on `atlas-catalog` (`13,152` dated individuals: `8,273` `catalog`, `2,810` `fit` representing `1,853` nuclear families in strict `fit_only`, and `2,069` `reference` combined with `fit` into `3,915` nuclear families in `heldout_all`), masking `chr6:25–35 Mb` (MHC) and `chr8:7–13 Mb` (`8p23`). Calendar dates are parsed into full sampling distributions for `20`-draw resampling (`7,443` explicit date strings across `6` radiocarbon/historical formats and `5,709` panel interval bounds) and mapped onto the `20` fixed `500`-year grid windows from `[-8000, -7500)` to `[1500, 2000)` CE. Nuclear families are grouped into `5` site-isolated folds (`fit_only` digest `4c2e61fd...`, `heldout_all` digest `dbe00fe9...`) such that every site represented by any member of a test family is excluded from that fold's catalog discovery and calibration subsets, which are split `2:1` by site into disjoint discovery (`fold_disc_start`) and early-calibration (`fold_cal_start`) pools.

To assess both the verbatim rare-marker specification and powered operating regimes without changing the hidden-allele evaluation metric, we executed the blind callability and demographic census before inspecting any held-out allele states across four complementary tracks:

| Track / Scale | Eligibility & window design | Eligible units (`22` autosomes) | `WE_fit` `D = 1,000` ref-MAF exp-adeq | `WE_fit` `D = 1,000` exp-adeq at `r = 0.15` | `WE_held` `D = 1,000` exp-adeq at `r = 0.15` | `GL_held` / `GL_fit` `D = 1,000` exp-adeq at `r = 0.15` |
|---|---|---:|---:|---:|---:|---:|
| **Scale 1a (primary verbatim)** | `< 3%` MAF TVs (`65,451`), dual-grid `0.9 cM`, `500`-yr | `7,223` (`M >= 6`) | `0` (`0.0%`) | `3,570` (`49.4%`) | `6,818` (`94.4%`) | `6,520` (`GL_fit`) |
| **Scale 1b (Option A)** | `< 25%` MAF TVs (`155,772`), dual-grid `0.9 cM`, `500`-yr | `7,709` (`M >= 6`; `5,935` `M >= 24`) | `6,641` (`86.1%`) | `7,159` (`92.9%`) | `7,657` (`99.3%`) | — |
| **Scale 1c (Option C)** | `< 3%` MAF TVs (`65,451`), dual-grid `0.9 cM`, `1,000`-yr | `7,223` (`M >= 6`) | `0` (`0.0%`) | `5,927` (`82.1%`) | `7,052` (`97.6%`) | `7,177` (`GL_held`; `2,262` ref-MAF) |
| **Archived `rare_pair` clusters** | Connected unmasked catalog rare clusters (`3,131` total) | `138` (`M >= 6`; `51` `K = 2`) | `0` | — | — | — |
| **Scale 2 (longer linked)** | Contiguous `>= 3` unmasked `short_ld` windows (`<= 2.5 cM`) | `2,849` spans (`3,660` windows) | — | `2,849` (`100%`) | `2,849` (`100%`) | `2,849` (`GL_fit`) |
| **Scale 3 (across chromosomes)** | Pool R (`4,066`) / Pool M (`+3,660` `short_ld`), `2–22` chroms | `13,151 / 13,152` callable on `22` chroms | — | — | — | — |

Demographic bottlenecks set an absolute horizon ceiling independent of marker density:

| Cohort (`500`-yr grid) | `D = 500` yr (`18` pairs) | `D = 1,000` yr (`17` pairs) | `D = 2,000` yr (`15` pairs) | `D = 4,000` yr (`11` pairs) | `D = 8,000` yr (`3` pairs) |
|---|---:|---:|---:|---:|---:|
| **`WestEurasia fit_only`** | `11 / 18` ok (max bottleneck `99`, min branch prev `0.081`) | `11 / 17` ok (`86`, `0.093`, best `[-500,0)->[1000,1500)`) | `10 / 15` ok (`76`, `0.105`) | `6 / 11` ok (`43`, `0.186`) | `0 / 3` ok (`3`) |
| **`WestEurasia heldout_all`** | `16 / 18` ok (`290`, `0.028`) | `15 / 17` ok (`216`, `0.037`) | `13 / 15` ok (`138`, `0.058`) | `9 / 11` ok (`92`, `0.087`) | `1 / 3` ok (`17`, `0.471`) |
| **`Global fit_only`** | `14 / 18` ok (`156`, `0.051`) | `13 / 17` ok (`159`, `0.050`) | `11 / 15` ok (`113`, `0.071`) | `7 / 11` ok (`68`, `0.118`) | `0 / 3` ok (`5`) |

Two structural constraints follow directly from the blind census. First, `D = 8,000` years has `0` demographically feasible grid pairs on `WestEurasia fit_only` and `Global fit_only`, and even on `WestEurasia heldout_all` (`1` pair, `17` bottleneck families) would require each branch to exceed `47%` prevalence in every intervening millennium. Second, because mean `< 3%` MAF call rate across `WestEurasia fit_only` ranges from `0.369` (`[1000, 1500)` CE) to `0.657` (`[-6000, -5500)` BCE), requiring `>= 8` effective families per branch in `86` bottleneck families mathematically demands a per-branch carrier prevalence of at least `9.3%` even under perfect recognition—above the `<= 3%` reference MAF ceiling of `Scale 1a` (`0 / 7,223` expected-adequate). That is why `Scale 1b` (Option A, `< 25%` MAF), `Scale 1c` (Option C, `1,000`-year endpoints), and `Scale 2` (`<= 2.5 cM`) are evaluated alongside `Scale 1a`.

## Synthetic calibration across `5,000` fresh-seed trials

All model tolerances, fitting settings, BIC rules, and cross-fold/cross-rotation alignment gates were frozen on a development set (`seed_offset = 10000`) and evaluated on two disjoint fresh-seed benchmarks totaling `5,000` simulations.

### Local and mesoscale benchmark (`3,400` trials, `seed_offset = 500000`)

Every trial simulates `W_start`, intervening, and `W_end` cohorts matched to empirical West Eurasian `fit_only` sample sizes, site counts, call rates, and `LOCO PC1..PC10` drift, rotating `3` contiguous hidden marker blocks and evaluating `M_branch` against all competing models (`M0`, `M1`, `M2`, `M3_recomb`, `M3_reassembly`):

| Specification (`200` fresh seeds each) | Prescreen hits | Nominated (`>= 2` rots × `>= 4/5` folds) | Adequate | All windows positive | Full pass (`allpos + boot`) | Median `weaker_gain_last` |
|---|---:|---:|---:|---:|---:|---:|
| `POS_1a_rare_pi015_M18` (`Scale 1a`, rare `pi = 0.015`) | `23 / 200` | `0 / 200` | `0 / 200` | `0 / 200` | `0 / 200` (`0.0%`) | — |
| `POS_1b_optA_pi08_M21` (`pi = 0.08`, `M = 21`) | `200 / 200` | `11 / 200` | `11 / 200` | `10 / 200` | `7 / 200` (`3.5%`) | `+0.023662` |
| `POS_1b_optA_pi12_M21` (`pi = 0.12`, `M = 21`) | `200 / 200` | `86 / 200` | `86 / 200` | `80 / 200` | `42 / 200` (`21.0%`) | `+0.021490` |
| `POS_1b_optA_pi15_M21` (`pi = 0.15`, `M = 21`) | `200 / 200` | `151 / 200` | `151 / 200` | `147 / 200` | `89 / 200` (`44.5%`) | `+0.027220` |
| **`POS_1b_optA_pi15_M27` (`pi = 0.15`, `M = 27`)** | `200 / 200` | **`197 / 200`** | **`197 / 200`** | **`196 / 200`** | **`160 / 200` (`80.0%`)** | `+0.028980` |
| `POS_1b_optA_D4000_pi16_M24` (`D = 4,000` yr) | `200 / 200` | `111 / 200` | `105 / 200` | `92 / 200` | `49 / 200` (`24.5%`) | `+0.029331` |
| `POS_1c_held1000_pi025_M21` (Option C, `pi = 0.025`) | `200 / 200` | `3 / 200` | `3 / 200` | `3 / 200` | `1 / 200` (`0.5%`) | `+0.025634` |
| `POS_1c_held1000_pi04_M21` (Option C, `pi = 0.04`) | `200 / 200` | `54 / 200` | `54 / 200` | `53 / 200` | `41 / 200` (`20.5%`) | `+0.031015` |
| **`POS_scale2_2p5cm_pi15_M24` (`Scale 2`)** | `200 / 200` | **`194 / 200`** | **`194 / 200`** | **`188 / 200`** | **`127 / 200` (`63.5%`)** | `+0.022106` |
| **`POS_scale3_xchrom_pi15_M24` (pre-grouped `Scale 3`)** | `200 / 200` | **`194 / 200`** | **`194 / 200`** | **`188 / 200`** | **`141 / 200` (`70.5%`)** | `+0.023807` |
| `NULL_recomb_exchange` (flanks decouple in `W_end`) | `200 / 200` | `86 / 200` | `86 / 200` | **`0 / 200`** | **`0 / 200` (`0.0%`)** | `-0.025953` |
| `NULL_stable_core`, `NULL_indep_assembly`, `NULL_ancestry_shift`, `NULL_site_assay_turnover`, `NULL_opposite_copy` (`5 × 200`) | `0–200 / 200` | **`0 / 1,000`** | **`0 / 1,000`** | **`0 / 1,000`** | **`0 / 1,000` (`0.0%`)** | — |

The local benchmark maps the exact operating boundary: at `pi >= 0.15` and `M >= 24–27` (`5,935` `Scale 1b` intervals and `2,849` `Scale 2` spans), adequate recovery exceeds `97%` (`194–197 / 200`) with `63.5–80.0%` full-pass power; at `pi = 0.08`, full-pass power drops to `3.5%`; and at genuinely rare `pi = 0.015`, recovery is `0 / 200`.

### End-to-end Scale 3 blind discovery calibration (`1,600` trials, `seed_offset = 600000`)

Because scoring a pre-supplied cross-chromosome pattern does not test whether genome-wide discovery can assemble it from scratch, we built an end-to-end Scale 3 simulator (`simulate_scale3_end_to_end`) that shuffles each planted multi-chromosome topology (`2, 3, 4, 6,` or `12` chromosomes, including multiple genetically distant `>= 10 cM` loci on the same chromosome) into a noisy `380`-pattern multi-chromosome distractor pool and executes the complete `5`-fold blind `2`-core community discovery, whole-chromosome hiding, cross-fold/cross-rotation alignment, early calibration, and hidden-SNP scoring pipeline from scratch:

| Regime (`200` fresh seeds each, `380` distractors) | Mean comms / `5` folds | Planted in community | Blind aligned recovery | Alignment mode | All windows positive | Full pass (`allpos + boot`) | Median `weaker_gain_last` |
|---|---:|---:|---:|---|---:|---:|---:|
| **`POS_S3_12chr_12loci`** (`4` core, `4` A, `4` B) | `16.4` | `200 / 200` | **`200 / 200`** (`100%`) | `shared_markers` (`200`) | `156 / 200` (`78.0%`) | `110 / 200` (`55.0%`) | `+0.050638` |
| **`POS_S3_3chr_9loci`** (`3` chroms × `3` distant loci) | `16.6` | `200 / 200` | **`200 / 200`** (`100%`) | `shared_markers` (`200`) | `158 / 200` (`79.0%`) | `87 / 200` (`43.5%`) | `+0.037219` |
| **`POS_S3_6chr_6loci`** (`2` core, `2` A, `2` B) | `6.7` | `200 / 200` | **`168 / 200`** (`84.0%`) | `shared_markers` (`168`) | `132 / 200` (`66.0%`) | `90 / 200` (`45.0%`) | `+0.036914` |
| **`POS_S3_4chr_6loci`** (multi-locus on `2` of `4` chroms) | `6.6` | `200 / 200` | **`125 / 200`** (`62.5%`) | `shared_markers` (`125`) | `98 / 200` (`49.0%`) | `57 / 200` (`28.5%`) | `+0.038559` |
| **`POS_S3_2chr_8loci`** (`2` chroms × `4` distant loci) | `6.8` | `200 / 200` | **`155 / 200`** (`77.5%`) | `discovery_carrier_overlap_2chr` (`155`) | `52 / 200` (`26.0%`) | `33 / 200` (`16.5%`) | `+0.013368` |
| **`NULL_S3_stable_core_xchrom`** (`6`-chrom core, no split) | `6.4` | `200 / 200` | **`0 / 200`** | — | **`0 / 200`** | **`0 / 200`** | — |
| **`NULL_S3_ancestry_shift_xchrom`** (`12`-chrom PC1 cline) | `1.8` | `4 / 200` | **`0 / 200`** | — | **`0 / 200`** | **`0 / 200`** | — |
| **`NULL_S3_indep_assort`** (pure noise distractors) | `1.4` | `0 / 200` | **`0 / 200`** | — | **`0 / 200`** | **`0 / 200`** | — |

The end-to-end calibration exposes a structural identifiability property of whole-chromosome hiding: when hiding `c_1` vs. `c_2` in a `>= 3`-chromosome pattern, the two visible marker sets overlap on `S \ {c_1, c_2}` and align directly by shared markers (`shared_markers`); for a `2`-chromosome pattern, the two visible sets are disjoint (`chr1 ∩ chr2 = ∅`), requiring `W_start` discovery-only carrier-posterior alignment (`discovery_carrier_overlap_2chr`), which recovers `155 / 200` planted `2`-chromosome patterns with `0 / 600` false nominations across all three cross-chromosome nulls.

## Full `22`-autosome empirical scan: Scales 1a, 1b, 1c, archived clusters, and Scale 2

Running the complete `22`-autosome scan across all `14` local and mesoscale tiers (`1,061,255` unit-start evaluations) yields `0` splits passing `all_windows_positive + boot_positive` at `D = 1,000`, `2,000`, `4,000`, or `8,000` years:

| Tier | Unit-starts tested | Prescreen hits | Aligned nominations (`unal`) | `D = 500` yr adeq (`cores` / `allpos` / `boot`) | `D = 1,000` yr adeq (`cores` / `allpos` / `boot`) | `D = 2,000` / `4,000` yr adeq (`allpos` / `boot`) |
|---|---:|---:|---:|---|---|---|
| `scale1a_WE_fit_500yr` (`< 3%` MAF, primary) | `93,899` | `331` | `0` (`0`) | `0` | `0` | `0` / `0` |
| `scale1a_WE_held_500yr` (`< 3%` MAF) | `108,345` | `296` | `0` (`0`) | `0` | `0` | `0` / `0` |
| `scale1a_GL_fit_500yr` (`< 3%` MAF) | `101,122` | `779` | `2` (`0`) | `0` | `0` | `0` / `0` |
| `scale1c_optC_WE_fit_1000yr` (`< 3%`, `1,000`-yr) | `93,899` | `375` | `0` (`0`) | `0` | `0` | `0` / `0` |
| `scale1c_optC_WE_held_1000yr` (`< 3%`, `1,000`-yr) | `108,345` | `312` | `0` (`0`) | `0` | `0` | `0` / `0` |
| `scale1c_optC_GL_held_1000yr` (`< 3%`, `1,000`-yr) | `108,345` | `1,092` | `0` (`0`) | `0` | `0` | `0` / `0` |
| `archived_rare_clusters_WE_fit_500yr` (`138` `M >= 6`) | `1,794` | `1,794` | `0` (`0`) | `0` | `0` | `0` / `0` |
| `archived_rare_clusters_WE_held_1000yr` (`138` `M >= 6`) | `2,070` | `2,070` | `0` (`0`) | `0` | `0` | `0` / `0` |
| **`scale1b_optA_WE_fit_500yr`** (`< 25%` MAF) | `100,217` | `34,133` | `76` (`3`) | `25` (`20` / `1` / `0`) | `4` (`3` / `0` / `0`) | `0` / `0` |
| **`scale1b_optA_WE_held_500yr`** (`< 25%` MAF) | `115,635` | `33,195` | `74` (`0`) | `50` (`31` / `5` / **`1`**) | `20` (`14` / `2` / `0`) | `1`, `1` (`0` / `0`) |
| **`scale1b_optA_GL_fit_500yr`** (`< 25%` MAF) | `107,926` | `49,578` | `101` (`2`) | `55` (`36` / `2` / `0`) | `36` (`28` / `1` / `0`) | `4`, `0` (`0` / `0`) |
| **`scale2_2p5cm_WE_fit_500yr`** (`<= 2.5 cM`) | `37,037` | `25,083` | `127` (`1`) | `47` (`36` / `1` / `0`) | `13` (`11` / `0` / `0`) | `1`, `1` (`0` / `0`) |
| **`scale2_2p5cm_WE_held_500yr`** (`<= 2.5 cM`) | `42,735` | `25,242` | `113` (`1`) | `54` (`39` / `2` / `0`) | `31` (`25` / `0` / `0`) | `3`, `1` (`0` / `0`) |
| **`scale2_2p5cm_GL_fit_500yr`** (`<= 2.5 cM`) | `39,886` | `33,295` | `189` (`2`) | `91` (`59` / `1` / `0`) | `68` (`49` / `0` / `0`) | `21`, `3` (`0` / `0`) |

### Unresolved rare tracks and the motivating chromosome `10` cluster

All six `< 3%` MAF tiers (`Scale 1a` and `Scale 1c`, `613,955` unit-starts) and both archived rare-cluster tiers (`138` unmasked `M >= 6` clusters, including `51` with `K = 2` catalog fits) produce `0` adequate comparisons. Direct inspection of the motivating chromosome `10` cluster (`rcl_c0320066f77f841e`, `13` markers, `0.4656 cM`, `catalog_k = 2`) explains why it does not represent a branched core: its two fitted catalog profiles (`pi = 1.94%` and `1.85%`) share **`0` core markers** (`>= 0.80` in both), instead occupying complementary left and right sub-segments (`ext_a = 4`, `ext_b = 1`), and its carrier counts on `WestEurasia fit_only` reach `>= 8` only in `[500, 1000)` CE (`11.7` and `12.9`, dropping to `2.5` and `4.2` in `[-500, 0)` BCE and `5.1` and `6.7` in `[1000, 1500)` CE).

### Scale `2` (`<= 2.5 cM`): persistent cores alongside recombination and partner exchange

Across `Scale 2`, `429` spans nominate aligned two-branch splits in `W_start`, producing `192` adequate `D = 500`, `112` adequate `D = 1,000`, `25` adequate `D = 2,000`, and `5` adequate `D = 4,000` comparisons—yet `0` pass `all_windows_positive` at `D >= 1,000` years (`4` at `D = 500`, all `boot_positive = False`). Competing-model diagnostics explain the drop directly:
- **Cores remain predictive above ancestry (`M1 > M0`)** on `21 / 25` (`WE_fit D = 500`), `8 / 13` (`WE_fit D = 1,000`), `24 / 25` (`WE_held D = 500`), `23 / 25` (`WE_held D = 1,000`), `25 / 25` (`GL_fit D = 500, 1,000`), and `17 / 21` (`GL_fit D = 2,000`) top adequate spans.
- **Recombination (`M3_recomb`) and core-only (`M1`) dominate the end-window comparison:** `M3_recomb` is the tightest competing model on `14 / 25` (`WE_fit D = 500`), `13 / 25` (`WE_held D = 500`), `15 / 25` (`WE_held D = 1,000`), and `13 / 25` (`GL_fit D = 1,000`) top spans. On the matched-sample late-window refit diagnostic (`late_exchange_diag`), refitting hidden partners in `W_end` beats frozen `W_start` branch profiles (`partner_change_favored = True`) in `14 / 25` top `GL_fit` spans at both `D = 500` and `D = 1,000` years. This mirrors the genome-wide cis recombination dissolution asymmetry reported in [HIERARCHICAL.md](HIERARCHICAL.md).

### Lone exploratory `D = 500`-year candidate: `iv_c10_g0_s0_b0055`

Across all `14` local and mesoscale tiers, exactly one comparison passes both `all_windows_positive` and `boot_positive`: `iv_c10_g0_s0_b0055` (`chr10: 49.5–50.4 cM`, `54` `< 25%` MAF transversions, `10` coupled component markers with `2` visible core, `1` visible `ext_a`, and `2` visible `ext_b` markers) in `scale1b_optA_WE_held_500yr` over `D = 500` years (`[-500, 0)` BCE to `[500, 1000)` CE, intervening `[0, 500)` CE):

- **Point and bootstrap gains (`D = 500`, `WE_held`):** Core gain `M1 − M0` is `+0.012765` in `start` (`215` families), `+0.007984` in `[0, 500)` (`285` families), and `+0.017477` in `[500, 1000)` (`741` families; `sum_p = 115.5, 109.8`; `n_eff = 209.9, 169.5`; `55` and `61` sites). Weaker-branch gain over the strongest alternative (`M1` in all three windows) is `+0.004136` (`start`), `+0.002324` (`iv_0`), and **`+0.006836`** (`end`), with `95%` site-cluster bootstrap lower bounds **`+0.001937`** (branch A) and **`+0.004984`** (branch B).
- **Local sensitivity checks (`D = 500`, `WE_held`):** The end-window gain remains positive on boundary-clear dates (`+0.007159`, `n = 516`), leaving out each assay class (`drop_1240k`: `+0.005893`, `drop_Shotgun`: `+0.006216`, `drop_Twist`: `+0.005716`), leaving out each of the `3` largest sites (`+0.006814` to `+0.006926`), and after equalizing countries (`+0.001494`). Observed incompatible `A+B` combinations stay below opposite-copy plus error expectation (`3` observed vs. `4.094` expected, ratio `0.733`), `late_exchange_diag` does not favor partner change, and earlier West Eurasian samples (`n = 1,048` valid families before `500 BCE`) show positive core prediction (`+0.022105`) with `1.00` detection power for both branches at start frequency (`0` further sub-splits inside `38` branch-A and `34` branch-B carriers). Under `20`-draw dating resampling, `12 / 20` draws nominate the split and **`12 / 12` nominated draws remain all-windows-positive** (median `+0.006405`, range `[+0.001676, +0.008741]`), while `0 / 5` matched same-chromosome controls nominate.
- **Why it does not qualify as a `1,000`-year persistent split:**
  1. Extending the same interval to `D = 1,000` years (`[-500, 0)` to `[1000, 1500)` CE on `WE_held`) yields point `weaker_gain_last = +0.003151`, but both `95%` site-bootstrap bounds cross zero (`-0.001563`, `-0.004200`), and `20`-draw dating resampling drops to `6 / 20` positive with median **`-0.000076`**.
  2. On strict `WE_fit_500yr`, `iv_c10_g0_s0_b0055` fails `all_windows_positive` and `boot_positive` at both `D = 500` and `D = 1,000` years (at `D = 1,000`, intervening `[0, 1000)` CE branch B drops to `-0.001016` and end bootstrap bounds are `-0.004981 / -0.009784`; dropping `1240k` flips end gain to `-0.008066`).
  3. Under family-wise error calibration (below), `T = +0.006836` sits at `max_p_adeq = 0.0520` against unconditional recombining-null maxima (`q95 = +0.006898`), `max_p_allpos = 0.0120` against all-windows-positive null maxima, `max_p_full = 0.0010` against full `allpos + boot` null maxima, and `p_emp = 0.301` under conditional end-window stratum shuffling.

## Widened Scale 3 cross-chromosome search and Carpathian direct-marker audit

An initial pilot restricted blind cross-chromosome discovery to `5–12` chromosomes, `1` locus per chromosome, fold-0 proposal, top `20` blind communities, and top `12` hierarchy nodes (`1,745` evaluations, `0` adequate comparisons). To ensure the empirical search matched the underlying question rather than narrow implementation caps, we ran the widened Scale 3 search (`autosomal_branches_scale3.py --mode scale3`, verified byte-identical between `24` and `16` workers):
- **Allowed topologies:** `2–22` distinct chromosomes and multiple genetically distant (`>= 10 cM`) loci on the same chromosome alongside other chromosomes, using exact `2`-core (`min_within_deg = 2`, `z_pair >= 3.5`, `Jaccard = 0.85`, no community cap) discovery independently inside all `5` folds plus **all** `>= 5`-locus nodes across `Track B` and `Track A` in [hierarchical.json](hierarchical.json) and **all** `>= 5`-locus pairwise intersections.
- **Whole-chromosome hiding & ancestry control:** Every distinct participating chromosome `c_hid` is hidden as a unit (concatenating all directly observed polarized hidden-allele draws across its participating loci). Both `excl_all_tested_chroms` (excluding all tested chromosomes from PCA, flagged `ancestry_excl_all_unavailable` when `> 17` chromosomes leave `< 5` outside chromosomes) and `single_chrom_loco` are scored, including matched-population independent assortment (`M3_indep_assort`, `PC1–10` + region + top-`20` catalog country dummies + assay + coverage) among the competing alternatives.

| Scale 3 analysis cell | Start windows | Blind `2`-core comms (`5`-fold sum) | Comms by chrom count (`2–4` / `5–12` / `13–22`; multi-locus) | Hierarchy & intersection tests (`> 17` chroms unavail) | Aligned nominations (`blind` / `hier`) | Adequate `D = 500` (`allpos` / `boot`) | Adequate `D >= 1,000` |
|---|---:|---:|---|---:|---:|---:|---:|
| `scale3_PoolR_WE_fit_500yr` | `13` | `5,637` | `811` / `4,187` / `639` (`4,057` multi-locus) | `1,846` (`481`) | `0` (`0` / `0`) | `0` | `0` |
| `scale3_PoolM_WE_fit_500yr` | `13` | `8,443` | `1,127` / `6,181` / `1,135` (`5,886`) | `1,755` (`442`) | `0` (`0` / `0`) | `0` | `0` |
| `scale3_PoolM_WE_held_500yr` | `15` | `8,115` | `1,040` / `5,940` / `1,135` (`5,614`) | `2,025` (`510`) | `0` (`0` / `0`) | `0` | `0` |
| `scale3_PoolM_GL_fit_500yr` | `14` | `55,657` | `2,876` / `31,412` / `21,369` (`48,355`) | `16,114` (`1,036`) | `3` (`2` / `1`) | `1` (`1` / `0`) | `0` |
| **Total widened Scale 3** | `55` | **`77,852`** | `5,854` / `47,720` / `24,278` (`63,912`) | **`21,740`** (`2,469`) | **`3`** (`2` / `1`) | **`1`** (`1` / **`0`**) | **`0`** |

Removing the narrow caps materially changed what entered evaluation: the lone adequate cross-chromosome split (`blind_sw17_g00`, `Global Pool M`, `D = 500` years `[500, 1000)` to `[1500, 2000)` CE) spans `15` chromosomes and `24` loci with up to `3` distant loci on the same chromosome (`core`: `chr1:sld:vtx_5f8aa2edc1c5800a:s1`, `chr2:lc:vtx_bdd190de565f2465`; `ext_a`: second distant locus `chr2:lc:vtx_c18f34e4440c1849`; `ext_b`: `chr3`, `chr6`, `chr10` local combinations)—a structure excluded outright by both the `<= 12`-chromosome and `1`-per-chromosome caps. Evaluated on directly observed hidden-chromosome alleles, `blind_sw17_g00` beats `M0` (`+0.0367` / `+0.0154`), core-only `M1` (`+0.0022` / `+0.0047`), and matched-population independent assortment (`+0.0371` / `+0.0133`), yet falls to **`+0.000517`** against `M3_recomb` (`95%` site-bootstrap `-0.008854 / -0.008068`, `p_emp = 0.649`) under `excl_all_tested_chroms`, and turns negative (`-0.000239`, `p_emp = 0.781`) under `single_chrom_loco`.

### Dedicated Carpathian `11`-member intersection audit

Intersecting the three `WestEurasia_PoolM_TrackB` combinations enclosing the `6`-chromosome Carpathian core (`hpat_45081b20fea5`: `chr3, 6, 7, 9, 10, 16`) yields an `11`-chromosome intersection (`chr3, 4, 6, 7, 9, 10, 13, 16, 17, 18, 22`, leaving `11` outside chromosomes for `excl_all` PCA), extended by `chr21` (`hpat_18ca330f7eb4`), `chr20` (`hpat_289ae9d20de2`), or `chr8, 12, 14, 15` (`hpat_ceda9937d8db`). Counting multi-chromosome carriers (`>= 3` constituents at `P >= 0.50`) shows strict single-period confinement to `[500, 1000)` CE (`15 / 436` `WE_fit`, `23 / 749` `WE_held`; `0` `WE_fit` carriers in `[-1000, -500)`, `[-500, 0)`, `[0, 500)`, `[1000, 1500)`, and `[1500, 2000)`, and `1 / 56` in `[-2000, -1500)`). Scoring `163,812` directly observed hidden-chromosome marker calls across `697` `WE_fit` families gives strictly negative mean log-likelihood gain in every tested period:

| West Eurasian `fit_only` window | Families | Direct hidden calls | Gain vs. `excl_all11` PCA (`chroms > 0`) | Gain vs. `M3_indep_assort` (`chroms > 0`) | Gain vs. `single_chrom_loco` |
|---|---:|---:|---:|---:|---:|
| `[0, 500)` CE | `99` | `25,714` | `-0.000005` (`4 / 11`) | `-0.000006` (`4 / 11`) | `-0.000004` |
| `[500, 1000)` CE | `436` | `102,896` | `-0.000020` (`4 / 11`) | `-0.000018` (`4 / 11`) | `-0.000024` |
| `[1000, 1500)` CE | `162` | `35,202` | `-0.000013` (`4 / 11`) | `-0.000013` (`3 / 11`) | `-0.000015` |

## Supported exploratory branches vs. conflicting memberships

The diagram below contrasts the lone exploratory `D = 500`-year local split (`iv_c10_g0_s0_b0055`, which retains a shared core across `[-500, 0)` to `[500, 1000)` CE before decaying at `D = 1,000` years) against the two motivating non-branching structures (`rcl_c0320066f77f841e` complementary flanks with zero shared core, and the Carpathian `11`-member `H3` pulse whose peripheral extensions neither persist across millennia nor predict hidden chromosome alleles above background):

```mermaid
flowchart TD
    subgraph Exploratory["Exploratory Local Split (D = 500 yr only, WE_held)"]
        C10["iv_c10_g0_s0_b0055 shared core (chr10: 49.5-50.4 cM, 2 core TVs, earlier gain +0.0221)"]
        C10A["Branch C+A (ext_a col 744707, D500 end gain +0.0068, ci_lo +0.0019)"]
        C10B["Branch C+B (ext_b cols 744728/744731, D500 end gain +0.0097, ci_lo +0.0050)"]
        C10D1["D = 1,000 yr [-500,0) to [1000,1500): ci_lo -0.0016/-0.0042, 20-draw med -0.000076 (fails)"]
        C10 --> C10A
        C10 --> C10B
        C10A -. "loses boot & dating stability at 1,000 yr" .-> C10D1
        C10B -. "loses boot & dating stability at 1,000 yr" .-> C10D1
    end

    subgraph Motivating1["Non-Shared Complementary Flanks (Scale 1a)"]
        RCL["rcl_c0320066f77f841e (chr10, 13 rare TVs, 0.466 cM, K=2)"]
        RCL1["Profile h1 (pi 1.94%, 4 right-flank markers, 0 shared core)"]
        RCL2["Profile h2 (pi 1.85%, 1 left-flank marker, 0 shared core)"]
        RCL -. "disjoint flanks (0 core markers >= 0.80 in both)" .-> RCL1
        RCL -. "peaks only in [500,1000) CE on WE_fit" .-> RCL2
    end

    subgraph Motivating2["Single-Epoch Cross-Chrom Pulse (Scale 3)"]
        K6["Carpathian 6-chrom core hpat_45081b20fea5 (chr3,6,7,9,10,16)"]
        I11["11-chrom intersection (+chr4,13,17,18,22; 15/436 WE_fit in [500,1000), direct gain -0.000020)"]
        E1["hpat_18ca330f7eb4 (+chr21)"]
        E2["hpat_289ae9d20de2 (+chr20)"]
        E3["hpat_ceda9937d8db (+chr8,12,14,15)"]
        K6 --> I11
        I11 -. "single-epoch H3 only" .-> E1
        I11 -. "single-epoch H3 only" .-> E2
        I11 -. "single-epoch H3 only" .-> E3
    end
```

## Post-scan controls and `999`-complete-search simulated-null FWER calibration

### Dating resampling (`20` draws) and matched same-chromosome controls (`60` intervals)

All `12` top/all-windows-positive local and mesoscale candidates (`audits/autosomal_branches_scale3.py --mode followups`, byte-identical `12w` vs. `8w`) were re-evaluated across `20` full-dataset calendar draws from individual dating distributions and paired with `5` matched same-chromosome control intervals (`>= 2 cM` away, matched in genetic span, marker count, mean reference MAF, and call rate):
- **Matched controls:** `0 / 60` (`0%`) nominated across all `12` candidates.
- **Dating resampling stability:** At `D = 500` years, `iv_c10_g0_s0_b0055` (`WE_held`) remained positive in `12 / 12` nominated draws (`median = +0.006405`), `iv_c01_g0_s0_b0093` in `19 / 20` (`+0.003374`), and `iv_c02_g0_s0_b0106` in `20 / 20` (`+0.003662`, `boot = False`). At `D = 1,000` years, `iv_c10_g0_s0_b0055` (`WE_held`) dropped to `6 / 20` positive (`median = -0.000076`), `iv_c01_g0_s0_b0093` (`WE_held`) dropped to `6 / 20` (`median = -0.001698`), and `iv_c05_g0_s0_b0113` (`GL_fit`, `partner_change_favored = True`, `boot = False`) remained positive in `11 / 12` nominated draws (`median = +0.006674`).

### Pre-registered `999`-complete-search simulated-null FWER budget

Because end-window stratum shuffling (`calibrate_empirical_null_999`) conditions on previously nominated splits rather than re-running genome-wide search from scratch, we executed the pre-registered `999`-independent-complete-search simulated-null calibration (`autosomal_branches.py --mode null999`, `5,994` complete searches, `2,967,030` unit-starts across `2` dense `D = 1,000` start dates per search, byte-identical `24w` vs. `16w`):

| Simulated null scenario (`999` complete searches each) | Unit-starts evaluated | Prescreen hits | Nominated (`= adeq`) | `allpos` (`FWER`) | `allpos + boot` (`FWER`) | Adeq max `q95` (`max`) | `allpos` max | Full pass max |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `NULL_ANCESTRY_SHIFT` | `999,000` | `19,827` | `0` | `0` (`0.0000`) | `0` (`0.0000`) | — | — | — |
| `NULL_INDEP_ASSEMBLY` | `999,000` | `45,802` | `0` | `0` (`0.0000`) | `0` (`0.0000`) | — | — | — |
| `NULL_SITE_ASSAY_TURNOVER` | `249,750` | `49,950` | `0` | `0` (`0.0000`) | `0` (`0.0000`) | — | — | — |
| `NULL_STABLE_CORE` | `249,750` | `49,950` | `0` | `0` (`0.0000`) | `0` (`0.0000`) | — | — | — |
| **`NULL_RECOMB_EXCHANGE`** | `219,780` | `19,980` | `19,302` | `1` (`0.0010`) | `0` (`0.0000`) | `+0.006898` (`+0.024331`) | `+0.001593` | — |
| **`NULL_OPPOSITE_COPY`** | `249,750` | `49,950` | `1,728` | `90` in `83 / 999` (`0.0831`) | `1` (`0.0010`) | `+0.006764` (`+0.019875`) | `+0.019549` | `+0.003920` |

Two calibration findings stand out. First, `NULL_OPPOSITE_COPY` (opposite-copy alleles masquerading as two extensions in `W_start`) generates `all_windows_positive` false calls in `83 / 999` (`8.31%`) searches without site-cluster bootstrapping, showing why the site-cluster bootstrap (`1 / 999`, `FWER = 0.0010`) is essential. Second, cross-referencing the top observed empirical gains against the worst-case simulated-null maxima yields:

| Observed empirical candidate | Tier & horizon | `weaker_gain_last` | `boot_positive` | `max p` vs. adeq max | `max p` vs. `allpos` max | `max p` vs. full pass max | Conditional `p_emp` (shuffle) |
|---|---|---:|---|---:|---:|---:|---:|
| `iv_c10_g0_s0_b0055` | `Scale 1b WE_held D = 500` | `+0.006836` | `True` | `0.0520` (`recomb`) | `0.0120` (`opp_copy`) | `0.0010` | `0.301` |
| `s2_c12_w0054_n4` | `Scale 2 WE_held D = 500` | `+0.007259` | `False` | `0.0470` (`recomb`) | `0.0090` (`opp_copy`) | `0.0010` | `0.177` |
| `iv_c01_g0_s0_b0093` | `Scale 1b WE_held D = 1,000` | `+0.005494` | `False` | `0.0980` (`opp_copy`) | `0.0190` (`opp_copy`) | `0.0010` | `0.360` |
| `iv_c10_g0_s0_b0055` | `Scale 1b WE_held D = 1,000` | `+0.003151` | `False` | `0.2010` (`opp_copy`) | `0.0390` (`opp_copy`) | `0.0020` | `0.586` |
| `iv_c10_g0_s0_b0055` | `Scale 1b WE_fit D = 1,000` | `+0.003093` | `False` (`allpos=False`) | `0.2050` (`opp_copy`) | `0.0390` (`opp_copy`) | `0.0020` | `0.070` |
| `blind_sw17_g00` | `Scale 3 GL_fit D = 500` | `+0.000517` | `False` | `0.3780` (`opp_copy`) | `0.0750` (`opp_copy`) | `0.0020` | `0.649` |

## Limits and interpretation

- **Rare-branch power limit:** The `< 3%` MAF results (`Scale 1a` and `Scale 1c`) leave genuinely rare persistent autosomal branches unresolved rather than absent; detecting `1–2%` branch frequencies across `1,000` years with `>= 8` effective families per branch in every window requires roughly `4–6×` denser dated ancient coverage per `500`-year window than the current public catalog provides.
- **Operating boundary of powered negative findings:** Where the study is powered (`Scale 1b` intermediate-MAF local intervals at `pi >= 0.12–0.15`, `Scale 2` `<= 2.5 cM` spans, and widened `Scale 3` `2–22`-chromosome patterns at `pi >= 0.15`), the absence of qualifying `1,000`-year splits—combined with widespread positive core prediction (`M1 > M0`) and frequent `M3_recomb` / late-partner-exchange dominance—weighs against widespread, high-prevalence (`>= 12–15%`) long-lived autosomal branch trees outside masked structural inversions (`chr6` MHC, `chr8p23`).
- **Statistical classification vs. physical transmission:** Any predictive gain on withheld markers—including the exploratory `D = 500`-year signal at `iv_c10_g0_s0_b0055`—reflects a statistical classification of local allele co-occurrence across pseudohaploid ancient calls; inferring uniparental-like physical transmission or selection requires phased diploid high-coverage ancient genomes outside the scope of this catalog audit.

## Verification and reproduction

### Frozen input pins

| Input | SHA-256 digest |
|---|---|
| `atlas-catalog` `store/manifest.json` | `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` |
| Genetic Networks collection (`releases/$COLLECTION`) | `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` |
| Packed 45-panel bundle (`merge_manifest.tsv`) | `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33` |
| `panel.npz` | `f5c8f489ee9fa5c58b0970fbf0a49df093371b66f1750d52e92f1b3e5c70d98a` |
| `panel.tsv` | `2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302` |
| `markers.snp` | `8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0` |
| [biographies.json](biographies.json) | `e047ea7d69f3f4c062f26f483cb6ae1d0d4fcb5c3e25474b6078aace79003ff7` |
| [hierarchical.json](hierarchical.json) | `c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168` |
| Canonical archive [autosomal_branches.json](autosomal_branches.json) | `4e4be454b0498601d7db13366705c2688d16aea5367c3cb01d2b95ecc6b7d180` |

### Byte-identical stage verification

Every computational stage ran under pinned single-threaded BLAS (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1`), `Python 3.13.18`, `NumPy 2.5.5`, `pattern_atlas 0.1.0`, and Discovery toolkit `cf2993e9` (`genetic_network 0.8.5`, `genetic_kinship 0.2.5`, `adaptive_kinship 0.4.1`), verified byte-identical (`cmp`) across two distinct worker counts:

| Stage | Worker pairs verified (`cmp`) | Output bytes | Canonical SHA-256 |
|---|---|---:|---|
| Stage 1: Blind census | `12w` vs. `8w` | `235,409` | `ad7589d1f6f3ab67f694c0cdf294c05c9bf8d101358ace6d831dd1fb900df35f` |
| Stage 2a: Local/mesoscale synthetic (`3,400` trials) | `24w` vs. `16w` | `5,685` | `cbd037fc322e1c791dfb857b66ff1fc15ecc731f3ca0fbe3cf61ee8d344d2277` |
| Stage 2b: Scale 3 end-to-end synthetic (`1,600` trials) | `24w` vs. `16w` | `4,689` | `972a4de1a58ba11202677fce00f4c29d7a6773b47b66792e03077bb258242bfa` |
| Stage 3: Full `22`-autosome scan (`14` tiers) | `24w` vs. `16w` | `924,233` | `5fd645a79aad30a6ef2d4800338e25c23e344dc0fcdba1ba548ea32852ae16dd` |
| Stage 4: Widened Scale 3 (`2–22` chroms) + Carpathian direct | `24w` vs. `16w` | `16,576` | `84344f4b784088fb703374cc5ff26a32a07e7e387f1e132680ec06a56a0ff5b8` |
| Stage 5: Post-scan `20`-draw dating & `60` controls | `12w` vs. `8w` | `18,553` | `4ade83cc6b3664e50ef025dcfd60722a7cc94a5db7f4db128c8e2bae1b37f158` |
| Stage 6: `999`-complete-search simulated-null FWER | `24w` vs. `16w` | `103,519` | `788017cf0e889b6354567230285e97299e06b356f8a222369c81dab960a839de` |

### Reproduction commands

Set `REGISTRY`, `STORE`, `COLLECTION`, `PANEL`, and `OUT` as described in [OPERATIONS.md](../OPERATIONS.md#replaying-catalog-studies), then run each stage and assemble the canonical bundle:

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)

nice -n 15 python3 -B -W error audits/autosomal_branches.py --mode census \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --biographies-json audits/biographies.json --hierarchical-json audits/hierarchical.json \
  --workers 12 --out "$OUT/census.json"
nice -n 15 python3 -B -W error audits/autosomal_branches.py --mode synth_benchmark \
  --workers 24 --out "$OUT/synth.json"
nice -n 15 python3 -B -W error audits/autosomal_branches_scale3.py --mode scale3_synth \
  --n-sims 200 --seed-offset 600000 --n-distractors 380 --workers 24 --out "$OUT/scale3-synth.json"
nice -n 15 python3 -B -W error audits/autosomal_branches_scan.py \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --biographies-json audits/biographies.json --hierarchical-json audits/hierarchical.json \
  --workers 24 --out "$OUT/scan.json"
nice -n 15 python3 -B -W error audits/autosomal_branches_scale3.py --mode scale3 \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --biographies-json audits/biographies.json --hierarchical-json audits/hierarchical.json \
  --workers 24 --out "$OUT/scale3-widened.json"
nice -n 15 python3 -B -W error audits/autosomal_branches_scale3.py --mode followups \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --scan-json "$OUT/scan.json" --workers 12 --out "$OUT/followups.json"
nice -n 15 python3 -B -W error audits/autosomal_branches.py --mode null999 \
  --n-searches 999 --n-loci-core 25 --n-loci-recomb 10 --n-loci-bg 100 --n-loci-fast 500 \
  --workers 24 --out "$OUT/null999.json"
python3 -B -W error audits/autosomal_branches.py --mode bundle \
  --census-json "$OUT/census.json" --synth-json "$OUT/synth.json" \
  --scale3-synth-json "$OUT/scale3-synth.json" --scan-json "$OUT/scan.json" \
  --scale3-widened-json "$OUT/scale3-widened.json" --followups-json "$OUT/followups.json" \
  --null999-json "$OUT/null999.json" --out "$OUT/autosomal_branches.json"
cmp audits/autosomal_branches.json "$OUT/autosomal_branches.json"
```
