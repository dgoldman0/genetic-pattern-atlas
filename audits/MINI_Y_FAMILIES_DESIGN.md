# Geography-free discovery of autosomal lineage cores and branched families

Discovering compact autosomal lineage patterns solely through symmetric all-marker prediction favors unchanged founder cores while discarding lineages that accumulated younger mutations, split into surviving sub-branches, or partially recombined on a flank. Empirical triage of the earlier genome-wide survey shows that several harsher upstream filters also choked out real physical haplotypes well before branching entered the test: a narrow allele-frequency ceiling, a minor-allele-only encoding, a small fixed holdout facing an unfiltered multiple-testing penalty, and a greedy selector that overwrites rival patterns sharing a marker. Retiring regional admission filters while keeping cross-site replication and ancestry conditioning removes geographic bias without letting single-cemetery or population-structure artifacts pass. Combining a wider frequency window, mixed allele polarities, a balanced family-isolated evaluation split, discrete attainability-filtered error control, and separate tiers for intact cores versus asymmetric subclades and multi-branch families opens discovery to both intact and evolving autosomal lineages.

---

## 1. Empirical triage motivating this design

Before specifying any new thresholds, we audited all `157,974` real candidates (`143,557` unflagged, `14,417` structurally flagged) and `77,485` shuffled controls (`69,506` unflagged) in the archived survey ledgers (`manifest SHA-256` `cd1452c8d8ee4a642397ec66f9266dadbddac9768e7181c57f5142b6c1e65e3f`), joined read-only against the `101` independent ancient diploid/read-archive records (`ce98b23347eddff61595aebd1727c27612c1b2ea314ebb7d739cb04657f52dd2`) and the `1,399` phased 1000 Genomes donors. That triage separates five concrete failure modes from speculative bottlenecks:

| Empirical slice in the frozen survey | Definitions | Merged intervals | Modern-phased | Ancient diploid / trio single-copy | Shuffled arm |
|---|---:|---:|---:|---:|---:|
| Clear nominated (`flag == ""`) | `143,557` | — | `2,183` | `3,545` (`2.5%`) | `69,506` |
| Admitted ancient reciprocal cores (`full_p` Holm `<= 0.01` over `157,974`) | `47` | `35` | `21` | `10` (`21.3%`) | `0` |
| Tarone exact discrete FWER (`alpha = 0.01`, marginal-only primary floor filter) | `169` | `100` | `52` | `37` (`21.9%`) | `0` |
| All `m` positions sufficient & `max_p <= 10⁻⁴` | `544` | `222` | `139` | `113` (`20.8%`) | `0` |
| All `m` positions sufficient & `max_p == max_floor` (perfect concordance at weakest cut) | `1,013` | `417` | `157` | `178` (`17.6%`) | `0` |
| Designated target passed (`target == True`), rejected by all-marker gate | `435` | `133` | `49` | `67` (`15.4%`) | `0` |
| Validated modern physical haplotypes (`phase == True`), rejected by ancient test | `2,162` | `857` | `2,162` | `266` (`12.3%`) | `0` ancient |
| Validated modern-branch cores (`33` clear cores with replicated modern splits) | `33` | `12` | `33` | `8` (`24.2%`) | `0` ancient |
| Structurally flagged cores passing all-marker ancient test (`16/16` `low_recombination`) | `16` | `7` | `13` | `8` (`50.0%`) | `0` |

Five quantitative findings govern every design decision below:

1. **Unfiltered Holm dilution and the `587`-person evaluation bottleneck choked out the largest share of real patterns.** Of `143,557` clear candidates, `141,964` (`98.9%`) had a primary-target attainable floor strictly worse than `0.01 / 157,974 = 6.33 × 10⁻⁸`—mathematically unable to pass even with perfect concordance—yet all `157,974` diluted the Holm threshold. Applying Tarone's exact discrete FWER (filtering strictly on marginal-only attainable floors before inspecting target overlap) reduces the testable denominator from `157,974` to `3,412` and raises all-marker admissions from `47` to `169` (`35` to `100` intervals) with `0` shuffled passes and a higher independent ancient diploid single-copy rate (`37/169 = 21.9%` vs. `10/47 = 21.3%`). Meanwhile, `1,682 / 2,162` rejected modern-phased haplotypes had `>= 10` strict ancient discovery carriers (`1,185` had `>= 20`), yet `951` received `< 3` evaluation hits inside the `587`-representative holdout.
2. **All `33 / 33` modern-branch-bearing cores were rejected, despite having the highest non-structural ancient diploid single-copy rate (`8 / 33 = 24.2%`).** Rejected modern-phased cores with `>= 10` ancient discovery carriers were roughly twice as wide (`median 49.9 kb` vs. `23.4 kb`), showed wider internal allele-frequency spread (`median max/min MAF ratio 1.72` vs. `1.27`), and skewed below `3%` MAF (`21 / 33` modern-branch cores had every allele `< 3%`, `28 / 33` had `>= 20` discovery carriers, and `18 / 33` fell below `3` hits in `587` evaluation people).
3. **Asymmetric nested subclades, low-coverage markers, and outer flanks appear directly among the `435` target-only rejections.** Of those `435` candidates, `290` satisfied `hits >= 3`, `sites >= 2`, and `gain > 0` at every marker (`231 / 290` had `max_floor > 6.33 × 10⁻⁸`), while `145` failed `hits < 3` on another marker (`68` had `target_minor < 3`, `36` had `measured < 250`, and `41` had weak or asymmetric hits despite `target_minor >= 3` and `measured >= 250`). Across all `435`, `70` showed a younger-subclade signature at their weakest marker (`hits / target_minor >= 0.50` while `hits / exposed < 0.30`), `133` had a much rarer weakest allele (`< 0.7×` median MAF), `153` had a low-coverage weakest marker (`< 0.7×` median `measured`), and `95` already cleared `6.33 × 10⁻⁸` on `m - 1` of `m` markers. Among `m >= 4` target-only rejections (`309`), the weakest marker fell at an outer endpoint `144` times versus `119.4` expected by uniform position, consistent with partial outer-flank recombination.
4. **The `< 5%` global reference MAF cap and minor-allele-only coding exclude both higher-frequency haplotypes and microhaplotypes.** Raising the ceiling from `< 3%` to `< 5%` produced `46 / 46` new cores in [MINI_Y_SURVEY.md](MINI_Y_SURVEY.md), and lifting MAF to `0.5%–50%` in [ARCHAIC.md](ARCHAIC.md) recovered `43` replicating `m >= 3` archaic haplotypes at `MAF >= 5%` (`13` novel vs. `atlas-catalog`). Equally important, [AUTOSOMAL_BRANCHES.md](AUTOSOMAL_BRANCHES.md) found that ancient two-branch tracking is underpowered below `3%` MAF (`0 / 7,223` expected-adequate intervals) and becomes well powered at `< 25%` MAF (`6,641 / 7,709` expected-adequate; `197 / 200` synthetic recovery at `π = 0.15`).
5. **All `16 / 16` structurally flagged passing cores belonged to `low_recombination` coldspots (`0` centromere, `0` chromosome `17` inversion), spanning `7` intervals with `8 / 16` (`50.0%`) ancient diploid single-copy support and `13 / 16` modern-phased linkage.** Low-recombination coldspots should remain separated from neutral-rate lineage interpretation, yet retained in an explicit coldspot tier rather than silently discarded.

---

## 2. Formal policy on geography and public inputs

### Geography-free admission policy

Regional labels, peak-region enrichment, and single-region confinement play **no role** in candidate nomination, model fitting, ranking, error-budget allocation, or admission. Regional Tier-1 classifications from earlier studies ([MINI_Y_DESIGN.md](MINI_Y_DESIGN.md)) remain archived comparative labels rather than discovery gates. Two non-geographic safeguards remain mandatory:

* **Multi-site replication (`sites >= 2`):** Every admitted core or branch must draw held-out carrier hits from at least two distinct archaeological sites so a single cemetery, close-kin cluster, or sequencing batch cannot manufacture a pattern.
* **Genome-wide ancestry and technical conditioning:** Every conditional test and continuous null baseline `M0` conditions on assay class, sample coverage, and leave-one-chromosome-out principal components (`LOCO PC1..PC10`) fitted strictly on the separate `reference` cohort.

### Verified read-only inputs

All calculations run strictly read-only against pinned public archives without modifying `atlas-catalog`, `genetic-networks`, or `genetic-network-discovery`:

* **Genotype bundle and release:** Pinned 45-panel Tàrrega-inclusive bundle (`merge_manifest.tsv` `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`, `markers.snp` grid `8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0`) and Genetic Networks collection `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` (plus catalog store `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` for read-only overlap accounting and the frozen-catalog comparison track).
* **Structural masks and flags:** Mask `chr6:25–35 Mb` (MHC) and `chr8:7–13 Mb` (`8p23`) at marker loading as in [markers.py](../pattern_atlas/models/markers.py). Flag centromeric buffers (`±3 Mb` around Study 73 centromere gaps) and the `chr17:43.5–45.0 Mb` inversion as excluded structural artifacts; flag `< 0.20 cM/Mb` over `>= 50 kb` separately as `low_recombination` (assigned to the Coldspot Tier rather than mixed into the neutral-rate clear family).
* **Marker eligibility:** Autosomal transversions (`A/C`, `A/T`, `C/G`, `G/T`) passing `reference_markers()` in [chromosomes.py](../pattern_atlas/research/chromosomes.py) with distinct GRCh37 base-pair coordinates and `MAF < 0.25` in the `2,069`-person `reference` panel (`~155,772` markers across `22` autosomes). Keep transitions out of primary discovery to guard against ancient C→T / G→A deamination; reserve transitions strictly for downstream UDG-full and diploid branch annotations.
* **Orthogonal read-only annotation layers:** Checksummed 1000 Genomes Phase 3 donors (`1,399` trio-screened donors via [phase3.py](../pattern_atlas/adapters/phase3.py)), the `101` ancient diploid/read-archive records and Karasuk-3 trio ([MINI_Y_DIPLOID_DESIGN.md](MINI_Y_DIPLOID_DESIGN.md)), and the Tier 1+2 archaic/EPO ancestral polarization layer ([ARCHAIC_DESIGN.md](ARCHAIC_DESIGN.md)). None of these layers may enter discovery, ranking, or ancient admission.

---

## 3. Sampling split and leakage-free evaluation power

To eliminate the `587`-representative evaluation choke without cross-fold leakage or double-counting relatives, we separate **de novo catalog-free discovery** from any revisit of frozen `atlas-catalog` definitions:

1. **Connected-component deduplication:** Build conservative connected family components from all measured IBD links, registered pedigree arms, nuclear families, and reviewed/disputed relationships (`related_components()` in [core_inputs.py](../pattern_atlas/research/core_inputs.py)), keeping one deterministic representative per component (smallest `master_id`).
2. **Untouched `reference` cohort (`2,069` people):** Supplies `LOCO PC1..PC10`, marker eligibility, and reference allele frequencies `p_ref` strictly read-only. Every component touching `reference` is excluded from both discovery and evaluation.
3. **Balanced `50 / 50` component-and-site-isolated de novo split (`~4,293` discovery / `~4,293` evaluation components):** Partition the `8,586` non-reference connected family components (`7,999` catalog + `587` disjoint `fit_only`) into two disjoint halves **A** and **B** grouped by site clusters (no archaeological site straddles A and B, and no connected family component straddles A and B), greedily balanced on total component count, assay mix, and five-period date distribution using a fixed deterministic seed (`deterministic_seed("mini-y-families-split")`).
   * **Primary confirmatory direction (`A → B`):** All candidate discovery, allele-polarity selection, two-copy EM fitting (`K = 1` and `K = 2`), and calibration run strictly on half **A** (`~4,293` components). Exact out-of-sample testing runs strictly on half **B** (`~4,293` components—`7.3×` larger than `587`), guaranteeing exact conditional exchangeability within strata and zero cross-fold dependence.
   * **Symmetric replication direction (`B → A`):** Repeat the entire pipeline with roles swapped (`B` discovers, `A` evaluates). Report `A → B` (primary), `B → A` (symmetric check), and **two-way replicated** definitions passing both directions independently. When combining discoveries across both directions into the final queryable supplement, split the primary family-wise error budget evenly (`alpha / 2` per direction) so global FWER remains strictly bounded by `alpha` across both directions combined.
4. **Frozen-catalog comparison track (strictly isolated):** Any candidate inherited directly from frozen `atlas-catalog` (`rare_pair`, `short_ld`, Study 73, Study 87) without de novo rediscovery inside the training half is scored strictly on the `587` `fit_only` components disjoint from `catalog` so no `catalog`-fitted vertex leaks into its own test.
5. **Within-component close-kin sensitivity track (secondary only):** Primary evaluation uses exactly one representative per connected family component. As a labeled secondary check on evaluation components containing `>= 2` individuals, evaluate copy-gated Mendelian pooling ([KIN_REPAIR.md](KIN_REPAIR.md)) while keeping the component as a single statistical unit (`1` test observation per component) to measure how much pseudohaploid missingness still depresses carrier detection.

*Provenance note:* Because the full public collection has been inspected in prior studies, this split protects the new de novo fits and thresholds against in-sample overfitting within the study; independent modern phased copies, external ancient diploid records outside Atlas components, and the matched-stratum shuffled replay provide separate evidential checks.

---

## 4. Candidate discovery across intact cores, microhaplotypes, and branched families

Discovery runs strictly on the training half (`~4,293` components) with zero access to evaluation genotypes, modern phase, or geographic labels, combining four bounded, non-evicting search routes:

### Route 1 — Compact mixed-polarity microhaplotypes and cores (`<= 0.25 cM`, `MAF < 25%`)

Captures tight founder cores (`median 27 kb` in the prior survey) across rare and intermediate allele frequencies, including Kidd-style mixed-polarity allele combinations (`1-0-1`, `0-1-1`, etc.) whose *joint* haplotype frequency is low even when individual markers sit at `5%–25%` MAF:

* For every eligible marker pair `(a, b)` within `0.25 cM` on the same masked arm, compute the signed `2 × 2` excess and exact hypergeometric variance from a single matrix pass: `X(1, 1) = X(0, 0) = O_{11} - E_{11}`, `X(1, 0) = X(0, 1) = -(O_{11} - E_{11})`, and `V(a, b) = n_{1a} n_{0a} n_{1b} n_{0b} / (N_{ab}² (N_{ab} - 1))` (identical across all four allele-state cells, avoiding denominator inflation for major `0` alleles).
* For every triple `(a, b, c)` within `0.25 cM` and valid state tuple `(s_a, s_b, s_c) ∈ {0, 1}³` carrying at least two minor alleles (`sum(s) >= 2`, or `sum(s) == 1` only if that minor allele has `MAF < 5%`) and independence product expectation `<= 0.10`, compute the weakest-member collective score `min_u (sum_{v != u} X_uv(s_u, s_v)) / sqrt(1 + sum_{v != u} V_uv)` (plus a 3-way conditional enrichment check on the `0`-allele inside strongly linked minor-minor pairs for mixed `sum(s) == 2` triples) and retain candidates with weakest score `>= 2.0` and total pair excess `>= 6.0`.
* **Eliminate single-winner eviction without common-LD bloat:** For each focal marker `a`, keep the **top `k = 3` non-redundant triples** per span class (`<= 0.05 cM`, `<= 0.25 cM`) when all three alleles have `MAF < 10%`, and **top `k = 2`** when any allele sits in the `10%–25%` band, requiring any additional saved triple on focal marker `a` to differ in at least one non-focal marker and carry either distinct polarity or non-redundant excess.
* Expand qualifying triples greedily up to `m = 8` markers within `±0.25 cM` when all alleles have `MAF < 10%`, and up to **`m = 5`** when any allele sits in `10%–25%`, retaining every intermediate size `3..m` (`4..m-1` sub-cores included) so a single weak outer flank or low-coverage marker cannot veto a valid inner core.

### Route 2 — Wider rare and moderate collective cores (`<= 1.0 cM`, `MAF < 10%`)

Preserves sensitivity to wider low-frequency haplotypes spanning `0.25–1.0 cM` (including `MAF 5%–10%` archaic and regional-dispersal tracts missed at `< 5%`):

* Restrict to markers with `MAF < 10%` (minor-allele coding `1`) within `1.0 cM`.
* Score triples and `4–8`-marker focal neighborhoods (`±0.5 cM`) using the same collective score (`>= 2.0`, total excess `>= 6.0` for triples and `>= 12.0` for `m >= 4`), again keeping **top `k = 3` non-redundant triples per focal marker** and retaining all nested `3..m-1` sub-cores along each greedy chain.

### Route 3 — Direct multi-branch family discovery (`K = 1` vs. `K = 2` two-copy EM)

Directly discovers branched haplotype families during discovery rather than only testing trees downstream, reusing `prescreen_visible_components()` ([markers.py](../pattern_atlas/models/markers.py)) and `_fit_k2_two_inits()` / `fit_two_copy_em()` ([branch_models.py](../pattern_atlas/models/branch_models.py), [recognition.py](../pattern_atlas/models/recognition.py)):

* Tile each chromosome on a dual overlapping `0.9 cM` grid (`offset 0.45 cM`, never crossing structural masks) over eligible `< 25%` MAF transversions.
* On training-half genotypes alone, build positive-excess LD-coupled marker components (`m >= 4` markers, pairwise `z >= 3.0`, `>= 4` joint minor observations).
* Fit both **`K = 1`** (background + single core template) and **`K = 2`** (background + two competing templates `h_1, h_2`) two-copy EM models on each component.
* Nominate a **branched family candidate** whenever `K = 2` improves training likelihood over `K = 1` (`2 ΔLL >= max(16.0, 2(m + 1) + 6.0)` and carrier-scaled `ΔBIC_eff = 2 ΔLL - (m + 1) log(max(20, mass_a + mass_b)) >= 2.0`), both states have estimated training carrier mass `>= 6.0`, and the fitted allele profiles partition markers into:
  * **Shared core `C`:** `m_c >= 2` markers where `h_1[j] >= 0.75` and `h_2[j] >= 0.75` (or both `<= 0.25` for a shared major allele in mixed polarity)—explicitly rescuing **`2`-marker ancestral cores `AB` anchored by two surviving branches**;
  * **Branch A (`ext_A`):** `>= 1` marker where `h_1[j] >= 0.75` and `h_2[j] <= 0.25`;
  * **Branch B (`ext_B`):** `>= 1` marker where `h_2[j] >= 0.75` and `h_1[j] <= 0.25`.
* Also record nested `K = 2` fits where one state carries core `C` (`m_c >= 3`) and the second state carries `C + D` (`>= 1` private derived marker, `ext_B = ∅`) as direct nominations into Tier 2A below.

### Route 4 — Asymmetric extension search around cores and rare/moderate templates

Replaces the failed `[3, 5, 3]` homozygote-gated block search ([mini_y_blocks.py](mini_y_blocks.py)) and single-best pair extension:

* Around every qualifying discovery core `C` (`m >= 2`, including isolated `2`-marker LD pairs with `>= 8` training carriers), scan every eligible transversion within `±0.5 cM` (`±1.0 cM` if `MAF < 5%`) and nominate up to the top `3` positive-excess alleles on each flank and inside `C` using an **asymmetric containment score**: high reverse enrichment `P(C | D = 1)` alongside positive forward excess `P(D = 1 | C) > P(D = 1)`.
* For `short_ld` templates (strictly refitted on the training half alone so no `atlas-catalog` leakage occurs), drop the `>= 3` homozygote gate and require only `>= 10` confident training carriers (`dosage 1 or 2` posterior `>= 0.80`) and `>= 10` non-carriers (`dosage 0`), nominating individual flanking alleles (`1` target per test, not requiring `3–6` flanking alleles to pass simultaneously).

---

## 5. Evaluation models, statistical tests, and error budget

### Continuous two-copy scoring and matched-stratum null models

Replace the brittle `seen & (post >= 0.10)` binary cliff in [linked_cores.py](../pattern_atlas/models/linked_cores.py) with continuous two-copy probabilistic prediction paired with exact discrete stratified tests:

* **Two-copy predictor (`M_pat`):** Fit the `K = 1` (or `K = 2`) two-copy EM model on training-half visible markers `V` alone (`fit_two_copy_em`), then compute exact out-of-sample held-out target allele probabilities `p_hat_j = two_copy_hidden_probs(...)` ([recognition.py](../pattern_atlas/models/recognition.py)) for every evaluation representative with at least one observed visible marker and observed target `j`. Partial-mismatch carriers (`seen` with lower posterior) remain in the evaluation set rather than being dropped.
* **Ancestry and technical baseline (`M0`):** Ridge logistic model (`fit_logistic_ridge_prior`, [baselines.py](../pattern_atlas/models/baselines.py)) fitted strictly on the training half using `LOCO PC1..PC10`, assay indicators, and sample coverage, evaluated on the exact same held-out observations.
* **Best visible single-marker baseline (`M_single`):** Single visible marker `v* ∈ V` chosen strictly on training-half held-out log-likelihood gain over `M0`, evaluated on common observations to report multi-marker lift `ΔLL_over_single` (always reported, including losses).
* **Stratified conditional exact test and Tarone discrete FWER:** Within evaluation strata (`build_pc_strata` on `LOCO PC1..PC4`, assay, coverage, target stratum size `16`), compute both:
  1. Continuous held-out log-likelihood gain `ΔLL_j = sum_i [ll(M_pat) - ll(M0)]` and its site-cluster bootstrap `95%` lower bound (`1,000` site-level resamples, guarding against single-site clustering), and
  2. Exact stratified conditional enrichment tail `p_j` and marginal-only attainable floor `floor_j` (using top-posterior carrier indicator calibrated strictly on training data, e.g., training-chosen threshold maximizing Youden/F1 on training or continuous rank-sum permutation within strata).
* **Tarone exact discrete FWER pre-filter (zero target peeking):** Within each test family and structural class, compute each candidate's attainable floor strictly from stratum margins (never inspecting observed hits): for Tier 1 reciprocal cores, use `max_j floor_j` across all `m` marker cuts; for single-target tests, use that target's `floor`. Exclude structurally flagged candidates (`centromere`, `inversion`, `low_recombination`) from the clear family before counting. Apply Tarone's discrete Holm procedure (`k* = min { k : #{floor_i <= alpha / k} <= k }`, then Holm adjustment across the `<= k*` testable candidates only). By Tarone (1990), FWER across the entire family remains strictly bounded by `alpha` under conditional within-stratum exchangeability without wasting budget on mathematically untestable marginals.

### Three-tier admission taxonomy and family-wise error budget (`FWER <= 0.05`)

Allocate `alpha = 0.05` across five disjoint test families (halved per direction when combining `A → B` and `B → A`):

| Tier / Family | Allocated `alpha` | Biological target | Required out-of-sample ancient evidence |
|---|---:|---|---|
| **Tier 1 — Reciprocal Core** (`clear`) | `0.020` | Intact multi-marker founder core (`m >= 3`, arbitrary polarity `s ∈ {0,1}^m`, joint `pi_hat <= 0.15`) | Every marker `j ∈ 1..m` passes: `hits_j >= 3`, `sites_j >= 2`, `ΔLL_j > 0` over `M0`, positive pooled multi-marker lift over the best visible single marker (`ΔLL_over_single > 0`), positive site-cluster bootstrap lower bound on pooled `ΔLL`, and `max_j p_j` clears Tarone-Holm at `alpha`. No early exit on `key[-1]`; if `m >= 4` fails on one marker while an `m - 1` subset passes, admit the `m - 1` core cleanly and pass the `m`-th marker to Tier 2A. |
| **Tier 2A — Nested Subclade / Asymmetric Extension** (`clear`) | `0.010` | Younger derived mutation `D` on an older core `C`, or partially recombined flank `D` outside `C` | Core `C` passes Tier 1 (or `m_c = 2` pair passes mutual `A ↔ B` prediction at `p <= 10⁻⁴` with `>= 2` sites). **Reverse (`D → C`):** carrying `D` predicts core `C` with `ΔLL > 0` over `M0`, Tarone-Holm pass at `alpha`, heterozygote-corrected chromosome-level containment `q_hat(C | D = s_D) = mean_c clip((2 P_hat(X_c = s_c | D = s_D) - p_m0_c) / (1 - 2ε), 0, 1) >= 0.50`, and posterior lift `>= 3×` marginal `E_hat[P(C | X_C)]`. **Forward (`C → D`):** `hits >= 3` across `sites >= 2` and `ΔLL(C → D) > 0` over `M0` (no symmetric `max_p` bar required). Tag `interior_nested` vs. `flanking_extension` by physical position relative to `C`. |
| **Tier 2B — Multi-Branch Family (`K = 2`)** (`clear`) | `0.010` | Shared ancestral core `C` (`m_c >= 2`, including `2`-marker cores) split into two surviving branches `C+A` and `C+B` | Out-of-sample evaluation beats every rival model: (1) core beats ancestry (`M1 > M0`, site-bootstrap `ci_lo > 0`), (2) joint-training two-branch model `M_branch` beats shared-core `M1` when hiding each extension marker in turn (`weaker_gain_m1 > 0`, `weaker_gain_m0 > 0`, and pooled branch-lift site-bootstrap `ci_lo > 0`), (3) **both** branches A and B individually achieve `>= 3` held-out carrier hits across `>= 2` sites with `max(p_cont_A, p_cont_B)` clearing Tarone-Holm at `alpha`, and (4) observed `A + B` co-occurrence stays consistent with opposite-copy heterozygote + error expectation (`ratio <= 1.5`, supporting two competing branches rather than one `C+A+B` haplotype). |
| **Coldspot Tier (`low_recombination`)** | `0.005` | Cores or families inside `< 0.20 cM/Mb` coldspots (`>= 50 kb`), excluding centromeres and `chr17q21.31` | Same statistical rules as Tier 1 / Tier 2 under its own Tarone-Holm budget, labeled explicitly as `low_recombination` so neutral-rate and coldspot longevity remain visually and programmatically distinct. |
| **Independent Modern Phase & Branch Annotation** | `0.005` | Independent same-copy recurrence and modern split replication in `1,399` Phase 3 donors | Tested across all admitted ancient tiers (never required for admission; ancient-only and unaligned cores remain explicitly open). Separate reporting of ancient diploid/trio single-copy bounds, archaic/EPO origin (`archaic_derived`, `ancestral_ils`, `modern_derived`), and UDG-only transition branch tests. |

---

## 6. Pre-scoring controls, pilot scaling, and stopping rules

No empirical genome-wide scoring runs until all four pre-registered gates pass:

1. **Synthetic planted-truth suite (under `-W error`):** Simulate `200` trials each (matched to real missingness, site clustering, `LOCO PC` drift, and `4,293 / 4,293` split sizes) across seven scenarios:
   * `POS_rare_core` (`m = 3`, `MAF = 1.5%`, `π = 0.015`): tests power recovery at `< 3%` MAF where the prior `587`-rep survey scored `0 / 47,851`.
   * `POS_microhap_mixed` (`m = 3`, `MAF = 12%–20%`, mixed polarity `1-0-1`, joint `π = 0.04`): tests Route 1 discovery beyond minor-allele-only coding.
   * `POS_nested_subclade` (`ABC` core at `π = 0.04` + derived `D` on `30%` of `ABC` copies): tests Tier 2A recovery where symmetric `max_p` rejects `ABCD`.
   * `POS_2marker_branched` (`2`-marker core `AB` at `π = 0.06` split into `AB+C` `3%` and `AB+D` `3%`): tests whether Tier 2B (`K = 2` EM) rescues the `2`-marker core dead zone.
   * `POS_recomb_flank_and_lowcov` (`m = 4` with `40%` flank recombination or `70%` missingness on `1` marker): tests inner `m - 1` core survival without early-exit veto.
   * `NULL_unlinked_ancestry` (`LOCO PC` cline with independent markers) and `NULL_opposite_copy` (two markers on opposite copies, zero cis haplotype): require empirical FWER `<= 0.05` (`0` Tier 1/Tier 2 admissions per control target).
   * Exact numerical check of Tarone discrete Holm against exhaustive enumeration on small strata.
2. **Complete matched-stratum shuffled negative control:** Independently permute every marker (carrying missingness with calls) within `(assay, coverage, LOCO PC1..PC4)` strata separately in half A and half B, and execute the entire pipeline (Routes 1–4, `K = 1/2` EM, Tarone-Holm, Tier 1, Tier 2A, Tier 2B, Coldspot Tier) end-to-end. Any shuffled admission in Tier 1, Tier 2A, or Tier 2B blocks promotion pending root-cause review.
3. **Pilot runtime and memory check (`chr21, 22`, `< 30 s` target):** Before launching a 22-autosome run on the compute host, time Routes 1–4 + evaluation on chromosomes `21` and `22` to measure exact scaling (candidate count, wall-clock time, peak RSS, and temp disk) and obtain explicit approval if the 22-chromosome projection exceeds `20 min` or `10 GB` temporary storage.
4. **Worker-count determinism:** Check byte-identical per-chromosome canonical JSON on `chr21, 22` by re-scoring serially in-process (`OPENBLAS_NUM_THREADS=1`) directly against the multi-worker run before freeing loaded state. Preserve the earlier `47`-core supplement (`mini_y_cores.tsv`), its manifest (`cd1452c8...`), and `MINI_Y_SURVEY_DESIGN.md` untouched for backward reproducibility.
