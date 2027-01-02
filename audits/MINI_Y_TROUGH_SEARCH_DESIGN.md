# Targeted Autosomal Recombination-Trough Search for Near-Clonal (`mini-Y`) Branched Families

Across the `101` replicated autosomal branched families cataloged in [HISTORICAL_BIOGRAPHIES.md](HISTORICAL_BIOGRAPHIES.md), none clear the canonical `mini-Y` near-limit criteria defined in [DEFINITIONS.md](../DEFINITIONS.md), whereas `2 / 52` anciently replicated hemizygous X-chromosome families pass ([MINI_X_CALIBRATION.md](MINI_X_CALIBRATION.md)). Inspecting the marker map reveals a structural ascertainment bottleneck behind that absence: all earlier genome-wide discovery runs (`MINI_Y_FAMILIES` and Stage E `AKBARI_DISCOVERY`) used autosomal transversions alone. Inside unmasked autosomal recombination troughs below `0.10 cM/Mb`, the `1240K` map contains a median of only `3` Phase-3-aligned transversions per trough, compared with `15` non-palindromic markers (`5×` higher density) once `partial`-UDG transitions are included. Consequently, **`0 / 101`** previously cataloged autosomal families occupy a compact `< 0.10 cM/Mb` interval (`10–80 kb`), and only `2 / 101` sit below `0.10 cM/Mb` at any span (`loc_14_c02_72490319` at `599.2 kb` and `nov_25_c14_66795952` at `1,082.2 kb`).

This pre-registered study searches the unascertained `< 0.10 cM/Mb` autosomal trough landscape (`6,820` merged troughs tiled into `9,269` search windows `<= 80 kb`, covering `398.6 Mb` or `13.8%` of GRCh37 autosomes and `121,714` or `11.6%` of Phase-3-aligned non-palindromic `1240K` markers) using combined transversions and Stage-C-cleared `partial`-UDG transitions inside Akbari `test` (`Roles 0+1` discovery → held-out `Role 2` replication), while holding **`100%` of the `1,637` Akbari `reserve` components completely untouched (`reserve_spent = 0`)** and keeping living `1000` Genomes Phase 3 chromosomes blind throughout discovery and ancient admission.

---

## 1. Primary questions and testable outcomes

1. **Existence of autosomal `mini-Y` near-limit families in compact recombination troughs:** When transversions and `partial`-UDG transitions are combined inside `< 0.10 cM/Mb` troughs (`<= 80 kb` search windows), how many competing two-branch families (`Tier 2B`, shared core `C` with `m_c >= 2` splitting into competing branches `C+A` and `C+B` against a distinct population background `pi_bg >= 0.30`) replicate out-of-sample in Akbari `Role 2` (`Tarone-Holm <= 0.04`, `0` shuffled passes), and how many of those independently pass all canonical [DEFINITIONS.md](../DEFINITIONS.md) `mini-Y` near-limit gates on superpopulation-matched `N = 688` living `1000G` copies after paralog/HWE screening?
2. **Novel compact troughs vs. sub-troughs inside existing catalog loci:** Because `61 / 101` broader transversion-discovered catalog loci contain at least one `< 0.10 cM/Mb` sub-trough within their `0.2–1.3 Mb` span, do any passing `mini-Y` loci represent brand-new compact families invisible to transversion spacing (`novel_trough`), or tighter near-clonal sub-cores resolved inside previously cataloged `mini-X` intervals (`subtrough_inside_catalog`)?
3. **Linear nested clonal chains (secondary family):** Inside the same `< 0.10 cM/Mb` troughs, how many linear nested `K = 2` subclades (`C` vs. `C+D`, `m_c >= 3`, `m_d >= 2`, `pi_bg >= 0.30`) replicate in `Role 2` (`Tarone-Holm <= 0.01`, separate from the `0.04` branched budget) and exhibit crossover-free `f_4gam <= 0.05` behavior in living genomes?

Both positive and null outcomes are informative. Finding replicated, HWE-clean autosomal `mini-Y` families locates where near-clonal autosomal trees survive below the transversion-spacing floor; finding `0` passing autosomal `mini-Y` loci across `6,820` `< 0.10 cM/Mb` troughs indicates that autosomal recombination troughs rarely suppress deep-time crossovers to `chrX` extreme-coldspot levels even at `10–80 kb` resolution.

---

## 2. Akbari cohort budget and pinned read-only inputs (`reserve_spent = 0`)

| Cohort slice | Role in this study | Unrelated components (`partial`-UDG `tv_only_guard == "0"`) | Status after study |
|---|---|---:|---|
| **Akbari `test` — Roles `0 + 1`** | Primary de novo trough discovery, `M0` baseline fitting, and marker densification nomination | `3,282` (`2,802`: Role `0` `1,389` + Role `1` `1,413`) | Used inside `< 0.10 cM/Mb` troughs (`11.6%` of `1240K` map) |
| **Akbari `test` — Role `2`** | Held-out out-of-sample ancient evaluation (branch replication + interior/`±100 kb` densification) | `1,627` (`1,402` `partial`-UDG) | Evaluated on frozen `Roles 0+1` nominations (`~88.4%` of map untouched) |
| **Akbari `reserve`** | **Never accessed (`reserve_spent = 0`)** | `1,637` (`1,395` `partial`-UDG; `2,023` total individuals) | **`100%` untouched** for future tests and full ingestion |
| **`1000G` Phase 3 (`1,399` clean donors)** | Independent living single-copy `DEFINITIONS.md` regime scoring (`N = 688` matched) and HWE/paralog screening | `2,798` autosomal copies (`N = 688` matched subsample) | Blind throughout discovery and `Role 2` admission |
| **45-panel Atlas (`8,586` components) & `101` diploids** | Orthogonal read-only ancient dating, site-count, and forced homozygous diploid single-copy checks (on shared TVs / aligned markers) | `8,586` Atlas components; `101` ancient diploids; `2,069` untouched `reference` for `LOCO PC1..PC10` | Never enters trough discovery or `Role 2` admission |

* **Why `partial`-UDG (`udg == "partial" & tv_only_guard == "0"`):** Following the Stage C nuclear-trio Mendelian deamination calibration ([AKBARI_KIN_PHASING.md](AKBARI_KIN_PHASING.md)), `partial`-UDG captures cleared the `< 0.003` excess `C→T / G→A` gate (`+0.000094` in `[0, 0.005)` MAF; `9.5×` below `tv_only_guard == "1"`), whereas `USER,partial` missed (`+0.004739`). Using the unified Stage-C-cleared `partial`-UDG subset across all markers guarantees uniform assay eligibility across transversions and transitions within every two-copy EM fit (`2,802` discovery / `1,402` evaluation — `1.9×` larger than the `741`-male `Role 2` `chrX` cohort that replicated `52 / 66` branched `chrX` families with `0 / 5` shuffled passes in [MINI_X_CALIBRATION.md](MINI_X_CALIBRATION.md)).
* **Pinned read-only inputs (checked by SHA-256 before scoring):**
  * Akbari native v4.0 TGENO (`TGENO.snp` `1189e253...`, `TGENO.geno` `d550e26d...`, `TGENO.ind` `c9ba3b1a...`), intake `checksums.tsv` (`f180b647...`), `partition.tsv` (`b2bfe54e...`), and `people.tsv` (`f6a1a682...`).
  * Frozen 45-panel Atlas (`91f503e7...`), release `5b5f6c49...`, genotype bundle `8baa81f0...` (`markers.snp` `8ded7425...`), and `101`-genome ancient diploid archive (`ce98b233...`).
  * `1000` Genomes Phase 3 clean donors (`phase3.MANIFEST = 97fd2c72...`, `1,399` donors across `all1240` `ref/chr1..22.hdf5`, whose `variants/MAP` matches `TGENO.snp` to `0.0000 cM`, `r = 1.00000`) and `chX1240/chrX.hdf5` (`eae21921...`, for exact `N = 688` superpopulation counts `AFR=134, AMR=39, EAS=178, EUR=144, SAS=193`).
  * Ensembl GRCh37 `e71` EPO ancestral archive (`5ec0d8bb...`), AADR `archaic_panel.npz` (`b8eb3382...`), GRCh37 `ncbiRefSeq.txt.gz` (`25d7be98...`), `audits/historical_biographies_catalog.tsv`, `audits/archaic_supplement.json`, and `audits/sweeps.json`.

---

## 3. Unascertained recombination-trough selection (zero genotype access)

Trough coordinates are frozen strictly from the pinned genetic maps and structural masks prior to reading any genotype matrix:

1. **Structural exclusions:** Mask `chr6:25–35 Mb` (MHC), `chr8:7–13 Mb` (`8p23`), `chr17:43.5–45.0 Mb` (`17q21.31` inversion), and `±3 Mb` around GRCh37 centromere gaps (`CENTROMERE_KB`).
2. **Eligible map grid:** Retain all unmasked autosomal non-palindromic `1240K` SNPs (`A/C`, `G/T`, `A/G`, `C/T`) with unique GRCh37 base-pair coordinates aligned to `1000G` Phase 3 `all1240` (`1,045,022` markers: `194,206` TV + `850,816` Ti).
3. **Dual-scale trough detection (`20 kb` + `50 kb`):** Slide `20 kb` and `50 kb` physical windows at `10 kb` step across each chromosome's unmasked span. Retain any window containing `>= 8` eligible markers spanning `>= 10 kb` with maximum adjacent marker gap `<= 50 kb` and native/Phase-3 genetic map rate `(cm_hi - cm_lo) / (span_bp / 1e6) < 0.10 cM/Mb`. Combining `20 kb` and `50 kb` scales captures compact `10–35 kb` troughs without flanking-hotspot dilution while preserving sparser `40–80 kb` troughs needing `50 kb` to reach `>= 8` markers.
4. **Merging and cross-map check:** Merge overlapping qualifying windows into contiguous troughs, keeping only merged troughs with overall native/Phase-3 rate `< 0.10 cM/Mb` **and** linearly interpolated Atlas `markers.snp` cross-map rate `< 0.20 cM/Mb` (excluding single-map flat-interpolation artifacts). This yields **`6,820` merged troughs** (`5,351` spanning `10–80 kb`; `1,469` longer deserts `> 80 kb`), covering `398.6 Mb` (`13.8%` of autosomes) and `121,714` unique markers (`11.6%` of the Phase-3-aligned map; median `15` markers and `3` TVs per trough).
5. **Search-window tiling (`<= 80 kb`):**
   * Each merged trough spanning `10–80 kb` enters directly as one search window (`trough_class = "compact_10_80kb"`, `5,351` windows).
   * Each merged trough exceeding `80 kb` is tiled into overlapping `80 kb` windows at `40 kb` step (`>= 8` eligible markers, `>= 10 kb` span; `trough_class = "tiled_80kb_in_long_trough"`, `3,918` windows), yielding **`9,269` total search windows** (`chr21 = 66`, `chr22 = 116`).
   * Tag every trough upfront as `novel_trough` vs. `subtrough_inside_catalog` (any overlap with the `101` primary catalog intervals in [historical_biographies_catalog.tsv](historical_biographies_catalog.tsv)) and `rate_band` (`ultra_deep_lt005` vs. `deep_005_010`).

---

## 4. Three-stage discovery, replication, and regime-scoring pipeline

### Stage 1 — De novo `K = 2` branched discovery (`Roles 0+1`) and `Role 2` replication (`FWER <= 0.05`)

1. **Discovery strictly on Akbari `Roles 0+1` (`2,802` `partial`-UDG components):**
   * Within each search window, retain markers with `Roles 0+1` call rate `>= 0.50` and `0.02 <= MAF <= 0.35`, polarized `1 = minor allele` strictly from `Roles 0+1`.
   * Extract positive-LD marker components via `prescreen_visible_components` (`z_pair_min = 3.0`, `min_joint = 6`, `min_comp_size = 5`, `max_comp_size = 24`).
   * Fit `K = 1` (background + 1 haplotype) and `K = 2` (background + 2 haplotypes) diploid two-copy EM models via `fit_k2_two_copy_component` ([lineage_families.py](../pattern_atlas/models/lineage_families.py)) strictly on `Roles 0+1`.
   * Nominate a **primary branched candidate (`Tier 2B`)** when:
     * `lrt = 2 (ll_2 - ll_1) >= max(16.0, 2 (m + 1) + 6.0)`, `bic_gain = lrt - (m + 1) log(max(20, mass_a + mass_b)) >= 2.0`, `min(mass_a, mass_b) >= 10.0`, and **`pi_bg = mod2.pi[0] >= 0.30`** (excluding 2-haplotype Yin-Yang blocks that lack an external population background);
     * Shared core `C` has `m_c >= 2` markers (`h_1 >= 0.75 & h_2 >= 0.75 & min(h_1, h_2) - bg >= 0.45`, or shared `0` with `bg >= 0.15 & bg - max(h_1, h_2) >= 0.45`, with at least `1` shared minor allele), competing Branch `A` has `m_a >= 1` (`h_1 >= 0.75 & h_2 <= 0.25`), and competing Branch `B` has `m_b >= 1` (`h_2 >= 0.75 & h_1 <= 0.25`);
     * Defining physical span `[min_bp, max_bp]` of `C ∪ A ∪ B` lies in `[5_000, 80_000]` bp (tagged `span_10_80kb` primary vs. `span_5_10kb` micro-span) with `>= 3` defining markers mutually separated by `>= 500 bp` (guarding against single-read micro-clusters);
     * **Internal two-role check (within `Roles 0+1` only):** both `Role 0` and `Role 1` individually carry `>= 3` core+A-only and `>= 3` core+B-only observations (`>= 1` core match with `0` core mismatches, `>= 1` branch match with `0` rival matches).
   * Nominate a **secondary linear nested candidate (`nested_k2`)** under the same LRT, BIC, `min_mass >= 10.0`, `pi_bg >= 0.30`, span, and spacing rules when `m_c >= 3`, one branch has `>= 2` derived markers, and the rival branch is empty (`m_b == 0`).
   * Deduplicate physically overlapping nominations within each family (`branched` and `nested_k2` separately) greedily by highest `bic_gain` (ties broken deterministically by coordinate and definition ID) so all nominated loci evaluated in `Role 2` are physically disjoint.
2. **Ancestry/technical baseline `M0` and out-of-sample evaluation in held-out `Role 2` (`1,402` `partial`-UDG components):**
   * Project Akbari `test` captures onto the untouched `2,069`-person Atlas `reference` `LOCO PC1..PC10` axes (computed strictly on shared transversions outside the target chromosome).
   * Fit the ridge-logistic background `M0` (`fit_logistic_ridge_prior` on `LOCO PC1..PC10`, assay class, and coverage) for every nominated marker strictly on **`Roles 0+1`**, and predict `p_m0_eval` on **`Role 2`**.
   * Build `Role 2` ancestry/technical strata via `build_pc_strata(LOCO PC1..PC4, assay, coverage, target_size=32)`.
   * Evaluate every disjoint branched nomination in `Role 2` via `evaluate_branched_family` (`n_boot = 1000`): require `core_gain_m0 > 0`, component-bootstrap `core_ci_lo > 0`, `min(branch_hits) >= 3`, `weaker_gain_m1 > 0`, `weaker_gain_m0 > 0`, `pooled_ci_lo > 0`, `incompat_ratio <= 1.5`, and exact Tarone-Holm `<= 0.04` across all disjoint branched nominations. Also compute `(broad_region × 500-yr-epoch)` cluster-bootstrap `ci_lo` as a mandatory sensitivity column (accounting for Akbari's lack of individual burial-site IDs).
   * Evaluate disjoint `nested_k2` nominations in `Role 2` under a separate **`alpha = 0.01`** Tarone-Holm budget (`core_gain_m0 > 0`, `core_ci_lo > 0`, `ext -> core` containment `>= 0.50`, `hits >= 3`, `gain_d_vs_m0 > 0`, total `FWER <= 0.04 + 0.01 = 0.05`).
3. **Complete matched-stratum shuffled negative controls (`5` replays):**
   * Independently permute every trough marker (carrying missingness with calls) within `(LOCO PC1..PC4, assay, coverage)` strata separately inside `Role 0`, `Role 1`, and `Role 2`, and execute the full Stage 1 discovery, deduplication, `M0` fitting, and `Role 2` Tarone-Holm evaluation end-to-end across `5` deterministic seeds. Any shuffled admission suspends promotion of the affected family pending root-cause review.

### Stage 2 — Interior and `±100 kb` flanking marker densification (`Roles 0+1` → `Role 2`)

For every `Role 2`-replicated branched locus, run the exact Layer 0 densification procedure from [HISTORICAL_BIOGRAPHIES_DESIGN.md](HISTORICAL_BIOGRAPHIES_DESIGN.md) on `partial`-UDG captures:
* Classify ancient Branch `A` (`>= 1` core match, `0` core mismatches, `>= 1` A match, `0` B matches) vs. Branch `B` (`>= 1` core match, `0` core mismatches, `>= 1` B match, `0` A matches) strictly from the frozen Stage 1 defining markers.
* Screen all non-defining, non-palindromic Phase-3-aligned `1240K` markers within `[start_bp - 100_000, end_bp + 100_000]`: nominate in `Roles 0+1` (`n_obs >= 20` per role, `|z_0| >= 3.0`, `|z_1| >= 3.0`, `sign(z_0) == sign(z_1)`), and evaluate strictly out-of-sample in `Role 2` via one-sided Fisher exact test in the exact discovery sign direction (`Holm <= 0.05` per locus), alongside `5` within-role marker-shuffled null replays.
* Tag every replicated marker `inside` (`start_bp <= bp <= end_bp`) vs. `left` / `right` flank and `tv` vs. `ti`. The defining span `[start_bp, end_bp]` stays frozen from Stage 1 and is never trimmed post-hoc.

### Stage 3 — Independent living `1000G` Phase 3 regime scoring and quality/mechanism audit

Only after Stages 1–2 are sealed, score every `Role 2`-replicated trough family on the `1,399` clean `1000G` Phase 3 donors (`2,798` autosomal copies) at exact `N = 688` superpopulation matching (`AFR=134, AMR=39, EAS=178, EUR=144, SAS=193`):

1. **Canonical [DEFINITIONS.md](../DEFINITIONS.md) regime classification:**
   * Compute `win_f4`, `win_|D'|`, `win_r2`, `win_n80`, and `win_cm_per_mb` on all contiguous unascertained polymorphic `1240K` SNPs inside `[start_bp, end_bp]`.
   * Compute `n_br_int`, `br_int_f4`, `br_int_|D'|`, `recomb_frac_int`, `ab_frac`, `n_internal_crossover_clusters` (recurring `>= 5`-copy internal single-crossover clusters inside `[start_bp, end_bp]`), plus flanking metrics `br_full_f4` and `recomb_frac_full` across `±100 kb`.
   * Classify strictly via `classify_haplotype_regime`:
     * **`mini_y_near_limit`:** `n_br_int >= 5`, `br_int_f4 <= 0.10`, `br_int_|D'| >= 0.95`, `recomb_frac_int <= 0.02`, `ab_frac <= 0.005`, `n_internal_crossover_clusters == 0`.
     * **`mini_x`:** outside `mini_y_near_limit` with `win_f4 <= 0.7838`.
     * **`broad_window`:** `win_f4 > 0.7838` (with `local_branch_island = True` when `n_br_int >= 5` and `recomb_frac_int <= 0.05`).
   * For `nested_k2` replicated loci, compute defining-span `f_4gam` and `|D'|` at `N = 688` and flag `clonal_nested` (`f_4gam <= 0.05`, `n_poly >= 5`).
2. **Mandatory artifact and biological-mechanism audit on every `mini_y_near_limit` pass (and near-misses with `br_int_f4 <= 0.20`, `recomb_frac_int <= 0.05`, `n_br_int >= 5`):**
   * **Paralog / Hardy-Weinberg guard (`1000G` within superpopulations):** Compute per-marker `F_IS = 1 - H_obs / H_exp` and exact HWE two-sided `p` separately inside `AFR`, `EAS`, `EUR`, and `SAS` (`1,399` donors, avoiding Wahlund bias). Flag `paralog_hwe_flag = True` whenever `>= 2` aligned markers in the locus show `F_IS < -0.15` and `p_HWE < 10⁻⁴` in any superpopulation (the hallmark of segmental-duplication / paralogous read collapse). Report both raw `mini_y_near_limit` passes and HWE-clean `mini_y_near_limit` passes separately.
   * **UDG & physical-dispersion audit:** Record counts of TVs vs. `C→T / G→A` vs. `T→C / A→G` transitions, verify living `1000G` allele-orientation concordance against ancient Akbari branch polarity (zero ancient damage in `1000G`), and report minimum/median inter-marker spacing (`bp`) and cross-map rates (`native` and `atlas` `cM/Mb`).
   * **Orthogonal ancient, evolutionary, and functional context:**
     * Score any shared transversions across the `8,586`-component 45-panel Atlas (carrier counts, archaeological sites, radiocarbon date spans, macro-regions) and score all aligned sites on the `101`-genome forced ancient diploid panel.
     * Root against Ensembl GRCh37 `e71` EPO + Altai/Vindija/Chagyrskaya/Denisova archaic hominins (`split_topology`, `archaic_status`, 3-clock `age_polarity`), and annotate RefSeq `NM_` protein-coding genes plus overlaps with `audits/archaic_supplement.json` and `audits/sweeps.json`.

---

## 5. Pre-scoring synthetic verification, pilot scaling, and stopping rules

1. **Planted-truth synthetic unit suite (`tests/test_trough_search.py`, `-W error`):** Before empirical scoring, verify pure numerical primitives in `pattern_atlas/models/trough_search.py` across:
   * Unascertained dual-scale trough selection and `> 80 kb` window tiling (testing cross-map rejection of single-map flat spots),
   * Planted `mini-Y` near-limit branched family (`pi_bg = 0.70`, `C+A = 0.15`, `C+B = 0.15`, `12` markers in `40 kb`) recovered with `Role 2` pass and `mini_y_near_limit` classification,
   * Planted 2-haplotype Yin-Yang block (`h_1 = 0.50`, `h_2 = 0.50`, `pi_bg = 0.0`) excluded by the `pi_bg >= 0.30` trunk gate,
   * Planted paralogous heterozygote-excess locus (`F_IS = -0.40`) caught by `paralog_hwe_flag`,
   * Planted unlinked ancestry-cline null and matched-stratum shuffled controls producing `0` admissions.
2. **Mandatory `< 30 s` `chr21 + chr22` pilot scaling check:** Run chromosomes `21` and `22` (`182 / 9,269 = 2.0%` of search windows, including all `5` shuffled replays) first on the compute host to measure exact wall-clock runtime, peak RSS, temporary disk usage, and nomination rate before launching the 22-autosome run. Request explicit approval if the grounded 22-autosome projection exceeds `20 min` or `10 GB` temporary storage.
3. **Worker-count determinism (`OPENBLAS_NUM_THREADS=1`):** Assert byte-identical per-chromosome canonical JSON between multi-worker and serial in-process scoring on `chr21` and `chr22` before sealing results.
4. **Stopping rule and deliverables:** Stop after producing:
   * Pure models and unit tests: `pattern_atlas/models/trough_search.py`, `tests/test_trough_search.py`
   * Runner and standalone stdlib verifier: `audits/mini_y_trough_search.py`, `audits/verify_mini_y_trough_search.py`
   * Compact ledger and tables: `audits/mini_y_trough_search.json`, `audits/mini_y_trough_loci.tsv` (all `Role 2`-replicated trough families with regime, HWE, and novelty columns), `audits/mini_y_trough_candidates.tsv` (detailed breakdown of all `mini_y_near_limit` passes and close near-misses)
   * Compressed archive outside Git: `work/archives/mini-y-trough-search/mini_y_trough_detail.json.gz` (plus densified markers table)
   * Report: `audits/MINI_Y_TROUGH_SEARCH.md` and index update in `audits/INDEX.md`.
   * Leave all `1,637` Akbari `reserve` components completely untouched (`reserve_spent = 0`).
