# Historical Biographies of the 200 Near-Clonal (`mini-Y`) Autosomal Trough Families and Cohesion-Scale Backfill

## Primary objective and scope (`reserve_spent = 0`)

This study closes the empirical historical biographies across all **`200` HWE-clean autosomal `mini-Y` near-limit branched families** discovered in [MINI_Y_TROUGH_SEARCH.md](MINI_Y_TROUGH_SEARCH.md) and completes the remaining field backfills on the unified Recombination Cohesion Scale before full Akbari ingestion:

* **Module 1 — `200`-Family `mini-Y` Near-Limit Historical Biographies:** Applies the full controlled biographical battery of [HISTORICAL_BIOGRAPHIES_DESIGN.md](HISTORICAL_BIOGRAPHIES_DESIGN.md) uniformly across all `200` `mini-Y` near-limit trough families (`192` novel compact troughs + `8` resolved catalog sub-troughs across `21` autosomes):
  * Prehistoric spatiotemporal trajectories and permutation-controlled divergence tests (`10,000` within-epoch geographic permutations; `10,000` within-region temporal permutations + `5` global within-region date-shuffled null replays, globally Holm-adjusted `<= 0.05`, giving permutation resolution `1 / 10,001 ≈ 1.0 × 10⁻⁴` well below the `0.05 / 200 = 2.5 × 10⁻⁴` Bonferroni floor) across `4,204` unrelated Stage-C-cleared `partial`-UDG non-reserve Akbari `test` captures (and across `8,586` site-dated 45-panel Atlas family components where shared defining transversions align).
  * Stage C non-reserve first-degree Mendelian co-segregation across all `36` nuclear trios, `382` parent-offspring pairs, and `471` full-sibling pairs (`0` reserve pairs).
  * Systematic ancient-to-modern exact multi-marker survival matching on `4,204` `partial`-UDG non-reserve Akbari captures (both full-span `min_obs >= 10` across all `±100 kb` aligned markers and compact-island `min_obs >= 5` requiring `100%` interior marker observation) and on forced homozygous/rival-excluded sites in the `101`-genome ancient diploid archive (`min_obs >= 5`) against `2,798` phased living `1000G` Phase 3 chromosomes.
  * Uniform formal closure synthesis (`synthesize_family_closure`) combining frozen `GRCh37 e71` EPO/archaic polarity, recurring (`>= 5`-copy) intermediate classification, compound-heterozygote baseline, ancient chronology, and forced ancient diploid placements—giving every family explicit established findings, rejected explanations, and remaining uncertainties, with full narrative biographies for standout families.
* **Module 2 — Recombination Cohesion Scale Backfill & Secondary Nested Integration:**
  * Backfills `br_full_f4_688` (and `flank_delta_f4`) for all `102` wide-catalog loci (`30` Stage E `nov_*` + `1` `comp_1_66002b23` newly computed, `71` Stage D loci cross-checked against [mini_x_autosomal_loci.tsv](mini_x_autosomal_loci.tsv)) and computes within-superpopulation Hardy-Weinberg `hwe_paralog_audit` (`min_fis`, `min_p_hwe_excess`, `n_flagged_markers`, `paralog_hwe_flag`) on interior branch markers across all `102` wide-catalog loci at exact `N = 688` superpopulation matching.
  * Integrates all `362` `Role 2`-replicated secondary `nested_k2` trough families (`trough_nested_362`, including `98` crossover-free clonal nested chains) onto [recombination_cohesion_scale.tsv](recombination_cohesion_scale.tsv) (`1,667` rows total: `101 + 1 + 1,151 + 362 + 52`) and regenerates [recombination_cohesion_supplement.json](recombination_cohesion_supplement.json) with zero avoidable field nulls.

All `1,637` Akbari reserve components (`2,023` individuals) remain completely untouched (`reserve_spent = 0`).

## Pinned read-only inputs (verified by SHA-256)

* Trough search archive: `work/archives/mini-y-trough-search/mini_y_trough_detail.json.gz` (`0e9ff862...`), `trough_densification_markers.tsv.gz` (`d42b6b08...`).
* Frozen 45-panel Atlas (`91f503e7...`), release `5b5f6c49...`, genotype bundle `8baa81f0...` (`markers.snp` `8ded7425...`), `101`-genome ancient diploid archive (`mini-y-diploid`).
* Non-reserve Akbari `v4.0` TGENO (`1189e253...`), intake `checksums.tsv` (`f180b647...`), `partition.tsv` (`b2bfe54e...`), `people.tsv` (`f6a1a682...`).
* Stage C non-reserve pedigrees: `audits/akbari_pedigree_summary.tsv` (`928e236d...`) and `work/archives/akbari-kin-phasing/first_degree_pairs.tsv.gz` (`c95208f0...`).
* Wide-catalog ledgers for Module 2 backfill: `MINI_Y_FAMILIES` ledger (`a7e31e77...`), Stage D `densification_markers.tsv.gz` (`fb114e5c...`), Stage E `akbari_discovery_ledger.json.gz` (`b36443ac...`), Stage E `stage_e_densification_markers.tsv.gz` (`7ab8ef0a...`), `audits/configuration_markers.tsv`.
* `1000` Genomes Phase 3 clean donors (`phase3.MANIFEST = 97fd2c72...`, `1,399` donors = `2,798` autosomal copies) and `chX1240/chrX.hdf5` (`eae21921...`, exact `N = 688` clean male superpopulation counts).

## Statistical methods, controls, and decision thresholds

### Sampling units and leakage isolation
* **Akbari spatiotemporal unit:** One unique unrelated Stage-C-cleared `partial`-UDG (`udg == "partial"`, `tv_only_guard == "0"`) non-reserve `role == "test"` family component representative (`4,204` distinct components across `Roles 0, 1, 2`; zero `reserve` components).
* **Atlas site-dated unit:** One unique family component representative across the `8,586` non-reference 45-panel Atlas components (`2,642` archaeological sites), restricted to shared transversions on the Atlas `markers.snp` grid.
* **Pedigree unit:** Non-reserve Stage C nuclear trios (`36`), parent-offspring pairs (`382`), and full-sibling pairs (`471`), strictly verifying every member is outside `role == "reserve"` (`0` reserve pairs).

### Module 1 — Controlled biographical layers (`200` `mini-Y` near-limit families)
1. **Branch attribution & earliest carriers:** For each `mini-Y` family, attribute ancient Branch `A` (`C_any_ok & A_any_ok & B_zero`), Branch `B` (`C_any_ok & B_any_ok & A_zero`), and complete-branch (`C_full & A_full & B_zero` / `C_full & B_full & A_zero`) carriers strictly from the frozen Stage 1 defining markers (`core`, `ext_a`, `ext_b`), recording earliest dated carriers (`genetic_id`, `country`, `region`, `mean_ce`) and 6-epoch (`<-4000`, `-4000..-2000`, `-2000..-500`, `-500..500`, `500..1500`, `>1500`) × macro-region trajectories.
2. **Spatiotemporal divergence tests & negative controls:**
   * Stratified within-epoch geographic divergence (`stratified_geographic_divergence_test`, `n_perm = 10000` within-epoch label permutations), globally Holm-adjusted (`<= 0.05`) across all testable `mini-Y` loci.
   * Stratified within-region temporal shift (`stratified_temporal_shift_test`, `n_perm = 10000` within-region permutations), globally Holm-adjusted (`<= 0.05`), calibrated against `5` global within-region date-shuffled null replays (`null_0..4`).
3. **Stage C Mendelian transmission check:** On every non-reserve nuclear trio `(father, mother -> child)` where both parents and child are `partial`-UDG (`tv_only_guard == "0"`), record unambiguous parent-originated Branch `A` / Branch `B` transmission (child matches `C + A` with `B_zero`, exactly one parent matches `C + A` with `B_zero`, and the other parent carries zero `A` alleles), plus `PO` co-segregation (`both_A`, `both_B`) and `FS` opposite-branch segregation (`one A, one B`).
4. **Ancient-to-modern exact multi-marker survival (`partial`-UDG Akbari + forced `101`-genome ancient diploids):**
   * **Full-span tier:** `match_ancient_to_modern_haplotypes` across all aligned defining + `±100 kb` densified markers (`min_obs = 10`, `>= 50%` coverage when `L <= 20`, `0` mismatches to living `1000G` haplotypes with `>= 2` copies).
   * **Compact-island interior tier:** `match_ancient_to_modern_haplotypes` restricted strictly to interior branch markers (`min_obs = 5`, `100%` of interior branch markers observed with `0` mismatches to `>= 2`-copy living `1000G` templates) so compact `5–9`-marker `mini-Y` islands are directly audited alongside wider flanks.
   * **Forced `101`-genome ancient diploids:** Both forced rival-excluded carrier attribution on all overlapping defining/interior markers AND forced-homozygous ancient-to-modern matching (`min_obs = 5`, `0` mismatches) against living `1000G` classes.
   * Every match records `n_obs / L`, living copy count, living superpopulations, class unanimity, and compound-heterozygote false-match probability upper bound (`0.5^n_obs`).
5. **Formal closure synthesis:** Run `synthesize_family_closure` uniformly across all `200` `mini-Y` families using the frozen `GRCh37 e71` EPO/archaic polarity, recurring (`>= 5`-copy) intermediate clusters, compound-het baseline, ancient chronology, and forced diploid placements.

### Module 2 — Wide-catalog cohesion backfill (`102` loci)
* Reconstruct the exact aligned marker set (`al_markers`) and interior branch marker subset (`int_ix`) for all `101` primary wide-catalog loci plus `comp_1_66002b23` using the pinned Stage D/E ledgers and densification tables.
* Compute `br_full_f4_688` via `compute_haplotype_regime_metrics` at exact `N = 688` superpopulation matching (cross-checking the `71` Stage D loci against [mini_x_autosomal_loci.tsv](mini_x_autosomal_loci.tsv)) and `hwe_paralog_audit` on the interior branch markers (`1,399` clean `1000G` Phase 3 donors, `5` superpopulations).

## Verification, determinism, and outputs

* Executed deterministically on compute host (`OPENBLAS_NUM_THREADS=1`, `8` workers), verifying byte-for-byte serial in-process parity on `chr21` and `chr22` (note: `chr21` has `0` `mini-Y` loci and `4` wide-catalog backfill loci; `chr22` has `2` `mini-Y` loci and `2` wide-catalog backfill loci, exercising both modules).
* Outputs:
  * Compact ledger: `audits/mini_y_trough_biographies.json` (includes `wide_catalog_backfill` for all `102` wide loci)
  * Compact tables: `audits/mini_y_trough_biographies_catalog.tsv` (`200` rows), `audits/mini_y_trough_biographies_spatiotemporal.tsv`, `audits/mini_y_trough_biographies_survival.tsv`, `audits/wide_catalog_cohesion_backfill.tsv` (`102` rows)
  * Compressed archive outside Git: `work/archives/mini-y-trough-biographies/mini_y_trough_biographies_detail.json.gz`
  * Standalone stdlib verifier: `audits/verify_mini_y_trough_biographies.py`
  * Report with individual standout `mini-Y` family biographies: `audits/MINI_Y_TROUGH_BIOGRAPHIES.md`
  * Updated unified cohesion scale (`1,667` rows, zero avoidable nulls): `audits/recombination_cohesion_scale.tsv` and `audits/recombination_cohesion_supplement.json`
