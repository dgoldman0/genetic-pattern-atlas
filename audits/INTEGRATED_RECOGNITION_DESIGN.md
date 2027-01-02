# Combined Pattern Densification and Family Integration for Sparse Ancient Recognition (Step 3)

## Primary questions

1. **Defining-marker-absent branch recognition across sparse ancient genomes (Experiment 3A):** When all original defining markers of a branched autosomal family are missing (masked out), how accurately do Stage D's densified non-palindromic markers (`TV only` vs. `TV + partial-UDG transitions`, scored strictly out-of-sample with LD-temperature calibration) recognize the focal individual's true branch state (`Branch A`, `Branch B`, or `Neither`) across realistic ancient coverage levels (`100%`, `25%`, `10%`, `5%` downsampled calls and naturally low-coverage `< 2x` captures)?
2. **Where copy-gated kin assistance helps versus hurts (Experiment 3B):** Adding verified first-degree Akbari relatives (`382` reconciled `PO` pairs and `471` reconciled `FS` pairs outside the reserve) via exact Bayesian Mendelian mixtures—both ungated and gated by local `±1.5 cM` flanking opposite-copy checks strictly outside the locus—at what coverage levels and marker densities does a **kin-assisted individual profile** outperform a **measured individual profile** on 3-class Brier error, log-loss, ROC AUC, and `<= 5%` FPR recall, and how much mis-transfer does flanking copy-gating prevent compared with ungated kin and component-excluded unrelated comparators?
3. **Multi-chromosome pattern recovery under densification + integrated family profiles (Experiment 3C):** Across reconciled non-reserve multi-child families (`46` multi-child parents in `27` independent components), how much do pattern densification alone, sibship pooling alone (an **integrated family profile** counted once per connected component with per-member provenance preserved), and **both combined** raise recovery of `>= 2` parental cross-chromosome branch signatures in sparse children (`10%`, `25%`, and native coverage) relative to component-excluded unrelated same-region $k$-groups?

## Frozen inputs, leakage isolation, and reserve protection (`0` reserve spent)

* **Zero reserve access (`reserve_spent = 0`):** All `1,637` Akbari reserve groups (`2,023` people) remain completely untouched.
* **Strict out-of-sample training vs. evaluation split:**
  * Every marker-probability vector `(p_a, p_b, p_n)` and class prior `(pi_a, pi_b, pi_n)` is fitted strictly on `partial`-UDG Akbari `Role 0` unrelated test representatives whose kin component is disjoint from all evaluated first-degree families.
  * Every locus-level scalar LD-calibration temperature `tau` is selected strictly on disjoint `Role 1` unrelated test representatives minimizing 3-class log-loss.
  * Evaluation runs strictly on non-reserve individuals belonging to reconciled Stage C `PO`/`FS` pairs (`akbari_kin_phasing.json` `first_degree_pairs.tsv.gz`, `382` PO + `471` FS pairs; restricted to `udg == "partial"` & `tv_only_guard == "0"` so transitions obey the `< 0.003` Stage C deamination gate).
* **Three-profile provenance rule:** Measured individual calls, kin-assisted probabilistic posteriors, and component-level integrated family calls are stored and reported in separate columns and never merged into a single undifferentiated call. All aggregate contrasts use **component-equalized weighting** (`1,000` component-clustered bootstraps) so each connected family group contributes one independent observation.
* **Pinned inputs:** Native Akbari v4.0 TGENO (`1189e253...`), `akbari_1240k` capture panel (`f180b647...`), `partition.tsv` (`b2bfe54e...`), reconciled Stage C `first_degree_pairs.tsv.gz` (`c95208f0...`), Stage D `branch_densification_loci.tsv` and `densification_markers.tsv.gz`, Step 2 `family_taxonomy_loci.tsv`, and frozen 45-panel Atlas (`91f503e7...`, `5b5f6c49...`, `8baa81f0...`, strictly for reference allele frequencies `p_ref` used in flanking opposite-copy checks).

## Experimental protocols and negative controls

1. **Experiment 3A/3B — Ground-truth definition & 100% original-marker masking (`71` densified loci):**
   For each locus (using its primary `def_id` from Step 2 and all Stage D markers oriented to that `def_id`), define focal individual `i`'s ground-truth branch label strictly from `i`'s directly observed original defining markers (`A` = exact `C+A+~B`, `B` = exact `C+B+~A`, `Neither` = observed complete defining markers matching neither `A` nor `B`; requiring all shared defining markers observed in `i`). Then **mask 100% of original defining markers** from `i` (and separately evaluate an original-defining-markers-only + kin baseline under identical downsampling for a clean `2 × 2` comparison!) and score `i` across `5` coverage slices (`100%`, `25%`, `10%`, `5%` random marker retention on Stage D densified markers, plus naturally `< 2x` sparse relatives) under five layers:
   * `orig_measured` (original defining markers downsampled at fraction `f` — baseline),
   * `orig_kin_gated` (original defining markers downsampled at `f` + copy-gated kin on original defining markers),
   * `dens_tv_measured` (Layer 1, `0` defining markers; densified TV markers only),
   * `dens_all_measured` (Layer 1, `0` defining markers; densified TV + `partial`-UDG transitions),
   * `dens_all_kin_ungated` (Layer 2, `0` defining markers; Mendelian mixture from all verified `PO`/`FS` relatives without copy check),
   * `dens_all_kin_gated` (Layer 2, `0` defining markers; Mendelian mixture gated by `flank_opposite_copy_check` on `±1.5 cM` flanking transversions strictly outside the locus span; incompatible pairs receive weight `rho = 0`),
   * `dens_all_unrel_ctrl` (negative control: feeding component-excluded same-region unrelated comparators through the exact same Mendelian update),
   * `comb_measured` (Layer 1 additive: original defining + densified TV + `partial`-UDG transitions downsampled together at `f`),
   * `comb_kin_gated` (Layer 2 additive: `comb_measured` + copy-gated kin), and
   * `family_union_max` (Layer 3 naive family union: `max(focal, relatives)` on densified posteriors).
   Report component-equalized 3-class Brier score, 3-class log-loss, `Branch A` vs. `Branch B` AUC, macro one-vs-rest branch AUC, `<= 5%` FPR recall, and exact **opposite-branch error rate** (rate of calling `A` when focal is `B` or `Neither`!) across ungated vs. copy-gated vs. Layer 3 naive family union!
2. **Experiment 3C — Multi-chromosome parental pattern recovery across `46` multi-child parents (`27` components):**
   Identify every parent carrying `>= 2` distinct-chromosome densified branched loci (ground truth from complete original defining markers in the parent). Score their children at `100%`, `25%`, and `10%` coverage across the `2 × 2` grid (`Original` vs. `Densified` × `Single child` vs. `Sibship integrated family profile`) using a **Role-1-calibrated `<= 5%` FPR branch-score threshold per coverage level** (fitted strictly on disjoint `Role 1` unrelated reps) and compare against component-excluded same-region unrelated $k$-groups (`Null 2`) on parent-specific recovery and false-positive rate on loci the parent does NOT carry.

## Pre-scoring tests, determinism, and outputs

* **Synthetic unit tests (`tests/test_integrated_recognition.py`):** Verify LD-temperature calibration, sparse-focal Brier/log-loss/AUC lift from copy-compatible kin, error penalty from ungated opposite-copy kin, exact abstention protection under copy-gating, and `<= 5%` FPR recall calibration.
* **Determinism:** Run with `OPENBLAS_NUM_THREADS=1` and assert byte-identical per-chromosome canonical JSON between multi-worker and serial in-process runs on chromosomes `21` and `22`.
* **Outputs:** Compact summary (`audits/integrated_recognition.json`), per-coverage & per-layer benchmark table (`audits/integrated_recognition_summary.tsv`), per-locus sparse rescue table (`audits/integrated_recognition_loci.tsv`), archived per-trial ledger outside Git (`work/archives/integrated-recognition/recognition_trials.json.gz`), standalone verifier (`audits/verify_integrated_recognition.py`), and report (`audits/INTEGRATED_RECOGNITION.md`).
