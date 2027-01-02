# Complete 101-Family Autosomal Historical Biographies: Densification, Calibrated Regimes, Rooting, and Spatiotemporal Trajectories

## Primary objective and scope (`reserve_spent = 0`)

This study completes the historical biography atlas across **all `101` anciently replicated autosomal branched lineage families** (plus the `1` additional non-overlapping continuity companion `1-66002b23`; the Stage E flagship `20-3f91f318`/`20-61833610` is included natively as Stage E locus `nov_29_c20_9074304` without double-counting):

* **Cohort A — Tier A Primary (`30` Stage D loci):** Previously rooted in `EVOLUTIONARY_BIOGRAPHIES.md`; extended here with canonical `DEFINITIONS.md` regime classification, spatiotemporal branch-divergence tests, systematic ancient-to-modern exact multi-marker survival, and RefSeq gene/archaic/sweep context.
* **Cohort B — Remaining Stage D Densified (`41` loci, including `10` previously unclosed autosomal coldspots):** Full outgroup rooting (`GRCh37 e71` EPO + archaic hominins), calibrated `DEFINITIONS.md` regime classification, intermediate classification, spatiotemporal trajectories, ancient-to-modern survival, and biography closure.
* **Cohort C — Stage E Novel Akbari-Discovered (`30` loci, including `5` coldspots):** Fresh `±100 kb` native-map transversion and `partial`-UDG transition densification (`Roles 0+1` discovery → held-out `Role 2` `Holm <= 0.05` evaluation + `5` marker-shuffled negative controls), `N = 688` superpopulation-matched regime calibration (`mini-Y` near-limit / `mini-X` / `broad_window`), outgroup rooting, spatiotemporal trajectories, ancient-to-modern survival, and biography closure.
* **Continuity Companion (`1` non-overlapping locus, kept strictly separate):** `comp_1_66002b23` (`chr1:198.07–198.54 Mb`, `br_66002b236f45fdd15809`).

All `1,637` Akbari reserve groups (`2,023` individuals) remain completely untouched (`reserve_spent = 0`).

## Pinned read-only inputs (verified by SHA-256)

* Frozen 45-panel Atlas (`91f503e7...`), release `5b5f6c49...`, genotype bundle `8baa81f0...` (`markers.snp` `8ded7425...`), `101`-genome ancient diploid archive (`mini-y-diploid`).
* Frozen `MINI_Y_FAMILIES` ledger (`a7e31e77...`), Stage D `densification_markers.tsv.gz` (`fb114e5c...`), Stage E `akbari_discovery_ledger.json.gz` (`b36443ac...`).
* Non-reserve Akbari `v4.0` TGENO (`1189e253...`), intake `checksums.tsv` (`f180b647...`), `partition.tsv` (`b2bfe54e...`), `people.tsv` (`f6a1a682...`), `audits/akbari_branch_transmissions.tsv`.
* `1000` Genomes Phase 3 clean donors (`phase3.MANIFEST = 97fd2c72...`, `1,399` donors = `2,798` autosomal copies) and `chX1240/chrX.hdf5` (`eae21921...`, for exact `N = 688` clean male superpopulation counts).
* Ensembl GRCh37 `e71` 6-primate EPO ancestral archive (`5ec0d8bb...`), AADR `archaic_panel.npz` (`b8eb3382...`), GRCh37 `ncbiRefSeq.txt.gz` (`25d7be98...`), `audits/archaic_supplement.json`, and `audits/sweeps.json`.

## Five-layer methodology and controls

### Layer 0 — Stage E `±100 kb` densification (strict `Roles 0+1 → Role 2` split)
* For all `30` Stage E novel loci, assign ancient Branch A (`C_any_ok & A_any_ok & B_zero`) vs. Branch B (`C_any_ok & B_any_ok & A_zero`) strictly from each locus's harmonized primary defining markers on unrelated non-reserve Akbari `test` representatives (`4,909` distinct components; `Role 0`, `Role 1`, `Role 2`; TV arm uses all `test` captures, Ti arm uses `partial`-UDG `tv_only_guard == "0"` captures).
* Screen all non-palindromic native `1240K` SNPs within `[start_bp - 100_000, end_bp + 100_000]` (excluding defining markers): nominate in `Roles 0+1` (`n_obs >= 20` per role, `|z0| >= 3.0`, `|z1| >= 3.0`, `sign(z0) == sign(z1)`), evaluate out-of-sample in held-out `Role 2` via one-sided Fisher exact test in the exact discovery sign direction (`Holm <= 0.05` across nominated markers per locus).
* Negative control: `5` independent within-role marker-shuffled replays (permuting candidate marker calls across individuals within each role, carrying missingness with calls) across all `30` Stage E loci.

### Layer 1 — Canonical `DEFINITIONS.md` regime classification (`N = 688` matched)
* For every one of the `101` autosomal loci (`71` Stage D + `30` Stage E), compute unascertained `[start_bp, end_bp]` window metrics (`win_f4`, `win_|D'|`, `win_r2`, `win_n80`, `win_cm_per_mb`) and branch-interior vs. full-span metrics (`br_int_f4`, `br_int_|D'|`, `recomb_frac_int`, `recomb_frac_full`, `ab_frac`) at exact `N = 688` superpopulation matching (`AFR=134, AMR=39, EAS=178, EUR=144, SAS=193`).
* Apply the exact mutually exclusive `DEFINITIONS.md` gates:
  * `mini_y_near_limit`: `n_br_int >= 5`, `br_int_f4 <= 0.10`, `br_int_|D'| >= 0.95`, `recomb_frac_int <= 0.02`, `ab_frac <= 0.005`, and `0` recurring `>= 5`-copy internal crossover clusters.
  * `mini_x`: outside `mini_y_near_limit` with `win_f4 <= 0.784` (calibrated autosomal background median).
  * `broad_window`: `win_f4 > 0.784` (flagged `local_branch_island = True` when `n_br_int >= 5` and `recomb_frac_int <= 0.05`).

### Layer 2 — Outgroup rooting, archaic origin, age polarity, and intermediates
* Validate Ensembl GRCh37 `e71` EPO against `Chimp.REF == Gorilla.REF` across all queried 1240K transversions (`concordance >= 0.99` gate).
* Run `score_evolutionary_polarity` (donor-clustered permutations `n_perm = 1000`, `archaic_status`, `split_topology`, convergent 3-clock `age_polarity`), `classify_intermediate_haplotype` on all recurring (`>= 5` living copies) intermediate clusters, and `synthesize_family_closure` uniformly across all `101` primary loci (`+ 1` companion).

### Layer 3 — Prehistoric spatiotemporal divergence & trajectory profiling (controlled)
* Across `13,153`-genome 45-panel Atlas component representatives (using reviewed burial dates and `6` epochs × `MACRO_REGIONS`) and `4,909` unrelated non-reserve Akbari `test` captures:
  * **Within-epoch geographic divergence test:** Stratified Pearson $\chi^2$ across macro-regions within each epoch (`n_perm = 2000` within-epoch label permutations), globally Holm-adjusted (`<= 0.05`) across all testable loci, testing whether Branch A and Branch B genuinely partitioned geographic regions within the *same* prehistoric periods.
  * **Within-region temporal shift test:** Stratified date shift between Branch A and Branch B strictly within each macro-region (`n_perm = 2000` within-region permutations), globally Holm-adjusted (`<= 0.05`), plus `5` global within-region date-shuffled null replays.
  * Record earliest dated carriers (`genetic_id`, country, macro-region, reviewed `mean_ce`), forced ancient diploid earliest rival-excluded dates (`101`-genome panel), and Akbari Stage C first-degree Mendelian transmissions.

### Layer 4 — Systematic ancient-to-modern exact multi-marker survival & functional context
* Match dated `partial`-UDG non-reserve Akbari captures (`>= 10` observed aligned branch markers, `>= 50%` coverage when `L <= 20`, `0` mismatches to living `1000G` haplotypes with `>= 2` living copies) AND forced `101`-genome ancient diploids (`>= 5` homozygous/forced aligned sites, `0` conflicts) against living `1000G` haplotype classes (`A_intact`, `B_intact`, `ancestral_trunk_precursor`, `single_crossover_recombinant`, `spatial_partial_or_clipped`, `mutational_nested_precursor`, `mosaic_or_third_lineage`).
* Record exact `n_obs / L`, living copy count, living superpopulations, class unanimity, and compound-heterozygote false-match probability upper bound (`0.5^n_obs`) for every ancient-to-modern match, separating intact branch survivals from earliest dated recombinant/intermediate survivals.
* Annotate every locus with overlapping protein-coding RefSeq genes (`ncbiRefSeq.txt.gz`, `NM_` spans and coding exon overlaps) and cross-links to `audits/archaic_supplement.json` and `audits/sweeps.json`.

## Verification, determinism, and outputs

* Pure model logic in `pattern_atlas/models/historical_biographies.py` with planted-truth synthetic unit tests in `tests/test_historical_biographies.py` under `-W error`, alongside `tests/test_architecture.py` and `verify.py`.
* Deterministic execution on compute host (`OPENBLAS_NUM_THREADS=1`, byte-identical serial vs. parallel check on `chr21` and `chr22`).
* Outputs:
  * Compact ledger: `audits/historical_biographies.json`
  * Compact tables: `audits/historical_biographies_catalog.tsv` (`101` primary + `1` companion), `audits/historical_biographies_spatiotemporal.tsv`, `audits/historical_biographies_survival.tsv`, `work/archives/historical-biographies/stage_e_densification_markers.tsv.gz` (archived)
  * Compressed archive outside Git: `work/archives/historical-biographies/historical_biographies_detail.json.gz`
  * Standalone stdlib verifier: `audits/verify_historical_biographies.py`
  * Report with individual standout family biographies: `audits/HISTORICAL_BIOGRAPHIES.md`
