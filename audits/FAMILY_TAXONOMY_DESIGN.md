# Pattern-Family Taxonomy and Transition-Aware Modern Phased Alignment (Step 2)

## Primary questions

1. **Exact allele-level unification of catalog patterns into branched families:** Across all `101` anciently replicated branched loci (`71` Akbari-replicated Tier 2B loci from [AKBARI_BRANCHES.md](AKBARI_BRANCHES.md) and [AKBARI_FAMILIES.md](AKBARI_FAMILIES.md) plus `30` novel reverse-direction site-dated loci from [AKBARI_DISCOVERY.md](AKBARI_DISCOVERY.md); `136` definitions total, alongside the `2` reserve-ready Akbari-internal candidates), which previously catalogued intact Tier 1 cores ([MINI_Y_FAMILIES.md](MINI_Y_FAMILIES.md)) map by **exact marker position and allele state** into the shared core, strictly onto Branch A, strictly onto Branch B, or across both branches as a single-template composite? Specifically, how many branched loci unify two distinct previously catalogued cores onto rival branches sharing a core allele, and how many account for all distinguishing markers of both branches?
2. **Physical single-copy linkage and branch separation across densified markers (`71` Tier 2B loci, including `44` previously unaligned):** Extending modern phased alignment ([phase3.py](../pattern_atlas/adapters/phase3.py)) to include strand-unambiguous transitions (`A/G`, `C/T`) alongside non-palindromic transversions (`A/C`, `G/T`) on the checksummed 1000 Genomes Phase 3 1240K reference (`1,399` trio-screened donors, `2,798` phased chromosomes), do Stage D's `3,126` non-palindromic branch-distinguishing markers (`485` TVs + `2,641` `partial`-UDG transitions, including `±100 kb` flanks) physically co-segregate in *cis* on single chromosome copies?
3. **Physical resolution of the `44` previously unaligned loci, recombination boundaries, and intermediate/ancestral haplotypes:** How many of the `44` previously unaligned loci—including all `6` previously unaligned doubly-validated loci (notably `1-ba496115` on `chr1:101.44–101.65 Mb`) and the Denisovan-companion `chr1:31.06–31.20 Mb` locus—align on non-palindromic markers and separate into intact living `Branch A` and `Branch B` chromosome copies (`>= 85%` branch-allele match)? Where do single-crossover spatial `A↔B` recombinants occur, and do unexplained core-positive carriers reflect conserved living third/ancestral haplotypes or recombination?

## Frozen inputs and governance (`0` reserve spent)

* **Zero Akbari reserve access (`reserve_spent = 0`):** This study uses strictly the frozen public catalog ledgers, Stage B/D/E replication tables, and living Phase 3 reference chromosomes. No Akbari reserve genotypes are accessed.
* **Pinned inputs:**
  * `MINI_Y_FAMILIES` union ledger (`mini_y_families_admitted.json.gz`, `a7e31e77...`),
  * Stage B/D replicated locus table ([branch_densification_loci.tsv](branch_densification_loci.tsv)) and archived Stage D marker ledger (`work/archives/branch-densification/densification_markers.tsv.gz`),
  * Reconciled Stage E reverse-discovery ledger (`work/archives/akbari-discovery/akbari_discovery_ledger.json.gz`),
  * Pinned historical 1240K map (`markers.snp`, `8ded7425...`) and native Akbari map (`akbari_2026_v4_1240k.snp`, `1189e253...`),
  * Checksummed 1000 Genomes Phase 3 1240K reference (`phase3.MANIFEST = 97fd2c72...`, `1,399` trio-screened living donors = `2,798` phased chromosomes, `population.tsv` superpopulations `EUR`, `SAS`, `EAS`, `AMR`, `AFR`).

## Methods, polarity checks, and controls

1. **Exact allele-level taxonomy (`pattern_atlas/models/family_taxonomy.py`):**
   Compare every branched definition (`core`, `ext_a`, `ext_b`) against all overlapping `MINI_Y_FAMILIES` Tier 1 cores (`clear` + `coldspot`, `AB|real` and `BA|real` union) by exact `(col, allele_state)` identity on the shared 1240K reference-minor orientation. Record `core_exact`, `branch_a_exact` / `branch_a_overlapping`, `branch_b_exact` / `branch_b_overlapping`, `composite_ab`, and `core_conflict` relations, and compute the exact fraction of branched loci uniting distinct prior cores onto rival branches (and covering all `ext_a` and `ext_b` markers).
2. **Transition-aware Phase 3 alignment and mandatory polarity checks:**
   Align all non-palindromic markers (`A/C`, `G/T`, `A/G`, `C/T`; strictly excluding palindromic `A/T` and `C/G`) against `ref/chr1.hdf5..chr22.hdf5` matching exact GRCh37 position and forward-strand `(REF, ALT)` allele pair without strand guessing. Verify three independent polarity guards before accepting any summary:
   * Classic Phase 3 TV polarity self-checks across all `2,798` phased chromosomes (`core_b70860c375c8b0c621c0 == 265`, matching `134 + 131` in `survey-5011b02`; `core_b81a32884080e788d146 == 272`, matching `120 + 152`),
   * Direct sign concordance between Stage D's `A`-favored densified markers and exact original `C+A+~B` vs. `C+B+~A` living chromosomes across all loci whose original defining markers align (`median f_A(orig A) > median f_A(orig B)`), and
   * Exact within-locus sign-flip permutation test (`400` random marker sign flips preserving all underlying pairwise LD magnitudes) testing whether Stage D's signed pairwise LD coherence (`mean_signed_r`), interior-to-flank coherence (`int_flank_mean_r`), and TV-to-Ti coherence (`tv_ti_mean_r`) exceed random marker-sign orientation.
3. **Physical haplotype classification on `2,798` phased chromosomes:**
   For every aligned densified locus (`>= 5` aligned non-palindromic Stage D markers; also recording `1–4`-marker loci transparently):
   * `branch_a_intact`: chromosome matches `>= 85%` of aligned Stage D markers in Branch A orientation (`f_A >= 0.85`).
   * `branch_b_intact`: chromosome matches `>= 85%` in Branch B orientation (`f_A <= 0.15`).
   * `recombinant_ab`: intermediate chromosome (`0.15 < f_A < 0.85`) admitting a spatial split `k` (`>= 3` markers on each side, or `>= 2` when `L < 8`) where one flank matches `>= 85%` Branch A and the opposite flank matches `>= 85%` Branch B; record exact breakpoint intervals `[bp_{k-1}, bp_k]`.
   * `intermediate_other`: remaining intermediate chromosomes, clustered by exact bit-string to surface recurring conserved ancestral or third-branch haplotypes (`>= 20` copies) and their `EUR` vs. non-`EUR` superpopulation composition.

## Pre-scoring tests, determinism, and outputs

* **Synthetic unit tests (`tests/test_family_taxonomy.py`):** Verify exact allele-level unification vs. allele conflict rejection, planted `Branch A` / `Branch B` / spatial recombinant / conserved third-branch separation, exact breakpoint recovery, and null sign-flip rejection on unlinked markers.
* **Determinism:** Run with `OPENBLAS_NUM_THREADS=1` and verify byte-identical canonical per-chromosome JSON between multi-worker and serial in-process scoring on chromosomes `21` and `22`.
* **Outputs:** Compact summary (`audits/family_taxonomy.json`), unified locus taxonomy and phased anatomy table (`audits/family_taxonomy_loci.tsv`), exact core-to-branch link table (`audits/family_core_links.tsv`), compressed full per-locus haplotype & breakpoint archive outside Git (`work/archives/family-taxonomy/phased_anatomy.json.gz`), standalone verifier (`audits/verify_family_taxonomy.py`), and report (`audits/FAMILY_TAXONOMY.md`).
