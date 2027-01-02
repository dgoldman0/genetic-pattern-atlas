# Tier A Evolutionary-Order Rooting and Closed Pattern Biographies

## Primary questions

Across the highest-evidence anciently replicated branched autosomal lineage families, what historical statements can be closed now by integrating ancestral outgroup rooting, archaic hominin polarization, dense transition-aware modern phased haplotypes, high-coverage ancient diploids, familial co-segregation, and site-dated ancient chronologies—and what can be resolved about **evolutionary order** (which forms descend from which, how recurring partial/intermediate configurations arose, and which sub-branch or flanking-breakup transitions occurred inside the Holocene)?

Specifically, for each family we evaluate five ordered questions:

1. **Outgroup & archaic rooting (Layer 1):** Polarizing all original defining markers and all Stage D densified native-map transversions and `partial`-UDG transitions via Ensembl GRCh37 `e71` 6-primate EPO ancestral states (cross-validated against homozygous `Chimp.REF == Gorilla.REF`) and `8` sequenced archaic hominins, is the shared core itself a **derived synapomorphy** (`core_der_frac >= 0.50`) or a retained ancestral background, and is either branch **archaic-introgressed** (`>= 2` low-`AFR` archaic-derived markers)?
2. **Branching topology and relative age (Layer 2):** Separating topology from clonal age across `2,798` living phased chromosomes (`1,399` trio-screened 1000 Genomes Phase 3 donors):
   - **Topology (`split_topology`):** Do both branches accumulate branch-private derived alleles off a shared trunk (`bifurcating_sisters`: `n_priv_der_A >= 2` and `n_priv_der_B >= 2`), or does one branch sit nested inside the other (`nested_A_from_B` / `nested_B_from_A`)?
   - **Relative clonal age (`age_polarity`):** Do three independent clocks—outgroup derived burden (`Δ_der`), within-branch haplotype diversity / monomorphism (`π` and `top1_share`, donor-clustered permutation), and African root share (`AFR_share`, Fisher exact)—converge on one sister as a younger clonal expansion (`>= 2 / 3` clocks agreeing with `0` contradicting), or do both sisters reflect deep diversified lineages?
3. **Origin of recurring partial and intermediate forms (Layer 3):** Across every recurring non-canonical living haplotype cluster (`>= 5` copies in Phase 3) and forced ancient diploid intermediate (`C_strict_zero`, `C_neither_full`, and partial-branch forms), does outgroup polarization + spatial contiguity (`runs` permutation test across ordered branch-private derived markers) classify each form as:
   - `ancestral_trunk_precursor` (`<= 15%` of A-private and `<= 15%` of B-private derived alleles),
   - `mutational_nested_precursor` (`>= 2` derived alleles of one branch, `<= 10%` of the rival branch, spatially interspersed with `n_runs >= 4` and non-contiguous `runs_p > 0.05`),
   - `single_crossover_recombinant` (`A↔B` or `Branch↔Ancestral` spatial switch with `>= 85%` purity on both sides and `runs_p <= 0.05`),
   - `spatial_partial_or_clipped` (contiguous prefix/suffix of one branch, `n_runs == 2`, `<= 10%` rival derived alleles, distinguishing localized end-truncation from mutational interspersal), or
   - `mosaic_or_third_lineage` (conserved multi-site non-recombinant intermediate carrying neither simple crossover nor pure ancestral trunk)?
4. **Ancient chronology, physical diploids, compound-het controls, and Holocene dynamics (Layer 4):**
   - **Physical antiquity & chronology:** Site-dated 45-panel Atlas (`8,586` components, branch-marker-required and complete-branch separately), non-reserve Akbari (`4,909` test reps), forced single-copy (`CERTAIN`) and `POSSIBLE` placements in `101` high-coverage ancient diploids (`ce98b233...`), and Stage C Akbari nuclear trio / parent-offspring co-segregation (`akbari_branch_transmissions.tsv`).
   - **Pseudohaploid compound-heterozygote baseline:** Compare observed ancient pseudohaploid `C+A+B` and `C+~A+~B` draws against exact expectations from diploid `A/B` heterozygotes under observed ancient branch frequencies (Poisson `p`).
   - **Test 4A — Holocene sub-clade emergence:** Where living Phase 3 separates a branch into `>= 2` major sub-clades (`>= 10%` of branch, `>= 10` copies each, differing at `>= 3` aligned Stage D markers), classify `partial`-UDG non-reserve Akbari carriers via multi-template matching (preserving ties; requiring `>= 10` unambiguous carriers per sub-clade across `>= 2` dates) and test date differences by within-region stratified permutation (`2,000` draws, two-sided, Holm-adjusted across all testable pairs at `alpha = 0.05`).
   - **Test 4B — Holocene flanking breakdown (ancient EHH decay):** On loci with `>= 3` interior and `>= 3` flanking (`±100 kb`) aligned markers and `>= 20` interior-assigned (`f_int >= 0.85` or `<= 0.15`, `>= 5` observed interior sites, zero flanking sites used in assignment) `partial`-UDG non-reserve Akbari carriers spanning `>= 1,500` years, test whether flanking consensus concordance declines with time (`mean_ce`) via within-region date permutation (`2,000` draws, one-sided negative slope, Holm-adjusted across all testable locus-branch pairs at `alpha = 0.05`).
   - **Test 4C — Calibrated sparse carrier rescue:** Fit Stage D marker models on disjoint `Role 0` and LD temperature `tau` on `Role 1` (`partial`-UDG non-reserve Akbari), scoring defining-incomplete captures (`0` defining markers used) at calibrated posteriors `P >= 0.50` and `P >= 0.80` with strict partial-defining concordance QC.
5. **Per-family closure status (Layer 5):** Assign each family an explicit, machine-auditable biography record separating **closed historical findings**, **rejected explanations**, and **specific remaining uncertainties** (identifying any Holm-passing Holocene candidate eligible for a future single pre-registered reserve check).

## Frozen cohort definition (`30` Primary Tier A + `2` Continuity Companions)

Cohort selection depends strictly on pre-existing non-chronological criteria (zero temporal peeking):

* **Primary Cohort (`primary_30`):** Every Stage D densified Tier 2B locus in `audits/branch_densification_loci.tsv` satisfying `any_both == 1` (doubly validated on both prediction and competition in Akbari, `10` loci) **or** `any_diploid_both == 1` (forced ancient diploid evidence on both competing branches, `21` loci; overlap `1-ba496115` → **`30` unique loci**). Includes `4` coldspot loci (`chr5:92.2 Mb`, `chr11:84.8 Mb`, `chr14:43.5 Mb`, `chr17:3.9 Mb`) and `4` of the `5` regions from `BRANCH_CONFIGURATIONS.md` (`7-bfc92a73`, `10-86420f36`, `11-d4a69907`, `16-bea74c39`). The **`26`-locus dense subset** (`p3_aligned_markers >= 20`, `dense_ge20_26`) is reported alongside `primary_30` in all aggregate summaries.
* **Continuity Companions (`companions_2`, reported separately from `primary_30`):**
  1. `1-66002b23` (`chr1:198,071,724–198,544,313`, `br_66002b236f45fdd15809`, `26`-marker native / `19`-marker extended grid from `BRANCH_CONFIGURATIONS.md`, evaluating the evolutionary polarity of the `-6160` BCE partial-A configuration).
  2. `20-61833610` / `20-3f91f318` (`chr20:9,074,304–9,576,620`, Stage E unified flagship from `FLAGSHIP_BIOGRAPHIES.md`, evaluating outgroup polarity of its Eurasian Branch A vs. African+Eurasian Branch B).

## Frozen inputs and governance (`reserve_spent = 0`)

* **Zero reserve access (`reserve_spent = 0`):** All `1,637` Akbari reserve groups (`2,023` individuals) remain strictly untouched.
* **Pinned read-only inputs (verified by SHA-256 before scoring):**
  * Frozen 45-panel Atlas (`91f503e7...`, `5b5f6c49...`, `8baa81f0...`, `markers.snp` `8ded7425...`),
  * `MINI_Y_FAMILIES` union ledger (`a7e31e77...`), Stage D `densification_markers.tsv.gz`, Stage E `akbari_discovery_ledger.json.gz`,
  * Ensembl Release 75 GRCh37 6-primate EPO ancestral archive (`homo_sapiens_ancestor_GRCh37_e71.tar.bz2`, SHA-256 `5ec0d8bb169ea820f737492ee07e9a3d07063c0e4bc1449e65cc5588043e5a0f`),
  * Pinned AADR v66.p1 `2M` archaic + ape genotype cache (`archaic_panel.npz`, `GRID = 8ded7425...`),
  * Prepared `101` ancient diploids (`diploid-6116618/prepared`, manifest `ce98b233...`),
  * Checksummed 1000 Genomes Phase 3 1240K HDF5 (`phase3.MANIFEST = 97fd2c72...`, `1,399` trio-screened donors = `2,798` phased chromosomes),
  * Akbari native v4.0 TGENO (`1189e253...`), `akbari_1240k` intake (`f180b647...`), `partition.tsv` (`b2bfe54e...`), `people.tsv` (`f6a1a682...`), Stage C `first_degree_pairs.tsv.gz` (`c95208f0...`), `audits/akbari_branch_transmissions.tsv`, `audits/family_taxonomy_loci.tsv`, and `audits/branch_configurations.json`.

## Controls, calibration, and determinism

* **EPO-vs.-great-ape gate:** Overlapping 1240K transversions across all `32` loci must clear `>= 99.0%` concordance between Ensembl `e71` uppercase bases and homozygous `Chimp.REF == Gorilla.REF`; any discordant site is masked (`-1`).
* **Phase 3 orientation guard:** Every Stage D locus with aligned original defining markers must maintain `median f_A(orig A) > median f_A(orig B)` (`100%` polarity concordance).
* **Shuffled controls on Holocene tests (Tests 4A & 4B):** Alongside within-region permutation `p`-values and Holm adjustment, run `5` full-cohort within-region date-permuted null replays across all testable loci and report empirical null admissions at `Holm <= 0.05`.
* **Synthetic unit tests (`tests/test_evolutionary_order.py`):** Planted-truth synthetic verification of all polarity topologies, intermediate classifications, exact runs/contiguity test, compound-het baselines, and Holocene permutation tests under `-W error` before empirical scoring, alongside `tests/test_architecture.py` and `verify.py`.
* **Worker-count determinism:** Run with `OPENBLAS_NUM_THREADS=1` and verify byte-identical canonical JSON digests between parallel execution and serial in-process re-scoring on chromosomes `21` and `22` (`loc_69_c21_41891665`, `loc_71_c22_46614274`).
* **Outputs:**
  * Compact ledger: `audits/evolutionary_biographies.json`
  * Compact tables: `audits/evolutionary_biographies_summary.tsv`, `audits/evolutionary_biographies_haplotypes.tsv`, `audits/evolutionary_biographies_chronology.tsv`
  * Full compressed per-marker/per-cluster archive (outside Git): `work/archives/evolutionary-biographies/evolutionary_biographies_detail.json.gz`
  * Standalone standard-library verifier: `audits/verify_evolutionary_biographies.py`
  * Report: `audits/EVOLUTIONARY_BIOGRAPHIES.md`
