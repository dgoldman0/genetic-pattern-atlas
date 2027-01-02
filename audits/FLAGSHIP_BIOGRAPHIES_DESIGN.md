# Deep Pattern-Biography Pilot on Flagship Resolved Autosomal Families (Step 4)

## Primary questions

Applying the reconciled branch chronology (Step 1), exact catalog unification and transition-aware modern phased alignment (Step 2), and calibrated three-layer sparse recognition lens (Step 3) to four standout targets, what detailed internal structure, historical geography, temporal persistence, and evolutionary boundaries emerge?

1. **Flagship Family 1 — `1-ba496115` (`chr1:101,442,367–101,653,125`, `br_ba496115aed33b617053`):**
   * What are the exact living phased haplotype clusters across its `30` aligned Stage D densified markers and original defining markers across `2,798` phased chromosomes (`EUR`, `SAS`, `EAS`, `AMR`, `AFR`)?
   * Do the **`497` ancient Akbari core-positive / neither-branch (`C+~A+~B`) carriers** match the conserved living intermediate backbone (`147 / 167` living `C+~A+~B` chromosomes), split into hidden sub-branches, or reflect `A↔B` recombination near the `101.66 Mb` right-edge breakpoint?
   * What is the site-dated epoch × macro-region trajectory of `.A`, `.B`, and `C_neither` across the `8,586` 45-panel Atlas components (`2,642` sites), and how many additional sparse/incomplete Akbari non-reserve carriers are recovered under Step 3's three-layer calibrated profile (`measured individual` vs. `copy-gated kin-assisted` vs. `integrated family`, keeping each layer separate and counting connected components once)?
2. **Flagship Family 2 — `20-61833610` / `20-3f91f318` (`chr20:9,074,304–9,576,620`, Stage E novel unified family):**
   * How do the two formerly separate `MINI_Y_FAMILIES` cores (`core_1990d395` / `46a7e582` and `core_373b13ba` / `f9e2a9ea`, `0` joint living copies) sit inside the `18`-marker branched definition across living superpopulations, `101` high-coverage ancient diploids (`ce98b233...`), and the `8,586` site-dated Atlas components using corrected branch-marker-required chronology?
3. **Flagship Family 3 — `1-f7a37959` (`chr1:31,062,584–31,201,980`, Denisovan-companion branched locus, `br_f7a379599765996e8024`):**
   * How do Branch A (`360` living copies) and Branch B (`300` living copies, `0` `AB`) distribute across living superpopulations (`EUR`, `EAS`, `SAS`, `AMR`, `AFR`), ancient diploid copies (`ce98b233...`), dated Atlas epochs/macro-regions, and Akbari densified (`8` aligned markers) + reconciled PO co-segregation pairs?
4. **Flagship Candidate 4 — `core_d2aa7ce1340d6ebdfc98` (`chr1:238,286,612–238,357,976`, sole forced-diploid modern-absent core out of `236` zero-copy Phase 3 cores):**
   * Across `2,798` living phased chromosomes, what are the single-marker allele frequencies and every `(m - 1)` pair count across superpopulations—separating rare-allele loss from recombination decoupling?
   * Across all `8,586` site-dated Atlas components, `4,909` Akbari test reps, and `101` ancient diploids (`CERTAIN` vs. `POSSIBLE`), when and where did `core_d2aa7ce1340d6ebdfc98` occur, and did it persist past the Bronze Age?

## Frozen inputs and governance (`0` reserve spent)

* **Zero reserve access (`reserve_spent = 0`):** All `1,637` Akbari reserve groups (`2,023` people) remain completely untouched.
* **Pinned read-only inputs:**
  * Frozen 45-panel Atlas (`91f503e7...`, `5b5f6c49...`, `8baa81f0...`, `markers.snp` `8ded7425...`),
  * `MINI_Y_FAMILIES` union ledger (`a7e31e77...`),
  * Prepared `101` ancient diploids (`diploid-6116618/prepared`, `ce98b233...`),
  * Checksummed 1000 Genomes Phase 3 1240K HDF5 (`phase3.MANIFEST = 97fd2c72...`, `1,399` trio-screened donors = `2,798` phased chromosomes),
  * Akbari native v4.0 TGENO (`1189e253...`), `akbari_1240k` intake (`f180b647...`), `partition.tsv` (`b2bfe54e...`), `people.tsv` (`f6a1a682...`), reconciled Stage C `first_degree_pairs.tsv.gz` (`c95208f0...`), Stage D `densification_markers.tsv.gz`, and reconciled Stage E `akbari_discovery_ledger.json.gz`.

## Methods and interpretive boundaries

* **Branch-marker-required chronology:** Every ancient carrier count and date span requires `>= 1` observed core marker (zero core mismatches), `>= 1` observed target branch marker (zero branch mismatches), and zero matching rival-branch markers, reporting complete-branch (`all` core + branch observed) counts alongside branch-attributed counts.
* **Three-layer separation on sparse ancient carriers:** For densified families (`1-ba496115`, `1-f7a37959`), report measured defining-marker carriers, Layer 1 measured densified carriers (`<= 5%` FPR Role-1-calibrated threshold, zero defining markers required), Layer 2 copy-gated kin-assisted recoveries strictly on low-coverage/missing-defining-marker individuals (following Step 3's calibrated coverage boundary), and Layer 3 component-deduplicated family counts separately.
* **No overclaiming from modern absence or pseudohaploidy:** Absence in `2,798` Phase 3 chromosomes alone cannot prove extinction, and pseudohaploid matches remain distinct from ancient diploid `CERTAIN` single-copy placements.
* **Determinism & outputs:** Single-pass deterministic execution (`OPENBLAS_NUM_THREADS=1`, verified byte-identical across repeat run), producing `audits/flagship_biographies.json`, `audits/flagship_chronology.tsv`, `audits/flagship_haplotypes.tsv`, standalone verifier `audits/verify_flagship_biographies.py`, and report `audits/FLAGSHIP_BIOGRAPHIES.md`.
