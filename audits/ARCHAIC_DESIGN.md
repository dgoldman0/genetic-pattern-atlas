# Archaic Hominin and Ancestral Outgroup Patterns in the Genetic Pattern Atlas: Pre-Registered Design

## Scientific question and disclosure of prior inspections

The frozen `atlas-catalog` (`91f503e7`, `13,152` dated humans) discovers recurring local allele combinations on `1240K` autosomal transversions without using archaic hominins or great-ape outgroups. Earlier studies showed that canonical archaic-introgression loci enrich strongly in `K = 2` bridged rare clusters (`SWEEPS.md`: `6.24×`, `p = 0.002`), that `43/47` geography-free predictive mini-Y cores reflect deep pre-LGM or Sub-Saharan African sharing (`Study 91`), and that three downstream *TMEM247* variants co-travel with the Denisovan-derived *EPAS1* core across five millennia on the Tibetan Plateau (`adna-cross-site-kinship/paper2/epas1`) while leaving open whether those downstream sites themselves occur in archaic genomes.

Archaic hominins do not belong in `genetic-networks` (which models recent human pedigrees and IBD segments), nor should they be mixed into human `catalog`, `reference`, or `LOCO PCA` fitting. Instead, attaching archaic hominins and ancestral outgroups as a **strictly read-only analytical layer** over `atlas-catalog`—paired with a **separate companion archaic-guided discovery scan** lifting the `< 3%` / `< 5%` human MAF ceilings—addresses two questions:

1. **Module A1 (Archaic vs. ancestral classification of existing `atlas-catalog` patterns):** Across all `3,131` rare clusters, `47` admitted mini-Y cores, `67` diploid-resolved regional extensions, and `919` `local_combination`s, which patterns represent **derived archaic introgression** (Neanderthal, Denisovan, or shared archaic) versus **retained ancestral polymorphism (incomplete lineage sorting, ILS)**, **modern-human derived variation**, or **archaic–modern composites**?
2. **Module A2 (22-autosome companion archaic-guided haplotype discovery across MAF `0.5%–50%`):** Lifting the human rarity ceiling (`< 3%` in `atlas-catalog`, `< 5%` in `MINI_Y_SURVEY`) using archaic-derived transversions, how many replicating introgressed haplotypes exist in held-out ancient humans (`LOCO PC1..PC10`-adjusted and `non-SSA`) after strictly controlling for `1240K` archaic-admixture bait ascertainment and marker spacing?

### Disclosure of prior feasibility inspections

Before pre-registering this design, a read-only pilot extracted the `17` archaic rows (`13` unique individuals) + `Chimp.REF` + `Gorilla.REF` from the pinned AADR v66.p1 `2M.geno.zst` matrix, verified orientation (`100.000%` on `Ust_Ishim.DG`) and replicate concordance (`>= 99.978%` `.DG` vs. `_snpAD.DG`), inspected *EPAS1–TMEM247*, `47` mini-Y cores, `3,131` rare clusters, and ran a 4-chromosome (`chr 2, 9, 12, 22`) Tier 1 discovery pilot. That pilot revealed: (i) an AADR `2M` coverage split (`Chagyrskaya8.DG` `90.2%` and `Denisova25.SG` `90.1%` vs. `41.4%–45.2%` on `Altai`, `Vindija`, `Denisova3`, `Chimp`, and `Gorilla`); (ii) `455/956` (`47.6%`) Tier 1 archaic-derived TVs sitting in `MAF 5%–50%`; (iii) `7/8` replicating `m >= 3` clusters on `chr 2, 9, 12` surviving both `non-SSA` and `LOCO PC1..PC10` (`r = +0.32..+0.56`, `0` overlapping `atlas-catalog`, vs. `0` on MAF-matched human controls); and (iv) measurable `1240K` archaic-bait density spikes (`>= p99`) at *IFIH1*, *SIPA1L2*, and *EPAS1*.

To prevent pilot peeking from biasing confirmatory inference:
- **Module A2's primary confirmatory test evaluates strictly the `18` completely unpeeked autosomes (`chr 1, 3–8, 10–11, 13–21`)** separately from the full `22`-autosome catalog.
- **Tier 2 (Ensembl GRCh37 e71 6-primate EPO ancestral polarization)** was completely uninspected during the pilot and enters here strictly after cross-validation against Tier 1 (`>= 99.0%` agreement on overlapping sites).

## Pinned public inputs, archaic tiers, and ancestral polarization

All computations run read-only without modifying `atlas-catalog` or `genetic-networks`:

| Input | Exact role | Provenance / Verification |
|---|---|---|
| `atlas-catalog` (`91f503e7...`) + release `5b5f6c49...` + bundle `8baa81f0...` | Frozen human catalog, splits, and `1240K` transversion grid | Verified by `load_catalog` pins |
| AADR v66.p1 `2M` matrix (`2M.geno.zst`, `.ind`, `.snp`, `.anno`) | Archaic & ape genotypes on exact `1,243,531`-SNP grid (`GRID = 8ded7425...`) | Same pinned inputs as `MINI_Y_DIPLOID`; exact `.snp` SHA-256 + `Ust_Ishim.DG` check |
| Ensembl Release 75 `homo_sapiens_ancestor_GRCh37_e71.tar.bz2` | Tier 2 GRCh37 6-primate EPO ancestral bases (`802,722,217` bytes) | Public EBI/Ensembl archive; SHA-256 + `>= 99.0%` Tier 1 concordance gate |
| Study 73 `all_rare_haplotypes.tsv`, Study 91 `core_triage.tsv`, `mini_y_cores.tsv` | Frozen regional, deep mini-Y, and extension definitions | Verified by SHA-256 in `archaic.json` |
| `SWEEPS.md` `88` external GRCh37 benchmark loci | Positive/negative calibration (`15` Tier A archaic, `32` sweeps, `3` balancing, `30` Tier B) | Exact coordinates from `audits/SWEEPS_DESIGN.md` |

### Deduplicated archaic panel (four explicit quality tiers)

Assay replicates (`AltaiNeanderthal_snpAD.DG`, `Denisova3_snpAD.DG`, `Denisova.SG`, `Chagyrskaya8.SG`) are verified for genotype concordance (`>= 99.0%`, `0` opposite homozygotes between `.DG` and `_snpAD.DG`) and excluded from scoring to prevent double-counting:
1. **`Core4` (`Pass` high-coverage diploid, `4` individuals):** `Denisova3.DG`, `AltaiNeanderthal.DG`, `Vindija.DG`, `Chagyrskaya8.DG`.
2. **`Ext4` (`Pass` / `PROVISIONAL_PASS` additional archaics, `4` individuals):** `Denisova11.SG` (F1 hybrid, `Pass`), `Denisova25.SG` (~185 kya Denisovan, `PROVISIONAL_PASS`, diploid `90.1%` TV coverage), `Mandrin_1600.WGC.SG` (Thorin, `Pass`), `Mezmaiskaya1.SG` (`Pass`).
3. **`Sens5` (`Questionable` late Neanderthals, `5` individuals — sensitivity only, excluded from primary discovery):** `Goyet_final.SG`, `Les_Cottes_final.SG`, `Mezmaiskaya2_final.SG`, `VindijaG1_final.SG`, `Spy_final.SG`.
4. **`Outgroup2` (`Pass` ape references):** `Chimp.REF`, `Gorilla.REF`.

### Two-tier ancestral polarization (always reported separately)

- **Tier 1 (`ape_strict`, zero external downloads):** Unmasked autosomal transversions where `Chimp.REF` and `Gorilla.REF` are both homozygous and identical (`122,354` sites).
- **Tier 2 (`epo_e71_highconf`, Ensembl GRCh37 e71 EPO):** Unmasked autosomal transversions carrying an **uppercase** (`A`, `C`, `G`, or `T`, Ensembl high-confidence 6-primate consensus) ancestral base matching one of the two `.snp` alleles (excluding sites where Tier 1 `Chimp == Gorilla` disagrees with EPO, if any; cross-tier concordance is audited and gated at `>= 99.0%` before Tier 2 scoring!). Tier 2 expands ancestral polarization to the `~90%` of `1240K` transversions covered by `Chagyrskaya8.DG` and `Denisova25.SG`.

At any polarized site, the **derived allele** $d \in \{0, 1\}$ (in `single_draws` coding) opposes the ancestral base. A site is **`archaic_derived`** if:
1. $d$ is carried (`dosage >= 1`) by at least one primary archaic (`Core4` + `Denisova25.SG`, with `Core4`-only logged as a strict sensitivity check),
2. $p_{\text{SSA}}(d) < 0.01$ (computed on `Sub-Saharan African` catalog/reference individuals with `>= 20` observed calls; `< 0.02` sensitivity logged), and
3. $p_{\text{ref}}(d) \in [0.005, 0.50]$ in human `reference` (`2,069` individuals).
Sites are partitioned by archaic lineage into `neanderthal_only` (`Altai`/`Vindija`/`Chagyrskaya8`, absent in `Denisova3`/`Denisova25`), `denisovan_only` (`Denisova3`/`Denisova25`, absent in all three Neanderthals), and `shared_archaic` (present in both), explicitly tracking whether a site was callable in both lineages (`both_lineages_callable`) so missingness in `Denisova3`/`Altai`/`Vindija` on non-HO Tier 2 sites is never mistaken for absence!

## Module A1 — Archaic and ancestral annotation of frozen `atlas-catalog`

Score every existing `atlas-catalog` rare cluster (`3,131`, including `452` Study 73 regional states and `123` Tier-1), all `47` admitted mini-Y cores, all `67` diploid-resolved regional extensions, and all `919` unmasked `local_combination`s (via each combination's constituent `short_ld` template consensus minor alleles on `Tier 1` and `Tier 2` separately):
- **Pattern classes:** `archaic_derived_neanderthal`, `archaic_derived_denisovan`, `archaic_derived_shared`, `mixed_archaic_composite` (combining `>= 1` low-SSA derived archaic allele with modern-derived or ancestral alleles), `ancestral_retained_ils` (`>= 50%` polarized minor alleles match ancestral base), `deep_archaic_ssa_shared`, `modern_human_derived`, and `unpolarized`.
- **Diploid single-copy verification:** For every archaic individual in `Core4` and `Ext4`, test exact single-copy carriage (`possible`: all observed markers carry `>= 1` copy of the pattern's minor allele with `>= 50%` sites called; `forced`: `possible` AND all markers called AND `<= 1` heterozygous site).
- **Controls (Module A1, $\alpha_{\text{A1}} = 0.025$):**
  1. **MAF- and chromosome-matched shuffled-allele null (`200` draws)** on `m >= 3` rare clusters, testing excess `archaic_derived` and `forced` single-copy archaic clusters (`p <= 0.005`).
  2. **Bait-ascertainment-controlled stratified enrichment (`999` draws across `500 kb` bins):** Stratify every `500 kb` autosomal bin by `(pericentromeric, all_tv_density_quintile, archaic_derived_tv_density_bin, cm_per_mb_quintile)` to test whether `atlas-catalog` archaic-derived clusters enrich at Tier A archaic loci *even after holding local `1240K` archaic-derived transversion density fixed*.
  3. **Worked locus dossiers:** Full Tier 1 + Tier 2 site-level records for *EPAS1–TMEM247* (`rcl_25978aeb469536e4`, resolving all `20` sites including `46690452`, `46693993`, `46724022`, `46863851`), *GPHN* (`rcl_8e72de4066a9e2c3`), Karasuk-3 `chr12` (`core_c4172644873ca7c3827b`), all `3` diffuse mini-Y cores, and all `15` Tier A archaic loci.

## Module A2 — 22-autosome companion archaic-guided haplotype discovery (MAF `0.5%–50%`)

Run strictly read-only on frozen splits, **never modifying `atlas-catalog`**:
- **Discovery strictly on `catalog` (`8,273` people):** Across all candidate `archaic_derived` transversions (`p_SSA < 0.01`, `p_ref in [0.005, 0.50]`, separately for **Tier 1** and **Tier 1+2**), test every intra-chromosomal pair separated by `1 kb <= delta_bp <= 500 kb` and `delta_cm <= 0.5 cM`. Retain pairs achieving replicated positive correlation `z >= 4.0` (`n_both >= 50`, `a11 >= 5`) in **both** disjoint site halves (`cat_h1`, `cat_h2`), and group retained pairs into connected components with `m >= 3` markers.
- **Strict out-of-sample replication (`held_all`, `3,915` family reps; plus strict `fit_only` check):**
  - Partition each discovered cluster's sorted markers into disjoint even (`E`) and odd (`O`) halves, fit `fit_rare_cluster(..., max_k=1)` strictly on `catalog`, and score held-out carrier posteriors.
  - Fit `LOCO PC1..PC10` strictly on `reference` (`2,069`) and residualize each half's carrier posterior on `[1, LOCO PC1..PC10, global_call_rate]` fitted strictly on `catalog` connected-component representatives.
  - **Replication gate per cluster:** Require `n_held_both >= 50`, held-out `non-SSA` `LOCO PC1..PC10`-adjusted cross-half correlation $r_{\text{PC10,nonSSA}} \ge 0.30$ with two-sided analytical/permutation $p \le 0.001$ AND positive direction in `fit_only` (`r_fit_pc10 > 0`).
- **Two matched negative controls (explicitly controlling for `1240K` archaic-admixture bait ascertainment!):**
  1. **`Ctrl 1 (MAF-matched human-derived SNPs)`:** On each chromosome, select a 1:1 MAF-matched set of `human_derived` (`p_SSA < 0.01`, `0` archaic copies in `Core4` + `Ext4`) transversions and run the identical discovery and held-out replication pipeline.
  2. **`Ctrl 2 (Pair-spacing + MAF + local-density matched human-derived pairs)`:** For every candidate archaic-derived pair $(i, j)$ tested within `<= 0.5 cM`, match a non-archaic `human_derived` pair $(i', j')$ on the same chromosome with `|log(bp_dist'/bp_dist)| <= 0.25`, `|cm_dist' - cm_dist| <= 0.05 cM`, and matched mean MAF (`|maf' - maf| <= 0.02`). Comparing the 2-half `z >= 4.0` pass rate and held-out `PC10_nonSSA_r` between archaic-derived pairs and spacing-matched human-derived pairs completely removes `1240K` spatial bait-clustering bias!
- **Explicit bait-density and novelty accounting:** Report every replicating discovered haplotype stratified by:
  - **Unpeeked confirmatory `18` autosomes (`chr 1, 3–8, 10–11, 13–21`)** vs. full `22` autosomes,
  - **MAF band:** `< 3%`, `3%–5%`, and **`>= 5%` new regime** (missed by `atlas-catalog` and `MINI_Y_SURVEY`),
  - **Existing catalog overlap:** zero overlap vs. overlap with `rare_pair`, `local_combination`, or `mini_y_cores`,
  - **`1240K` bait-density tier:** normal (`<= p90` local `500 kb` `arch_derived_tv`) vs. elevated (`> p90` bait-enriched bins),
  - **Lineage & ancient time/geography:** Neanderthal vs. Denisovan vs. shared archaic, `diploid` archaic `forced` single-copy confirmation, regional peak `pi_EM`, and earliest/latest held-out confident carriers (checking IUP humans such as `Ust_Ishim`, `Zlatý kůň`, `Ranis`, `Bacho Kiro`, `Tianyuan`).

### Pre-registered decision gates (Module A2, $\alpha_{\text{A2}} = 0.025$)

- **Gate A2a (Unpeeked `18`-autosome archaic-guided discovery excess):** On the `18` unpeeked autosomes (evaluated separately on Tier 1 and Tier 1+2), archaic-derived pairs must exceed spacing-matched `Ctrl 2` pairs in 2-half replication rate (`Fisher/paired bootstrap p <= 0.005`), and replicating `m >= 3` archaic clusters (`r_PC10_nonSSA >= 0.30`) must exceed `Ctrl 1` (`p <= 0.005`), including positive replicating discoveries inside **normal-bait-density (`<= p90`) bins** and inside the **`>= 5%` new MAF regime** with zero existing `atlas-catalog` overlap.
- **Gate A2b (Tier 2 EPO validation gate):** Ensembl GRCh37 e71 uppercase ancestral bases must agree with Tier 1 `Chimp == Gorilla` on `>= 99.0%` of overlapping autosomal transversions before Tier 2 discoveries are admitted.

## Synthetic truth verification, determinism, and stopping rule

1. **Planted-truth unit tests (`tests/test_archaic.py`) before empirical scoring (all run under `-W error`):**
   - **Test 1 (Archaic derived vs. retained ancestral ILS):** Planted clusters matching Neanderthal + Chimp/Gorilla classify as `ancestral_retained_ils` (NOT archaic introgression), while clusters opposing Chimp/Gorilla with `p_SSA < 0.01` classify cleanly as `archaic_derived_{neanderthal,denisovan,shared}`.
   - **Test 2 (Composite & single-copy diploid `forced` logic):** Planted composite archaic+modern cluster classifies as `mixed_archaic_composite`; diploid archaic with `<= 1` het triggers `forced == True`, while `>= 2` hets gives `possible == True, forced == False`.
   - **Test 3 (Missing-lineage guard):** On a Tier 2 site where `Denisova3` is missing (`-1`) and `Chagyrskaya8` is called (`2`), lineage assignment explicitly flags `both_lineages_callable == False` unless `Denisova25` is also called.
   - **Test 4 (Companion discovery & spacing-matched control):** Planted `MAF = 12%` archaic-derived `4`-marker introgressed haplotype on synthetic ancient data passes 2-half `z >= 4.0` discovery and `LOCO PC`-adjusted held-out replication while unlinked spacing-matched control pairs stay null.
   - **Test 5 (Tier 1 vs. Tier 2 EPO concordance gate):** Mismatched synthetic ancestral table (`< 99%` agreement) raises a hard validation error.
2. **Determinism & compute discipline:** Run with `OPENBLAS_NUM_THREADS=1`, `nice -n 15`, worker pool across chromosomes `1–22`, and verify byte-identical per-chromosome canonical JSON by re-scoring `chr 21, 22` serially in-process before freeing loaded arrays (`serial_determinism.all_byte_identical == true`).
3. **Stopping rule:** Stop after one complete verified 22-autosome run (both Tier 1 and Tier 1+2), determinism check, and standalone stdlib-only recount (`audits/verify_archaic.py`). Embed the SHA-256 of this design file and all pinned inputs in `audits/archaic.json`.
