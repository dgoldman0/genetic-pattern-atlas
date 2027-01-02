# Targeted Autosomal Recombination-Trough Search for Near-Clonal (`mini-Y`) Branched Families

Genuine near-clonal autosomal lineage families do exist on human autosomes, sitting inside compact recombination troughs that were invisible to earlier transversion-only genome scans. Unlocking damage-repaired transitions inside those suppressed-recombination pockets raises local marker density enough to uncover hundreds of anciently replicated branched families. A substantial minority clear every near-clonal threshold in blind living genomes without paralog artifacts, while ordinary recombination resumes across their outer flanks. Even inside deep recombination troughs, however, intermittently recombining persistent haplotypes still account for most testable families, showing that near-clonal autosomal lineages form compact local islands rather than broad chromosome segments. Conducting the search inside the existing capture test split leaves the entire held-out ancient reserve completely untouched for future testing and full ingestion.

[Pre-registered design](MINI_Y_TROUGH_SEARCH_DESIGN.md) · [Compact summary](mini_y_trough_search.json) · [All replicated trough families](mini_y_trough_loci.tsv) · [Near-clonal passes and near-misses](mini_y_trough_candidates.tsv) · [Runner](mini_y_trough_search.py) · [Standalone verifier](verify_mini_y_trough_search.py)

---

## 1. Trough landscape, Akbari cohort budget, and Stage 1–2 replication (`reserve_spent = 0`)

Across the `101` primary replicated autosomal branched families assembled from transversion-only genome scans ([HISTORICAL_BIOGRAPHIES.md](HISTORICAL_BIOGRAPHIES.md)), `0 / 101` occupied a compact `< 0.10 cM/Mb` interval (`10–80 kb`), and only `2 / 101` sat below `0.10 cM/Mb` at any physical span. Within unmasked `< 0.10 cM/Mb` autosomal recombination troughs, the `1240K` map carries a median of `3` Phase-3-aligned transversions per trough, compared with `15` non-palindromic markers (`5×` higher density) once `partial`-UDG transitions are included.

Trough selection relied strictly on the pinned GRCh37 genetic maps and structural masks (excluding MHC, `8p23`, `chr17:43.5–45.0 Mb`, and `±3 Mb` centromere buffers), with zero genotype access. Dual-scale `20 kb` + `50 kb` scanning (`native/Phase-3 < 0.10 cM/Mb`, cross-checked against Atlas `markers.snp < 0.20 cM/Mb`, `>= 8` aligned non-palindromic markers, span `>= 10 kb`, max internal gap `<= 50 kb`) selected **`6,820` merged troughs** covering **`398.6 Mb` (`13.8%` of GRCh37 autosomes)** and **`121,714` unique markers (`11.6%` of the `1,045,022` Phase-3-aligned non-palindromic map)**. Keeping `10–80 kb` troughs directly (`5,351` windows) and tiling longer deserts `> 80 kb` (`1,469` troughs) into overlapping `80 kb` windows (`40 kb` step, `3,918` windows) produced **`9,269` search windows** across all `22` autosomes.

All discovery, ancestry-baseline fitting (`M0` on Atlas-reference-projected `LOCO PC1..PC10`, assay, and coverage), and out-of-sample ancient replication ran strictly inside Stage-C-cleared `partial`-UDG (`udg == "partial"`, `tv_only_guard == "0"`) Akbari `test` representatives (`Roles 0+1 = 2,802` components for discovery → held-out `Role 2 = 1,402` components for evaluation). That split leaves **all `1,637` Akbari `reserve` components (`2,023` individuals, `1,395` unrelated `partial`-UDG; `25%` of eligible Akbari families) completely untouched (`reserve_spent = 0`)** while keeping living `1000G` Phase 3 genotypes blind until Stage 3:

| Pipeline stage and family | Disjoint nominations (`Roles 0+1`) | Out-of-sample `Role 2` admissions (`Tarone-Holm`) | `5` matched-stratum shuffled replays (`null_0..4`) | Sensitivity / secondary check |
|---|---:|---:|---|---|
| **Stage 1 — Branched `Tier 2B`** (`alpha = 0.04`, `pi_bg >= 0.30`) | `1,193` | **`1,151` (`96.5%`)** | `[0, 0, 0, 0, 0]` (`max = 0`) | `1,149 / 1,151` pass `(region × 500-yr-epoch)` cluster bootstrap (`200 / 200` among `mini-Y`) |
| **Stage 1 — Secondary `nested_k2`** (`alpha = 0.01`, `pi_bg >= 0.30`) | `365` | **`362` (`99.2%`)** | `[0, 0, 0, 0, 0]` (`max = 0`) | `98 / 362` (`27.1%`) crossover-free clonal nested in living `1000G` (`0` HWE-flagged) |
| **Stage 2 — `±100 kb` marker densification** (`Holm <= 0.05` / locus) | — | **`12,981` markers** (`479` inside, `12,502` flank; `2,435` TV, `10,546` Ti) | `[0, 0, 0, 0, 0]` (`max = 0`) | Defining span `[start_bp, end_bp]` frozen from Stage 1 (no post-hoc trimming) |

---

## 2. Blind living `1000G` Phase 3 regime partition and artifact screening

Scoring all `1,151` `Role 2`-replicated branched trough families blindly on `1,399` clean `1000G` Phase 3 donors at exact superpopulation-matched `N = 688` copies (`AFR = 134`, `AMR = 39`, `EAS = 178`, `EUR = 144`, `SAS = 193`) under the exact canonical [DEFINITIONS.md](../DEFINITIONS.md) gates recovers **`200` autosomal `mini-Y` near-limit families** alongside **`950` `mini-X` families** and **`1` `broad_window` locus**:

| Regime / sub-tier (`N = 688` matched living copies) | Count | Share | Median `span` (`kb`) | Median `n_br_int` | Median `br_int_f4` (IQR) | Median `br_int_\|D'\|` | Median `recomb_int` | Median `win_f4` (IQR) | Median `br_full_f4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`mini_y_near_limit` (all HWE-clean)** | **`200`** | `17.4%` (`29.1%` of `688` testable) | `55.8` | `6` (`5–23`) | **`0.0000`** (`0.000–0.048`) | `0.9987` | `0.0000` | `0.0897` (`0.038–0.157`) | `0.4856` |
| ↳ Strict zero interior `f_4gam` (`br_int_f4 == 0.0`) | `127` | `63.5%` of `200` | — | — | `0.0000` | — | — | — | — |
| ↳ Triple zero (`f_4gam = 0`, `recomb_int = 0`, `ab_frac = 0`) | `76` | `38.0%` of `200` | — | — | `0.0000` | — | `0.0000` | — | — |
| ↳ Whole-window low (`win_f4 <= 0.10` / `win_f4 == 0.0`) | `109` (`24`) | `54.5%` (`12.0%`) | — | — | — | — | — | `<= 0.10` | — |
| ↳ Rich multi-marker (`n_br_int >= 10` / `& f_4gam == 0.0`) | `33` (`11`) | `16.5%` (`5.5%`) | — | `>= 10` | — | — | — | — | — |
| **`mini_x` — testable (`n_br_int >= 5`)** | `487` | `42.3%` (`70.8%` of `688` testable) | `57.3` | `7` (`5–21`) | `0.2222` (`0.142–0.360`) | `0.9615` | `0.0076` | `0.2088` (`0.130–0.309`) | `0.5905` |
| ↳ Close near-misses (`br_int_f4 <= 0.20`, `recomb_int <= 0.05`) | `158` | `13.7%` of `1,151` | — | `>= 5` | `<= 0.20` | — | `<= 0.05` | — | — |
| **`mini_x` — sparse interior (`n_br_int < 5`)** | `463` | `40.2%` | — | `< 5` | — | — | — | — | — |
| **`broad_window` (`win_f4 > 0.7838`)** | `1` | `0.09%` | `62.2` | — | — | — | — | `0.8681` | — |

Four empirical checks qualify how these `200` autosomal `mini-Y` near-limit families behave:

1. **Zero paralog/HWE collapses and near-complete living orientation concordance:** Across all `200` `mini-Y` passes, **`0 / 200`** trigger the within-superpopulation Hardy-Weinberg excess-heterozygosity paralog guard (`hwe_min_fis` median `-0.0817`, range `-0.1622` to `-0.0037`; `0 / 362` flagged in `nested_k2` as well). All `200` sit on a large external population background (`pi_bg` range `0.643–0.940`, median `0.738`) with substantial living copy counts on both competing branches (Branch `A` median `331.5`, range `20–1,429`; Branch `B` median `310.5`, range `62–1,123` out of `2,798` living chromosomes). *Cis* `C+A+B` recombinants are nearly absent (`199 / 200` have `0` *cis* `AB` copies; the remaining `1` has `1` copy, `ab_frac <= 0.0014`), and living `1000G` branch frequencies agree with ancient Akbari branch polarity on **`199 / 200`** loci without a single discordant interior marker (`1` locus, `trbr_0349ba4cecfea065` in `STAC`, shows `5 / 6` concordant and `1` discordant).
2. **Transversion sparsity explains why earlier scans missed them:** Among the `200` `mini-Y` hits, **`164 / 200` (`82.0%`)** carry `<= 2` interior transversions, and **`51 / 200` (`25.5%`)** carry `0` interior transversions, making them structurally invisible to transversion-only discovery.
3. **Compact local islands rather than broad non-recombining segments:** Of the `200` passes, `198 / 200` span `10–80 kb` (`2 / 200` span `5–10 kb`), `112` sit in isolated `10–80 kb` troughs (`88` in `80 kb` tiles of longer `< 0.10 cM/Mb` deserts), and `57` sit below `0.05 cM/Mb` (`143` in `0.05–0.10 cM/Mb`). Outside those defining spans, flanking recombination across `±100 kb` breaks linkage sharply (`median br_int_f4 = 0.0000` rising to `median br_full_f4 = 0.4856`; `median recomb_frac_int = 0.0000` rising to `median recomb_frac_full = 0.0398`). Even inside `< 0.10 cM/Mb` troughs, **`487 / 688` (`70.8%`)** of testable (`n_br_int >= 5`) branched families remain in the `mini-X` regime (`410` with `br_int_f4 > 0.10`, `206` with `|D'| < 0.95`, `187` with `recomb_frac_int > 0.02`, `101` with `>= 5`-copy recurring internal crossover clusters, `8` with `ab_frac > 0.005`). The single `broad_window` hit (`trbr_51f06be9086e182d`, `chr7:142.19–142.25 Mb`, `win_f4 = 0.8681` despite `0.00 cM/Mb` native map rate) falls in the hyper-diverse T-cell receptor beta (`TRB`) region.
4. **Broad autosomal distribution and clonal nested chains:** The `200` `mini-Y` hits distribute across **`21 / 22` autosomes** roughly in proportion to chromosome length (`chr1–15` carry `5–23` each; only `chr21` has `0`, with its closest near-miss `trbr_2b1c554c96a5d62b` sitting at `br_int_f4 = 0.133`, `|D'| = 0.987`, `recomb_frac_int = 0.0`, `ab_frac = 0.0`), weighing against any single structural-inversion artifact. In the secondary `nested_k2` family, **`98 / 362`** replicated linear chains (`95` novel, `3` catalog sub-troughs; `76 / 98` with `def_f4 = 0.0`, led by `15`-marker `CISD1`/`IPMK` and `TMCO3` loci) clear the crossover-free clonal nested gate (`f_4gam <= 0.05`, `n_poly >= 5`, HWE-clean).

---

## 3. Novel compact troughs, resolved catalog sub-troughs, archaic lineages, and orthogonal ancient support

Of the `200` `mini-Y` near-limit loci, **`192 / 200`** occupy brand-new compact troughs (`novel_trough`), while **`8 / 200`** resolve compact `mini-Y` near-clonal cores nested inside wider previously cataloged `mini-X` loci (`subtrough_inside_catalog`). Across all `200`, **`179 / 200`** root as `bifurcating_sisters`, `19 / 200` as asymmetric `nested` derivations (`14` `nested_A_from_B`, `5` `nested_B_from_A`), and `2` as undifferentiated; among `199` EPO-polarized cores, `53 / 199` carry derived shared trunks (`core_der_frac >= 0.50`, `13` at `1.0`) and `112 / 199` carry ancestral-allele trunks (`core_der_frac == 0.0`) splitting into derived sister branches. Sixteen (`16 / 200`: `11` `archaic_A`, `5` `archaic_B`) carry archaic-introgressed branches, and `146 / 200` overlap RefSeq `NM_` protein-coding genes (`50 / 200` include coding-exon markers).

### Resolved `mini-Y` cores inside previously cataloged `mini-X` loci (`8 / 200`)

| Trough ID | Coordinates (`GRCh37`, `kb`) | Enclosing catalog locus | `n_br_int` | `br_int_f4` | `\|D'\|` | `recomb_int` | `win_f4` | `br_full_f4` | Topology / genes / sweep |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| `trbr_6289439b698ac340` | `chr12:88.87–88.93 Mb` (`68.5`) | `loc_49_c12_88874179` (`92.2 kb`) | `15` | `0.0095` | `0.9997` | `0.0171` | `0.070` | `0.328` | `bifurcating_sisters`; `KITLG` (sweep) |
| `trbr_e80c3ad57a6a2672` | `chr14:66.90–66.97 Mb` (`72.8`) | `nov_25_c14_66795952` (`1,082.2 kb`) | `7` | `0.0476` | `0.9994` | `0.0009` | `0.037` | `0.000` | `bifurcating_sisters`; `CCDC196` (`GPHN` sweep locus) |
| `trbr_3449c195db4eea86` | `chr1:58.94–59.01 Mb` (`64.3`) | `loc_06_c01_58824110` | `7` | `0.0476` | `0.9988` | `0.0000` | `0.057` | `0.440` | `bifurcating_sisters`; `DAB1`, `OMA1` |
| `trbr_0d23cf5810335aa9` | `chr2:13.20–13.24 Mb` (`41.2`) | `loc_13_c02_13156385` | `6` | `0.0000` | `0.9992` | `0.0019` | `0.451` | `0.582` | `bifurcating_sisters`; Atlas `137` A / `78` B (`-41,300 CE`) |
| `trbr_2c06a75e456efab1` | `chr5:74.45–74.51 Mb` (`63.5`) | `loc_24_c05_74446804` (`525.2 kb`) | `5` | `0.0000` | `0.9972` | `0.0000` | `0.010` | `0.478` | `bifurcating_sisters`; `ANKRD31` (meiotic recombination) |
| `trbr_46731b02a95974db` | `chr5:154.92–154.95 Mb` (`36.9`) | `loc_27_c05_154825672` | `5` | `0.0000` | `0.9987` | `0.0009` | `0.378` | `0.797` | `bifurcating_sisters` |
| `trbr_7ba227a65df1dfb4` | `chr12:45.75–45.78 Mb` (`33.6`) | `loc_48_c12_44801653` | `5` | `0.0000` | `1.0000` | `0.0000` | `0.143` | `0.000` | `nested_A_from_B`; `ANO6` |
| `trbr_dfb2c043dc612079` | `chr12:95.86–95.91 Mb` (`48.4`) | `loc_50_c12_95804191` | `5` | `0.1000` | `0.9771` | `0.0000` | `0.216` | `0.591` | `bifurcating_sisters`; `METAP2`, `USP44` |

### Selected standout novel `mini-Y` families (highest marker density, archaic origins, and independent Atlas / diploid checks)

Only **`9 / 200`** `mini-Y` loci carry shared transversions across all three defining parts (`core`, `ext_a`, `ext_b`) on the transversion-only 45-panel Atlas grid. Across all **`9 / 9`** Atlas-testable loci, **both** competing branches replicate across `54–396` independent archaeological sites in the `8,586`-component 45-panel Atlas, **`9 / 9`** show forced single-copy carriers in the `101`-genome ancient diploid archive, and **`5 / 9`** force **both** competing branches in ancient diploids:

| Trough ID | Coordinates (`kb`) | `cM/Mb` (nat / Atl) | `n_br_int` (`TV/Ti`) | `br_int_f4` | `\|D'\|` | `recomb_int` | `win_f4` | `P3` (`A/B/AB`) | Archaic / Atlas / `101`-diploid / genes |
|---|---|---|---:|---:|---:|---:|---:|---|---|
| `trbr_1e2454669e7dbb33` | `chr6:158.67–158.73 Mb` (`59.8`) | `0.085 / 0.144` | `23` (`5/18`) | `0.0474` | `0.970` | `0.0000` | `0.146` | `278 / 364 / 0` | Modern; `br_full_f4 = 0.413`; intergenic |
| `trbr_73912bfecf05ff7d` | `chr7:129.48–129.56 Mb` (`75.9`) | `0.061 / 0.194` | `20` (`7/13`) | `0.0316` | `0.999` | `0.0000` | `0.105` | `111 / 223 / 0` | **`archaic_A`**; `UBE2H` |
| `trbr_387c7d5dc834f36a` | `chr9:116.18–116.26 Mb` (`79.0`) | `0.054 / 0.058` | `17` (`1/16`) | `0.0147` | `0.988` | `0.0000` | `0.062` | `127 / 103 / 0` | **`archaic_A`**; `C9orf43`, `RGS3` |
| `trbr_245d9ec503a2af18` | `chr2:122.23–122.30 Mb` (`73.4`) | `0.044 / 0.068` | `16` (`2/14`) | **`0.0000`** | `1.000` | **`0.0000`** | `0.016` | `169 / 614 / 0` | Atlas `54` A (`54`s, `-7,623`) / `128` B (`122`s, `-32,923`); dp `0/2`; `CLASP1` |
| `trbr_8f52c4781c64138a` | `chr9:32.94–33.02 Mb` (`76.8`) | `0.082 / 0.085` | `14` (`2/12`) | **`0.0000`** | `0.966` | **`0.0000`** | `0.062` | `102 / 160 / 0` | **`archaic_A`**; Atlas `157` A (`139`s, `-13,461`) / `58` B (`56`s, `-8,756`); **dp `2/1`**; `APTX` |
| `trbr_ac29a2a4330960c3` | `chr12:82.76–82.83 Mb` (`74.8`) | `0.011 / 0.015` | `11` (`1/10`) | **`0.0000`** | `1.000` | **`0.0000`** | **`0.000`** | `159 / 105 / 0` | Whole-window zero `f_4gam`; `METTL25` |
| `trbr_a36d5c0118c9e150` | `chr18:34.45–34.52 Mb` (`61.9`) | `0.000 / 0.023` | `11` (`5/6`) | **`0.0000`** | `1.000` | `0.0012` | `0.022` | `216 / 279 / 0` | Atlas `254` A (`206`s, `-12,008`) / `170` B (`145`s, `-8,855`); dp `0/1`; `KIAA1328` |
| `trbr_2f5dcc845b278e52` | `chr14:76.24–76.32 Mb` (`73.3`) | `0.085 / 0.124` | `8` (`4/4`) | `0.0714` | `0.990` | `0.0012` | `0.269` | `499 / 211 / 0` | Atlas `266` A (`227`s, **`-42,416`**) / `135` B (`120`s, `-31,259`); **dp `4/2`**; `TTLL5` |
| `trbr_c042485cee1aa47b` | `chr3:105.50–105.52 Mb` (`25.2`) | `0.056 / 0.064` | `5` (`2/3`) | **`0.0000`** | `1.000` | `0.0011` | `0.090` | `517 / 377 / 0` | Atlas `311` A (`249`s, **`-42,416`**) / `128` B (`114`s, `-9,475`); **dp `4/3`**; `CBLB` |
| `trbr_9241328b8a9063d3` | `chr11:13.51–13.57 Mb` (`64.3`) | `0.031 / 0.039` | `5` (`3/2`) | **`0.0000`** | `1.000` | **`0.0000`** | `0.195` | `404 / 798 / 0` | Atlas `506` A (`396`s, `-32,923`) / `532` B (`390`s, `-17,477`); **dp `6/2`**; `PTH` |
| `trbr_d4df121795874ca5` | `chr22:40.61–40.68 Mb` (`67.9`) | `0.084 / 0.195` | `6` (`0/6`) | **`0.0000`** | `0.991` | `0.0031` | `0.135` | `315 / 623 / 0` | Zero interior TVs; `core_der_frac = 1.0`; `TNRC6B` |

The full `200`-locus inventory (alongside all `158` close near-misses) is recorded in [mini_y_trough_candidates.tsv](mini_y_trough_candidates.tsv), and all `1,151` replicated trough families are tabulated in [mini_y_trough_loci.tsv](mini_y_trough_loci.tsv).

---

## 4. Methodological limits, archive provenance, and verification

Four caveats bound interpretation:

1. **Akbari site metadata:** Because the Akbari capture metadata provides broad geographic macro-regions and mean dates rather than individual burial-site identifiers, Stage 1 uses one unique unrelated family component per `Role 2` row as the primary bootstrap unit alongside `(broad_region × 500-yr-epoch)` cluster-bootstrap sensitivity (`200 / 200` `mini-Y` hits pass both). Independent multi-site ancient replication outside Akbari is directly available on the `9` shared-TV Atlas-testable `mini-Y` loci (`9 / 9` replicate both branches across `54–396` sites) and awaits full transition-bearing ingestion for transition-only loci.
2. **Edge cases among the `200` passes:** Two passes span `5–10 kb` (`198 / 200` span `10–80 kb`); two tiled sub-windows inside longer `< 0.10 cM/Mb` deserts have local tile map rates slightly above one map gate (`trbr_506cda87381257ea` at `0.1014 cM/Mb` native; `trbr_3ee81263179510a5` at `0.2788 cM/Mb` Atlas, `0.0335 cM/Mb` native); and one locus (`trbr_0349ba4cecfea065`, `STAC`) carries `1 / 6` discordant interior orientation in `1000G`. All `200` pass every canonical [DEFINITIONS.md](../DEFINITIONS.md) gate and the HWE paralog guard.
3. **Flanking breakdown and trough selectivity:** These `200` `mini-Y` families remain bounded to compact local cores inside `< 0.10 cM/Mb` recombination troughs (`median 55.8 kb`) whose `±100 kb` flanks typically recombine (`median br_full_f4 = 0.4856`), rather than spanning multi-hundred-kilobase crossover-free segments.
4. **Reserve preservation:** All `1,637` Akbari `reserve` components (`2,023` individuals) remain completely untouched (`reserve_spent = 0`), and `88.4%` of the non-palindromic `1240K` map remains untouched for transition discovery even within Akbari `test`.

### Reproducibility and verification

All `10 / 10` planted-truth synthetic and architecture tests in [test_trough_search.py](../tests/test_trough_search.py) and [test_architecture.py](../tests/test_architecture.py) passed under `-W error` before empirical scoring. The 22-autosome compute run (`OPENBLAS_NUM_THREADS=1`, `8` workers) completed in `237.8 s` (`10.9 GB` peak RSS) and matched serial in-process execution byte-for-byte on both `chr21` (`Stage 1` `289855bd...`, `Stage 3` `4b440302...`) and `chr22` (`Stage 1` `8a3271a0...`, `Stage 3` `2673cb5c...`). Compressed row-level archives (`mini_y_trough_detail.json.gz`, `1,692,228` bytes, `0e9ff862...`; `trough_densification_markers.tsv.gz`, `215,579` bytes, `d42b6b08...`; full SHA-256 digests recorded in [mini_y_trough_search.json](mini_y_trough_search.json)) live outside Git under `work/archives/mini-y-trough-search/`.

```sh
python3 -BS -W error audits/verify_mini_y_trough_search.py --archive work/archives/mini-y-trough-search
python3 -B -W error -m unittest tests/test_trough_search.py tests/test_architecture.py -v
```
