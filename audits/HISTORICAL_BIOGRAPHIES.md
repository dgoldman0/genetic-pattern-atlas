# Complete 101-Family Autosomal Historical Biographies

Across our complete autosomal collection of anciently replicated branched families, most lineages behave as intermittently recombining persistent haplotypes rather than near-clonal trees, yet still preserve concrete prehistoric histories. Rival branches routinely separate across major prehistoric regions during the same eras, whereas inside any single region neither branch systematically displaces its counterpart over time. A substantial share carries archaic ancestry on one specific branch, sits over known human adaptive genes, or reflects a much more recent expansion on one sister lineage. Dated ancient chromosomes, including genomes from the Paleolithic, match exact living haplotypes across intact branches and ancient crossover variants alike, showing that recombinant forms also survived intact for millennia.

---

## 1. Unified 101-family synthesis and Stage E densification

This audit implements [HISTORICAL_BIOGRAPHIES_DESIGN.md](HISTORICAL_BIOGRAPHIES_DESIGN.md) (frozen SHA-256 `c6613dfd855178d58b29fb5a21fa5cc6a47898c704ac2372e655766d463b41ae`) across all `101` anciently replicated autosomal branched families (`30` Tier A Stage D, `41` remaining Stage D, and `30` Stage E novel Akbari-discovered loci—which include the Stage E flagship `20-3f91f318`/`20-61833610` as `nov_29_c20_9074304`) plus `1` non-overlapping continuity companion (`comp_1_66002b23`, `chr1:198.07–198.54 Mb`). All `1,637` held-out Akbari reserve groups remain untouched (`reserve_spent = 0`).

* **Stage E `±100 kb` densification (Layer 0):** Screening non-palindromic native markers strictly inside unrelated `Roles 0+1` non-reserve Akbari `test` captures and evaluating out-of-sample in held-out `Role 2` (`Holm <= 0.05`) added **`239` replicated branch markers** across `23/30` Stage E loci (`201` `partial`-UDG transitions, `38` transversions; `86` flanking markers outside original spans), against **`0` replicated markers across all `5` within-role marker-shuffled negative controls** (`null_passed_5replays = [0, 0, 0, 0, 0]`).
* **Outgroup validation gate:** Ensembl GRCh37 `e71` EPO agrees with `Chimp.REF == Gorilla.REF` on **`846/846` (`1.00000`)** overlapping 1240K transversions (`0` discordant sites masked; `107` additional sites added by EPO beyond Tier 1 apes).
* **Cross-audit consistency:** All `71/71` Stage D `win_f4_688` values match [mini_x_autosomal_loci.tsv](mini_x_autosomal_loci.tsv) identically.

| Cohort | `n` (`coldspots`) | `mini-Y` near-limit | `mini-X` | `broad_window` (`local island`) | `bifurcating` / `nested` / `undiff` | `archaic` branch (`A`/`B`) | `younger` expansion (`A`/`B`) | Atlas geo Holm pass | Akbari exact survival (`inter/recomb`) | Diploid hom survival |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Primary `101` (all)** | **`101`** (`19`) | **`0`** | **`71`** | **`30`** (`3`) | **`85` / `9` / `7`** | **`12`** (`6`/`6`) | **`22`** (`14`/`8`) | **`27/100`** | **`82`** (`52`) | **`24`** |
| Tier A Stage D | `30` (`4`) | `0` | `20` | `10` (`2`) | `29` / `1` / `0` | `3` (`2`/`1`) | `8` (`5`/`3`) | `11/30` | `30` (`19`) | `12` |
| Other Stage D | `41` (`10`) | `0` | `30` | `11` (`0`) | `40` / `1` / `0` | `6` (`2`/`4`) | `7` (`3`/`4`) | `13/41` | `40` (`24`) | `9` |
| Stage E novel | `30` (`5`) | `0` | `21` | `9` (`1`) | `16` / `7` / `7` | `3` (`2`/`1`) | `7` (`6`/`1`) | `3/29` | `12` (`9`) | `3` |
| Companion (`1-66002b23`) | `1` (`0`) | `0` | `1` | `0` (`0`) | `1` / `0` / `0` | `0` | `0` | `0/1` | `1` (`1`) | `1` |

Under the canonical [DEFINITIONS.md](../DEFINITIONS.md) gates (`N = 688` matched living copies), **`0/101`** autosomal branched families clear the reachable `mini-Y` near-limit (`br_int_f4 <= 0.10`, `|D'| >= 0.95`, `recomb_frac_int <= 0.02`, `ab_frac <= 0.005`, `0` internal crossover clusters), even after densifying all `30` Stage E loci and `5` additional coldspots. Instead, **`71/101` (`70.3%`)** fall in the **`mini-X`** regime (including `17/19` coldspots), while **`30/101` (`29.7%`)** fall in **`broad_window`**. Within that `broad_window` group, **`3`** families (`loc_03_c01_31062584`, `loc_45_c11_83449770`, and `nov_29_c20_9074304`) preserve a tight **`local_branch_island`** (`recomb_frac_int <= 0.05`, `n_br_int >= 5`) inside a broadly recombining span. Across the primary set, `74/101` families overlap GRCh37 RefSeq protein-coding genes (`NM_`), and `3/101` overlap curated human sweep/selection loci (`KITLG`, `PPARA`, `GPHN`).

---

## 2. Prehistoric spatiotemporal dynamics: geography vs. Holocene turnover

Stratifying Branch A versus Branch B carriers across the `8,586` non-reference connected family component representatives of the `13,153`-genome 45-panel Atlas and `4,909` unrelated European Akbari `test` captures yields a sharp contrast between spatial partitioning and temporal turnover ([historical_biographies_spatiotemporal.tsv](historical_biographies_spatiotemporal.tsv)):

* **Substantial within-epoch geographic divergence (`27/100` primary loci Holm `<= 0.05`):** Permuting branch labels strictly within each prehistoric epoch (`n_perm = 2000`) shows `27/100` testable primary families where rival branches occupied distinct macro-regions during the *same* periods (median Cramér's $V = 0.49$ among passing loci, range `0.31–0.70`). Inside Europe alone (Akbari `test` captures), `3/97` testable families also clear global Holm `<= 0.05` on within-epoch sub-regional separation (`loc_40_c09_122133105`, `loc_50_c12_95804191`, `loc_52_c13_38900408`).
* **Zero within-region temporal replacement (`0/101` Atlas, `0/91` Akbari):** Permuting burial dates strictly within macro-regions (`n_perm = 2000`) yields **`0/101`** global Holm-passing temporal shifts on the 45-panel Atlas (against `0` Holm passes across all `5` global within-region date-shuffled null replays, `temp_null_passes_5replays = [0, 0, 0, 0, 0]`) and **`0/91`** on European Akbari captures. Rival branches frequently partitioned Eurasian, African, American, and Oceanian populations early in prehistory, yet neither branch systematically replaced its rival inside a single region during the Holocene.

| Selected high-divergence families (`Holm <= 0.05`) | Regime | Cramér's $V$ (`n`) | Branch A-enriched region (`A share`) | Branch B-enriched region (`A share`) | Origin / age polarity | Overlapping genes |
|---|---|---:|---|---|---|---|
| `loc_38_c09_103044452` (`9-eb6975f0`) | `broad_window` | `0.695` (`183`) | West Eurasia (`0.901`) | Americas (`0.000`) | Modern / deep symmetric | `INVS`, `TMEFF1`, `TEX10` (+4 others) |
| `loc_03_c01_31062584` (`1-f7a37959`) | `broad_window` (`island`) | `0.622` (`389`) | Africa (`1.000`) | Americas (`0.083`) | Modern / **`B_younger`** | `MATN1` |
| `loc_16_c03_15691023` (`3-c82ccd5c`) | `mini_x` | `0.600` (`258`) | Oceania (`1.000`) | West Eurasia (`0.343`) | Modern / deep symmetric | `ANKRD28`, `BTD` |
| `loc_30_c08_66980584` (`8-421e3157`) | `mini_x` (`coldspot`) | `0.581` (`267`) | Oceania (`1.000`) | Africa (`0.000`) | Modern / deep symmetric | `CRH`, `DNAJC5B`, `TRIM55` |
| `loc_28_c07_11893555` (`7-bfc92a73`) | `broad_window` | `0.578` (`402`) | West Eurasia (`0.841`) | Americas (`0.098`) | Modern / **`A_younger`** | *(intergenic)* |
| `loc_55_c14_53324891` (`14-66497056`) | `mini_x` | `0.577` (`179`) | East/Central Asia (`0.878`) | West Eurasia (`0.319`) | Modern / deep symmetric | `DDHD1`, `FERMT2` |
| `loc_44_c10_98016507` (`10-3d5c84cd`) | `mini_x` | `0.576` (`286`) | Oceania (`1.000`) | West Eurasia (`0.193`) | Modern / deep symmetric | `BLNK`, `DNTT`, `OPALIN`, `TLL2` |
| `loc_64_c18_71673215` (`18-4a4446bc`) | `mini_x` | `0.544` (`127`) | East/Central Asia (`0.429`) | Americas (`0.000`) | **`archaic_B`** / **`A_younger`** | `FBXO15`, `TIMM21` |
| `loc_45_c11_83449770` (`11-d4a69907`) | `broad_window` (`island`) | `0.524` (`222`) | West Eurasia (`0.351`) | Americas (`0.000`) | **`archaic_A`** / deep symmetric | `DLG2` |
| `loc_49_c12_88874179` (`12-40ded058`) | `mini_x` (`coldspot`) | `0.438` (`298`) | West Eurasia (`0.640`) | Americas (`0.000`) | Modern / deep (`KITLG` sweep) | `KITLG` |

---

## 3. Systematic ancient-to-modern exact multi-marker survival

Separating non-core background chromosomes (`background_non_core`) strictly from core-carrying family haplotypes yields `313` class-unanimous ancient-to-modern survival records (`279` across dense `partial`-UDG non-reserve Akbari captures with `>= 10` observed sites and `0` mismatches; `34` across forced homozygous `101`-genome ancient diploids with `>= 5` homozygous aligned sites and `0` conflicts; [historical_biographies_survival.tsv](historical_biographies_survival.tsv)).

* **Upper Paleolithic forced homozygous diploid continuity (`24/101` primary loci + companion):** The `~45`-kyr Siberian genome `dp_066_DG` (Ust'-Ishim, `-42,416 CE`) carries exact homozygous living **`B_intact`** multi-marker configurations across `4` distinct families (`loc_66_c20_34217309`: `11/85` homozygous sites matching `182` living chromosomes; `loc_48_c12_44801653`: `10/53` matching `94`; `loc_44_c10_98016507`: `8/60` matching `188`; `loc_23_c05_64432336`: `8/40` matching `43`). Early Holocene forced diploids match exact living haplotypes at `loc_46_c11_84750686` (`14/92` homozygous sites, `-6,020 CE`, `171` living copies), `loc_42_c10_32685396` (`14/97`, `-6,008 CE`, `18` living copies), and `loc_45_c11_83449770` (`14/65` archaic Branch A, `-4,149 CE`, `35` living copies).
* **Multi-millennial intact survival on dense `partial`-UDG captures (`82/101` primary loci):** Exact `0`-mismatch intact branch matches include `83/85` markers on `loc_66_c20_34217309` (`akbari4:I44237.TW`, `-5,875 CE`, `16` living copies), `66/69` markers on `loc_14_c02_72490319` (`-5,875 CE`, `22` living copies), `52/81` markers on `loc_21_c04_85998929` (`-6,500 CE`, `292` living copies), and `46/85` markers on the archaic Branch A haplotype of `loc_41_c10_26190109` (`-6,626 CE`, `55` living copies).
* **Dated ancient-to-modern survival of recombinant, mosaic, and ancestral-trunk forms (`52/101` primary loci):** Many non-canonical variants already circulated in the Neolithic and Mesolithic and survive identically today:
  * **Forced homozygous single-crossover & mosaic survival (zero pseudohaploid ambiguity):** `dp_000_DG` (`-6,151 CE`) carries an exact `11/85`-site homozygous `single_crossover_recombinant` on `loc_38_c09_103044452` (`11` living copies), and `dp_010_DG` (`-6,160 CE`) reproduces the `15/22`-site homozygous `mosaic_or_third_lineage` on `comp_1_66002b23` (`30` living copies).
  * **High-marker `partial`-UDG recombinant & trunk survival:** `akbari4:I39281.TW` (`-5,353 CE`, Eastern Europe) matches `66/69` sites of a living `single_crossover_recombinant` on `loc_27_c05_154825672` (`22` living copies; compound-het chance bound `< 10^-19`); `akbari4:I39283.TW` (`-5,353 CE`) matches `35/35` sites of a living `single_crossover_recombinant` on `nov_06_c02_73216429` (`43` ancient matches, `22` living copies); and `akbari4:I40184.TW` (`-5,353 CE`) matches `21/22` sites of a living `ancestral_trunk_precursor` on `loc_68_c20_43058697` (`46` ancient matches, `35` living copies).

---

## 4. Standout historical biographies

### A. Adaptive and selection-overlapping `mini-X` families (`3/101`)

* **`loc_49_c12_88874179` (`12-40ded058`, `chr12:88.87–88.97 Mb`, `mini_x` coldspot — `KITLG`):** Sits directly over the classic human pigmentation enhancer locus (`KITLG`, `0.161 cM/Mb`, `win_f4 = 0.441`). Branch B represents the deep globally rooted lineage (`AFR = 45.8%`, `pi_B = 0.160`, `648` living copies, forced rival-excluded diploid already in `Ust'-Ishim` at `-42,416 CE`). Branch A (`177` living copies; `pi_A = 0.068`, `p = 0.001`; `AFR = 15.3%`; earliest carrier `M95.SG`, Romania, `-6,864 CE`) concentrates in prehistoric West Eurasia (`64.0%` A) while staying absent from the ancient Americas (`0.0%` A; within-epoch geographic $V = 0.438$, Holm `<= 0.05`).
* **`loc_71_c22_46614274` (`22-e5378ef7`, `chr22:46.61–46.80 Mb`, `mini_x` — `PPARA`):** Overlaps the lipid-metabolism and high-altitude adaptation gene `PPARA` (`recomb_frac_int = 0.000`, `0` living `AB`). Branch B carries the deep African-anchored lineage (`AFR = 52.3%`, `pi_B = 0.220`, earliest carrier `I13901.AG`, Algeria, `-14,000 CE`), whereas Branch A is a convergent **`A_younger_expansion`** (`17` vs. `4` private derived markers, `pi_A = 0.023` vs. `0.220`, `p = 0.001`, `AFR = 9.5%`, earliest carrier `cch242.SG`, Turkey, `-6,475 CE`).
* **`nov_25_c14_66795952` (`14-99757777`, `chr14:66.80–67.88 Mb`, Stage E `mini_x` coldspot — `GPHN`):** Overlaps gephyrin (`GPHN`), a well-known human balancing/divergent-haplotype region. Resolves as `nested_A_from_B` (`5` private A derived sites vs. `0` on B; `0` living `AB`), with Branch B already present in Upper Paleolithic Georgia (`NEO283.SG`, `-23,640 CE`) and Branch A enriched across both ancient and living Africa (`15/16` ancient African carriers; living `AFR = 68.2%`) as well as the early Holocene Americas (`Sumidouro7.SG`, Brazil, `-8,240 CE`).

### B. Archaic-introgressed branched families (`12/101`: `6` `archaic_A`, `6` `archaic_B`)

Completing the full `101`-family catalog quadruples the multi-marker archaic-branch inventory from `3` (Tier A) to **`12`** (`8` in the `mini-X` regime and `4` in `broad_window`, of which `2` preserve a `local_branch_island`, plus `4` single-site archaic notes):

| Archaic-branch locus | Cohort | Regime | Archaic arm (`n_arch_A`, `n_arch_B`) | Age polarity | Geo Holm pass | Earliest A / B (`CE`) | RefSeq genes |
|---|---|---|---|---|---:|---|---|
| `loc_41_c10_26190109` (`10-86420f36`) | Tier A | `mini_x` | **`archaic_A`** (`8`, `0`) | deep symmetric | `0` | `-6,175` / `-11,748` | `GAD2`, `MYO3A` |
| `loc_67_c20_40615883` (`20-ac85494c`) | Stage D | `broad_window` | **`archaic_A`** (`6`, `0`) | deep symmetric | `0` | `-8,600` / `-7,175` | `PTPRT` |
| `loc_43_c10_72826944` (`10-6c4195b7`) | Stage D | `mini_x` | **`archaic_B`** (`0`, `5`) | conflicting | `0` | `-7,762` / `-6,550` | `UNC5B` |
| `loc_64_c18_71673215` (`18-4a4446bc`) | Stage D | `mini_x` | **`archaic_B`** (`0`, `4`) | **`A_younger`** | **`1`** | `-7,275` / `-11,748` | `FBXO15`, `TIMM21` |
| `loc_45_c11_83449770` (`11-d4a69907`) | Tier A | `broad_window` (`island`) | **`archaic_A`** (`3`, `0`) | deep symmetric | **`1`** | `-7,106` / `-43,925` | `DLG2` |
| `loc_54_c14_43518727` (`14-5c86e490`) | Tier A | `mini_x` (`coldspot`) | **`archaic_B`** (`0`, `3`) | deep symmetric | **`1`** | `-31,642` / `-8,422` | *(intergenic)* |
| `loc_20_c04_12454826` (`4-5a0c5c0f`) | Stage D | `mini_x` | **`archaic_B`** (`0`, `3`) | deep symmetric | `0` | `-31,642` / `-5,161` | *(intergenic)* |
| `loc_19_c03_165479756` (`3-24dffc7d`) | Stage D | `mini_x` | **`archaic_A`** (`2`, `0`) | deep symmetric | `0` | `-8,885` / `-5,950` | `BCHE` |
| `loc_50_c12_95804191` (`12-20b3254c`) | Stage D | `mini_x` | **`archaic_B`** (`0`, `2`) | deep symmetric | **`1`** (`+Ak`) | `-12,505` / `-8,576` | `METAP2`, `USP44` |
| `nov_10_c03_5892059` (`3-304b0aff`) | Stage E | `broad_window` | **`archaic_A`** (`2`, `0`) | **`A_younger`** | `0` | `-31,259` / `-6,151` | *(intergenic)* |
| `nov_18_c06_133901157` (`6-af7f0ef8`) | Stage E | `mini_x` | **`archaic_B`** (`0`, `2`) | **`A_younger`** | `0` | `-6,255` / `-12,071` | *(intergenic)* |
| `nov_29_c20_9074304` (`20-3f91f318`) | Stage E | `broad_window` (`island`) | **`archaic_A`** (`2`, `0`) | **`A_younger`** | `0` | `-5,200` / `-7,641` | `LAMP5`, `PAK5`, `PLCB4` |

Four archaic portraits illustrate the range of evolutionary structures across these twelve families:

* **`loc_41_c10_26190109` (`GAD2`, `MYO3A`):** Carries `8` archaic sites on Branch A (`pi_A = 0.025` vs. `0.114`), with exact `46/85`-marker survival from `-6,626 CE` to `55` living copies.
* **`loc_67_c20_40615883` (`PTPRT`):** Sits over a synaptic receptor locus with `6` archaic sites on Branch A and appears in Mesolithic Russia by `-8,600 CE`.
* **`loc_64_c18_71673215` (`FBXO15`, `TIMM21`):** Pairs archaic Branch B (present in `Bichon.SG`, Switzerland, `-11,748 CE`, and a forced rival-excluded diploid at `-5,853 CE`) with a younger modern-human Branch A expansion first seen in Neolithic Turkey (`-7,275 CE`), separating geographically at Holm-adjusted significance ($V = 0.544$).
* **`nov_29_c20_9074304` (`20-3f91f318` / `20-61833610`; `LAMP5`, `PAK5`, `PLCB4`):** Fresh Stage E densification resolves this locus as a `broad_window` with a tight **`local_branch_island`** (`recomb_frac_int = 0.000`, `0` living `AB`), **`nested_A_from_B`** (`7` vs. `1` private derived sites), and **`archaic_A`** (`2` archaic sites). Living Branch A carries zero internal diversity (`pi_A = 0.0000` across `44` copies vs. `pi_B = 0.0552`, `p = 0.001`; living `AFR = 2.3%` vs. `34.8%`).

### C. Tightest low-recombinant coldspot, local branch islands, and companion continuity

* **`loc_30_c08_66980584` (`8-421e3157`, `chr8:66.98–67.11 Mb`, `mini_x` coldspot — `CRH`, `DNAJC5B`, `TRIM55`):** Our tightest low-recombinant multi-marker autosomal coldspot (`0.102 cM/Mb`, `33` interior branch markers, `win_f4 = 0.401`, `br_int_f4 = 0.295`, `recomb_frac_int = 0.010`, `0` living `AB`). Branch B is deeply African-enriched (`AFR = 75.3%`, `pi_B = 0.174`, `332` copies; earliest ancient carrier `I5242.SG`, Serbia, `-8,580 CE`), whereas Branch A is a tight out-of-Africa lineage (`AFR = 7.6%`, `pi_A = 0.0116`, `p = 0.001`, `447` copies; earliest `Lapa25.SG`, Brazil, `-7,623 CE`) with strong within-epoch geographic separation ($V = 0.581$, Oceania `100%` A vs. Africa `0%` A).
* **`loc_03_c01_31062584` (`1-f7a37959`, `chr1:31.06–31.20 Mb`, `broad_window` + `local_branch_island` — `MATN1`):** Despite rapid recombination across its full `139 kb` span (`1.77 cM/Mb`, `win_f4 = 0.879`), its `12`-marker branch interior spans `0.019 cM` with `recomb_frac_int = 0.0048` and `0` living `AB`. Branch A is deep and African-rooted (`AFR = 33.1%`, `pi_A = 0.118`; Austria `-28,296 CE`), whereas Branch B is a sharp **`B_younger_expansion`** (`pi_B = 0.0011`, `p = 0.001`; `AFR = 2.0%`; Peru `-7,055 CE`; within-epoch geographic $V = 0.622$).
* **`comp_1_66002b23` (`1-66002b23`, `chr1:198.07–198.54 Mb`, `mini_x` — `ATP6V1G3`, `NEK7`):** Bifurcating sisters (`10` vs. `5` private derived markers; Branch B already in Upper Paleolithic Germany `RNI013.SG` at `-43,925 CE`, Branch A in Russia `I2137.SG` at `-6,136 CE`), with our systematic homozygous diploid matcher automatically recovering `dp_010_DG` (`-6,160 CE`) as an exact `15/22`-site `mosaic_or_third_lineage` matching `30` living chromosomes.

---

## 5. Open uncertainties and next direction

1. **Deep pre-Holocene split horizon:** Across the `101` primary families, `85/101` resolve as `bifurcating_sisters` (`9/101` `nested`, `7/101` undifferentiated), and both branches are typically already widespread before the Neolithic. While `22/101` resolve relative expansion order (`14` A-younger, `8` B-younger) and `12/101` pinpoint archaic-branch introgression, exact mutation-by-mutation birth dates of the initial splits remain bounded by pre-Holocene and ancient African genome coverage.
2. **Next step — targeted deep search for true autosomal `mini-Y` near-limits:** Because `0/101` transversion-seeded branched families clear the reachable `mini-Y` near-limit (`br_int_f4 <= 0.10`), the next logical discovery phase is a targeted search of compact autosomal recombination troughs (`< 0.10 cM/Mb`, `10–80 kb`) combining transversions and `partial`-UDG transitions to test whether true autosomal `mini-Y` families hide below the original transversion-spacing threshold.

---

## 6. Verification and reproducibility

* **Compact ledger & tables:** [historical_biographies.json](historical_biographies.json), [historical_biographies_catalog.tsv](historical_biographies_catalog.tsv) (`102` rows), [historical_biographies_spatiotemporal.tsv](historical_biographies_spatiotemporal.tsv) (`102` rows), [historical_biographies_survival.tsv](historical_biographies_survival.tsv) (`313` rows).
* **Compressed archives (outside Git):**
  * `work/archives/historical-biographies/historical_biographies_detail.json.gz` (`92,413` bytes, SHA-256 `cae244ebb7ec990ac28fbda173218e8377255bc4911c4e6a57c32a6dd2d3fe50`)
  * `work/archives/historical-biographies/stage_e_densification_markers.tsv.gz` (`239` rows, `4,567` bytes, SHA-256 `7ab8ef0a6182dbdc067752fc96086a97c082e09c49711a15b370375762f8d9b2`)
* **Worker-count determinism (`OPENBLAS_NUM_THREADS=1`):** Verified byte-identical in-process on `chr21` (`57f085f6...`) and `chr22` (`283edf6a...`); runtime `40.09 s` with `8` workers under Python `3.11.18`, NumPy `2.4.6`, SciPy `1.17.1`, h5py `3.16.0`.
* **Verification commands:**
  * `python3 -BS -W error audits/verify_historical_biographies.py --archive work/archives/historical-biographies`
  * `python3 -B -W error -m unittest tests/test_historical_biographies.py tests/test_architecture.py`
