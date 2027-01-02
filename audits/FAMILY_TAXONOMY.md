# Pattern-Family Taxonomy and Transition-Aware Modern Phased Alignment

Comparing our newly discovered branched loci against the earlier catalog by exact marker position and allele state shows that almost every branched family organizes previously separate short patterns into a single shared structure, frequently placing two earlier entries onto opposing sister branches. Extending modern phased reference alignment to include strand-unambiguous transitions unlocks every locus that previously lacked alignment because of palindromic or missing transversions, showing that the newly added markers and flanking extensions travel together on single physical chromosome copies in living donors. Across these aligned families, both competing branches survive today with clear directional agreement against the original definitions, while intermediate living chromosomes separate into localized single-crossover recombinants and recurring conserved ancestral or third-branch backbones. All catalog comparisons and modern phased checks remain completely outside the held-out reserve.

[Pre-registered design](FAMILY_TAXONOMY_DESIGN.md) · [Compact summary](family_taxonomy.json) · [Unified locus table](family_taxonomy_loci.tsv) · [Exact core links](family_core_links.tsv) · [Runner](family_taxonomy.py) · [Standalone verifier](verify_family_taxonomy.py)

---

## 1. Scope, polarity guards, and determinism (`0` reserve spent)

This study executes [FAMILY_TAXONOMY_DESIGN.md](FAMILY_TAXONOMY_DESIGN.md) (`SHA-256` `f95c5434...`) across all **`101` anciently replicated branched autosomal loci** (`71` Stage D densified Tier 2B loci from [AKBARI_BRANCHES.md](AKBARI_BRANCHES.md) and [AKBARI_FAMILIES.md](AKBARI_FAMILIES.md) plus `30` novel reverse-direction site-dated loci from [AKBARI_DISCOVERY.md](AKBARI_DISCOVERY.md), alongside the `2` reserve-ready Akbari-internal candidates), linking them against the complete `MINI_Y_FAMILIES` Tier 1 core union (`a7e31e77...`) and aligning all non-palindromic markers (`A/C`, `G/T`, `A/G`, `C/T`; excluding palindromic `A/T` and `C/G`) onto the checksummed 1000 Genomes Phase 3 1240K reference (`MANIFEST = 97fd2c72...`, `1,399` trio-screened donors = `2,798` phased chromosomes).

* **Mandatory polarity guards passed:** Both classic chromosome 2 TV self-checks match the frozen `survey-5011b02` `2,798`-chromosome totals exactly (`core_b70860c375c8b0c621c0 = 265` [`134 + 131`], `core_b81a32884080e788d146 = 272` [`120 + 152`]). Across all `66 / 71` Stage D loci whose primary definition has aligned non-palindromic original markers (`39 / 39` among the `44` previously unaligned loci; `10 / 10` among the doubly-validated loci), **`66 / 66`** agree in sign between Stage D's densified `A`-favored markers and original `C+A+~B` vs. `C+B+~A` living chromosomes (`median f_A(orig A) > median f_A(orig B)`).
* **Worker-count determinism:** The `8`-worker run (`26.17 s`, `OPENBLAS_NUM_THREADS=1`) reproduced serial in-process scoring byte-for-byte on `chr21` (`7cc54b09...`) and `chr22` (`93cf75d3...`). Zero Akbari reserve groups were accessed (`reserve_spent = 0`).

---

## 2. Exact allele-level unification of catalog patterns into branched families

Matching every branched locus against the `MINI_Y_FAMILIES` Tier 1 union strictly by physical position and forward-strand nucleotide state (rejecting coordinate-only overlaps with conflicting alleles; full link inventory in [family_core_links.tsv](family_core_links.tsv), distinguishing `core_exact` from `core_overlapping`) shows that previously separate Tier 1 cores systematically assemble into branched families. Under strict exact containment (`n_outside = 0`, requiring every marker of the prior core to lie inside the branched definition), **`98 / 101` (`97.0%`)** replicated branched loci contain at least one exact prior core or branch (`68 / 71` Stage D and `30 / 30` Stage E novel); the remaining `3` Stage D loci (`loc_28_c07_11893555`, `loc_29_c07_19754517`, `loc_47_c11_88379332`) connect via allele-consistent partial overlaps (`101 / 101` overall):

| Branched locus cohort (`n` loci) | Strict exact containment (`>= 1` `core_exact` / `branch_a/b_exact`) | Any allele-consistent link (incl. partial overlaps) | Distinct exact prior cores on **both** branches | Both branches linked (incl. overlapping) | Both branches share `>= 1` core allele | Prior cores cover all distinguishing ext markers (strict exact) |
|---|---:|---:|---:|---:|---:|---:|
| **Stage D replicated Tier 2B (`71`)** | **`68 / 71`** (`95.8%`) | `71 / 71` | **`54 / 71`** (`76.1%`) | `64 / 71` (`90.1%`) | `63 / 71` (`88.7%`) | `64 / 71` (`50 / 71`) |
| **Stage E novel site-dated (`30`)** | **`30 / 30`** | `30 / 30` | **`17 / 30`** (`56.7%`) | `26 / 30` (`86.7%`) | `21 / 30` (`70.0%`) | `23 / 30` (`16 / 30`) |
| **Reserve-ready internal Akbari (`2`)** | `1 / 2` | `2 / 2` | `0 / 2` | `2 / 2` | `2 / 2` | `2 / 2` (`0 / 2`) |

### Living phased mutual exclusion of unified Stage E catalog cores

Across the `30` novel reverse-direction Stage E loci, **`20 / 20` fully aligned definitions** recover both competing branches strictly (`C+A+~B >= 1` and `C+B+~A >= 1`), with **`10 / 20` showing `0` living `C+A+B` chromosomes**. Scoring the linked exact `MINI_Y_FAMILIES` `core_A` and `core_B` pairs directly on the `2,798` living phased chromosomes shows that **`9 / 13` aligned dual-core pairs occur `0` times together on any living chromosome**, organizing formerly independent catalog cores into mutually exclusive sister lineages. Because multi-marker extensions admit intermediate partial-extension haplotypes, the table below separates strict zero-extension core-only chromosomes (`C_strict_zero`: all aligned A alleles `0` and all aligned B alleles `0`) from core chromosomes matching neither full branch (`C_neither_full`, in parentheses where distinct):

| Novel Stage E locus (GRCh37) | Branch definition | Strict living `A` / `B` / `AB` / `C_strict_zero` (`C_neither_full`) | Linked earlier `MINI_Y_FAMILIES` cores (`A` vs. `B`) | Living copies (`core_A` / `core_B` / **together**) |
|---|---|---|---|---|
| `chr1:166,597,870–166,664,398` | `br_80d58cb3d1b957d6d81d` | `100` / `86` / `0` / `0` | `core_62f33aa3` vs. `core_6ac8384b` | `100` / `86` / **`0`** |
| `chr2:118,369,880–118,400,566` | `br_306a9333ffa6bfa4858c` | `87` / `135` / `0` / `12` (`13`) | `core_0d0f9cc1` vs. `core_71c71a67` | `87` / `145` / **`0`** |
| `chr3:5,892,059–6,140,244` | `br_304b0aff45e5e8e108ae` | `46` / `220` / `0` / `35` (`44`) | `core_637c9b49` vs. `core_388ee550` | `65` / `325` / **`0`** |
| `chr4:156,805,766–156,918,475` | `br_4c06a2c7c11514294016` | partial (`47` / `549`) | `core_46a857f7` vs. `core_2e98a9e9` | `47` / `549` / **`0`** |
| `chr6:133,901,157–134,056,722` | `br_af7f0ef8eec28e8429ad` | `228` / `55` / `0` / `66` (`224`) | `core_2aecdeb1` vs. `core_025cb8bf` | `228` / `55` / **`0`** |
| `chr10:92,456,882–92,667,502` | `br_f07095dcdef8ed3a7fd5` | `237` / `118` / `0` / `30` (`42`) | `core_73b78390` vs. `core_1e35ef85` | `237` / `118` / **`0`** |
| `chr14:54,903,617–55,019,180` | `br_3cb8687b9e0d092774cc` | `225` / `277` / `0` / `72` (`191`) | `core_03c02b56` vs. `core_b0a5d793` | `225` / `308` / **`0`** |
| `chr20:9,074,304–9,576,620` | `br_3f91f3185df9a7d1774c` | `44` / `46` / `0` / `0` (`31`) | `core_1990d395` vs. `core_373b13ba` | `55` / `91` / **`0`** |

---

## 3. Transition-aware Phase 3 alignment rescues all `44 / 44` previously unaligned loci

Enabling strand-unambiguous transitions (`A/G`, `C/T`) alongside non-palindromic transversions (`A/C`, `G/T`) in [phase3.py](../pattern_atlas/adapters/phase3.py) aligns **`3,100` of Stage D's `3,126` (`99.2%`) non-palindromic markers** (`475` TVs + `2,625` `partial`-UDG transitions) onto the `2,798` living phased chromosomes—covering **`71 / 71` loci** and **`44 / 44` previously unaligned loci** with `>= 5` aligned markers (`median 42.0` overall, `40.5` on the `44` rescued loci):

| Stage D locus subset (`n`) | Aligned `>= 5` markers (`total TV / Ti`) | Median aligned markers | Median signed LD `r` | Median interior–flank `r` | Median TV–Ti `r` | Sign-flip `p <= 0.01` | Both intact (`>= 85%`) | Orig defining polarity concordant | Loci with spatial recombinants |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **All densified Tier 2B (`71`)** | **`71 / 71`** (`475` / `2,625`) | `42.0` | **`+0.2319`** | **`+0.1597`** | **`+0.2062`** | **`68 / 71`** | `53 / 71` | **`66 / 66`** | `69 / 71` |
| **Previously unaligned (`44`)** | **`44 / 44`** (`279` / `1,565`) | `40.5` | **`+0.2349`** | **`+0.1597`** | **`+0.1960`** | **`41 / 44`** | `35 / 44` | **`39 / 39`** | `42 / 44` |
| **Doubly validated (`10`)** | **`10 / 10`** (`64` / `418`) | `42.5` | **`+0.2261`** | **`+0.1629`** | **`+0.1693`** | **`10 / 10`** | `9 / 10` | **`10 / 10`** | `10 / 10` |

Three physical findings follow directly from the `2,798` phased chromosomes:

1. **Stage D's `partial`-UDG transitions and `±100 kb` flanking extensions ride in *cis* on single chromosome copies:** Across all `71` loci, pairwise signed linkage between transversions and `partial`-UDG transitions (`median r = +0.2062`) and between interior markers and `±100 kb` flanks (`median r = +0.1597`) aligns strongly with Stage D's ancient branch signs (`68 / 71` clear `sign_flip_p <= 0.01` preserving all regional LD magnitudes).
2. **Symmetric intact separation vs. derived/ancestral branch asymmetry:** While `53 / 71` loci (`35 / 44` previously unaligned, `9 / 10` doubly validated) show intact chromosomes on both branches simultaneously at the strict `>= 85%` full-span threshold, inspecting all `18` loci below `>= 85%` on one branch shows zero branch extinction: every locus with aligned original defining markers (`17 / 17`) retains both competing branches clearly separated in living chromosomes (e.g., `loc_01_c01_14944191`: `orig A = 464` at `median f_A = 1.000` vs. `orig B = 52` at `0.294`; `loc_71_c22_46614274`: `orig A = 21` at `0.708` vs. `orig B = 132` at `0.302`; Denisovan-companion `loc_03_c01_31062584`: `orig A = 360` at `0.750` vs. `orig B = 300` at `0.000`). The asymmetric branch `f_A` values point to one tightly derived branch paired against a more internally subdivided or ancestral sister branch.
3. **Localized recombination edges and conserved third-branch backbones (`1-ba496115` highlight):** On flagship family **`1-ba496115`** (`loc_08_c01_101442367`, `chr1:101,442,367–101,653,125`, previously `0` Phase 3 alignment), `30` of `31` added markers align (`4` TV + `26` `partial`-UDG Ti; `9` flanking; `r = +0.238`, interior–flank `r = +0.186`, `p = 0.0025`). Living chromosomes separate into **`78` intact Branch A copies** (`102` original `C+A+~B`, `median f_A = 0.933`), **`133` intact Branch B copies** (`174` original `C+B+~A`, `median f_A = 0.067`), and `0` `C+A+B` copies. Of `30` spatial `A↔B` recombinants, `24` switch inside one `9.5 kb` interval immediately outside the original right boundary (`101,655,220–101,664,777 bp`). Crucially, among the `167` living `C+~A+~B` (core-only) chromosomes—modern counterparts to the `497` ancient core-positive / neither-extension observations—only `11 / 167` (`6.6%`) are spatial `A↔B` recombinants, while `147 / 167` (`88.0%`) sit on conserved intermediate backbones (`median f_A = 0.500`; globally the top conserved intermediate haplotype appears in `1,031` living copies, `248` `EUR` / `783` non-`EUR`), pointing to an intact ancestral or third lineage rather than recent `A↔B` recombination.

### Highlighted phased anatomy across the `10` doubly-validated loci and `chr1:31.1 Mb`

Every Stage D locus in [family_taxonomy_loci.tsv](family_taxonomy_loci.tsv) records three distinct core-positive complements side by side: strict zero-extension `C_strict_zero` (all aligned A alleles `0` and all aligned B alleles `0`), neither-full-branch `C_neither_full` (`C & ~full_A & ~full_B`), and total residual `C_residual` (`C \ (strict A ∪ strict B)`, which also includes `C+A+B` and full-branch/partial-rival hybrids). Separating them matters when interpreting ancestral forms: on `chr1:101.44–101.65 Mb` (`1-ba496115`, single aligned A and B markers, `CAB = 0`), all three definitions agree at `167` copies, whereas on multi-marker loci such as `chr10:26.19–26.53 Mb` (`0` `C_strict_zero` vs. `35` `C_neither_full` and `55` `C_residual`) or `chr5:92.20–93.55 Mb` (`2` vs. `33` and `43`), nearly all non-canonical core chromosomes carry partial extension alleles rather than a zero-extension ancestral core.

| Locus (GRCh37) | Prev P3 | Aligned (`TV/Ti`, `flk`) | Signed `r` (`int–flk`) | Intact `A / B` (`>=85%`) | Spatial recomb (`top bp`) | Orig `A / B / AB / C_strict_zero` (`C_neither_full`) | Top conserved other (`EUR`) |
|---|---|---:|---:|---:|---:|---:|---:|
| `chr1:31.06–31.20 Mb` (Denisovan) | `0` | `8` (`1/7`, `0`) | `+0.254` (`—`) | `0 / 435` | `0` (`—`) | `360 / 300 / 0 / 15` (`24`) | `1,211` (`323`) |
| `chr1:58.82–59.06 Mb` | `0` | `37` (`6/31`, `20`) | `+0.215` (`+0.108`) | `70 / 142` | `165` (`47` at `59.11–59.13 Mb`) | `217 / 329 / 0 / 154` (`241`) | `199` (`25`) |
| `chr1:101.44–101.65 Mb` (`1-ba496115`) | `0` | `30` (`4/26`, `9`) | `+0.238` (`+0.186`) | `78 / 133` | `30` (`24` at `101.66 Mb`) | `102 / 174 / 0 / 167` (`167`) | `1,031` (`248`) |
| `chr2:13.16–13.47 Mb` | `0` | `39` (`3/36`, `5`) | `+0.267` (`+0.193`) | `178 / 219` | `33` (`17` at `13.40–13.41 Mb`) | `88 / 232 / 0 / 146` (`630`) | `1,008` (`274`) |
| `chr5:92.20–93.55 Mb` (`coldspot`) | `0` | `46` (`6/40`, `9`) | `+0.320` (`+0.220`) | `674 / 100` | `223` (`119` at `93.58–93.61 Mb`) | `109 / 152 / 0 / 2` (`33`) | `319` (`104`) |
| `chr8:120.36–120.50 Mb` | `1` | `91` (`15/76`, `50`) | `+0.248` (`+0.179`) | `143 / 36` | `98` (`23` at `120.38 Mb`) | `160 / 96 / 0 / 1` (`82`) | `261` (`72`) |
| `chr9:6.20–6.72 Mb` | `0` | `64` (`12/52`, `8`) | `+0.166` (`+0.114`) | `35 / 161` | `24` (`8` at `6.25 Mb`) | `41 / 255 / 0 / 231` (`402`) | `230` (`26`) |
| `chr9:122.13–122.25 Mb` | `1` | `32` (`3/29`, `12`) | `+0.168` (`+0.084`) | `25 / 96` | `108` (`38` at `122.12 Mb`) | `88 / 144 / 0 / 22` (`253`) | `123` (`14`) |
| `chr10:26.19–26.53 Mb` | `1` | `78` (`11/67`, `39`) | `+0.195` (`+0.151`) | `78 / 86` | `13` (`5` at `26.47 Mb`) | `79 / 116 / 0 / 0` (`35`) | `281` (`24`) |
| `chr20:21.70–21.97 Mb` | `1` | `17` (`3/14`, `5`) | `+0.237` (`+0.175`) | `151 / 137` | `276` (`155` at `21.81 Mb`) | `306 / 140 / 0 / 29` (`361`) | `613` (`242`) |
| `chr22:46.61–46.80 Mb` | `0` | `48` (`1/47`, `6`) | `+0.089` (`+0.097`) | `0 / 72` | `12` (`8` at `46.81 Mb`) | `21 / 132 / 0 / 38` (`114`) | `1,557` (`289`) |

Full per-locus correlations, breakpoints, conserved haplotypes, and superpopulation breakdowns across all `71` Stage D and `30` Stage E loci are recorded in [family_taxonomy_loci.tsv](family_taxonomy_loci.tsv) and archived outside Git under `work/archives/family-taxonomy/phased_anatomy.json.gz`.

---

## 4. Verification and reproduction

All `8 / 8` synthetic and architecture tests in [test_family_taxonomy.py](../tests/test_family_taxonomy.py) and [test_architecture.py](../tests/test_architecture.py) passed before empirical scoring. Run the standalone standard-library verifier from the repository root:

```sh
python3 -BS -W error audits/verify_family_taxonomy.py --archive work/archives/family-taxonomy
PYTHONPATH=.:tests:"$DISCOVERY_ROOT" python3 -B -W error -m unittest test_family_taxonomy test_architecture -v
```
