# Geography-free discovery of autosomal lineage cores and branched families

Searching ancient genomes for tight autosomal allele patterns without regional filters recovers intact founder haplotypes, younger nested subclades, and competing branched lineage families across the genome, while keeping false discoveries absent on shuffled data. Earlier scans favored unchanged founder cores because tight frequency ceilings, minor-allele-only coding, a small holdout sample, and strict symmetry choked out rarer lineages, mixed-allele combinations, and evolving trees. In practice, separating intact cores from asymmetric downstream subclades and branched trees recovers evolving lineages across independent ancient communities without relaxing inheritance standards. Independent phased modern chromosomes and high-coverage ancient diploid genomes place nearly all aligned cores and the aligned branched families onto physical chromosomes, recovering competing descendant branches side by side with rare or absent recombinant copies.

---

## 1. Scope, inputs, and controls

This report executes the pre-registered design in [MINI_Y_FAMILIES_DESIGN.md](MINI_Y_FAMILIES_DESIGN.md) (`SHA-256` `a282d14bcdf3e7be54d0f222b6c291452478a67822f66797c5610095a89d3c40`) across all `22` autosomes. Regional labels, peak-region enrichment, and single-region confinement do not enter candidate nomination, model fitting, ranking, error-budget allocation, or admission. Every admitted core or branch must draw held-out carrier hits from at least two distinct archaeological sites (`sites >= 2`) and outperform a genome-wide ancestry and technical baseline (`M0`: `LOCO PC1..PC10`, assay class, and sample coverage fitted strictly on the separate `2,069`-person `reference` panel).

All computation ran read-only against the pinned 45-panel genotype bundle (`merge_manifest.tsv` `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`, `markers.snp` `8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0`), Genetic Networks collection `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`, and catalog pin `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` over autosomal transversions with reference `MAF < 0.25` outside the masked `chr6:25–35 Mb` (MHC) and `chr8:7–13 Mb` (`8p23`) intervals. After connected-component deduplication (`8,586` non-reference family components across `2,642` archaeological sites), a deterministic site-isolated split partitioned the data into two equal halves: **Half A** (`4,293` components, `1,320` sites) and **Half B** (`4,293` components, `1,322` sites), with `0` shared sites and `0` shared family components.

Three pre-scoring and runtime checks passed before inspecting empirical annotations:

* **Planted-truth synthetic controls (`12 / 12` tests in [test_mini_y_families.py](../tests/test_mini_y_families.py)):** Recovered planted signals across `< 3%` rare cores, mixed-polarity microhaplotypes (`1-0-1`), asymmetric nested subclades, `2`-marker ancestral cores split into two competing branches, and outer-flank recombination or low coverage. Unlinked ancestry clines and opposite-copy nulls produced zero false admissions, and Tarone-Holm matched exhaustive enumeration exactly.
* **Worker-count determinism:** Re-scoring chromosomes `21` and `22` serially in-process (`OPENBLAS_NUM_THREADS=1`) matched the `12`-worker pool byte-for-byte (`chr21` `255960ea9df93f951b5e44ba28dbc454ac129fb486d3a4cbfb2896f484c7cf01`, `chr22` `25ce19b143a66ae153a0d383124554702820ba2514cf5e3149effb2998532d3b`; full 22-autosome run `1,837.8 s` wall clock, `12.21 GiB` peak RSS).
* **Matched-stratum shuffled negative control (`0 / 831,535` admissions):** Independently permuting every marker (carrying missingness with calls) within `(assay, coverage, LOCO PC1..PC4)` strata separately in Half A and Half B yielded **`0` admissions across all `12` test families** (`AB|shuffle` + `BA|shuffle`).

---

## 2. Genome-wide admission and symmetric replication

Running the full pipeline in both directions (`AB`: discover on Half A, evaluate on Half B; `BA`: discover on Half B, evaluate on Half A) with halved per-direction Tarone-Holm budgets (`FWER <= 0.05` globally across clear and coldspot tiers combined) produced symmetric counts across directions and high locus-level replication.

| Family | Direction `AB` admitted / testable (total) | Direction `BA` admitted / testable (total) | Exact `AB ∩ BA` defs (`union`) | Merged intervals `AB` / `BA` / `union` | `AB` ivs overlapping `BA` (`BA` overlapping `AB`) | Shuffled `AB + BA` admitted / total |
|---|---:|---:|---:|---:|---:|---:|
| **Tier 1 — Reciprocal Core (`clear`)** | `64,475` / `391,318` (`818,446`) | `63,068` / `386,952` (`791,867`) | `36,483` (`91,060`) | `5,863` / `5,780` / `6,062` | `5,293` (`5,303`) | `0` / `682,482` |
| **Tier 2A — Nested / Flank (`clear`)** | `22,920` / `46,327` (`61,840`) | `23,068` / `45,424` (`60,692`) | `11,992` (`33,996`) | `1,887` / `1,882` / `2,185` | `1,568` (`1,570`) | `0` / `83,262` |
| **Tier 2B — Branched Family (`clear`)** | `107` / `251` (`457`) | `114` / `238` (`436`) | `15` (`206`) | `93` / `98` / `142` | `49` (`49`) | `0` / `2` |
| **Coldspot Tier 1 (`low_recombination`)** | `16,737` / `41,538` (`73,835`) | `16,683` / `41,404` (`71,571`) | `9,047` (`24,373`) | `1,426` / `1,393` / `1,533` | `1,278` (`1,275`) | `0` / `56,457` |
| **Coldspot Tier 2A (`low_recombination`)** | `10,192` / `16,093` (`17,163`) | `10,306` / `15,892` (`16,903`) | `5,294` (`15,204`) | `487` / `496` / `558` | `421` (`425`) | `0` / `9,332` |
| **Coldspot Tier 2B (`low_recombination`)** | `27` / `34` (`38`) | `26` / `34` (`39`) | `3` (`50`) | `24` / `24` / `33` | `15` (`15`) | `0` / `0` |

*Interval note:* Merged intervals for Tier 2A span `[min(core_bp, ext_bp), max(core_bp, ext_bp)]`; those `1,887` (`AB`) and `1,882` (`BA`) clear intervals encompass `6,026` (`AB`) and `6,154` (`BA`) distinct extension sites (`1,932` / `1,943` in `coldspot_t2a`). For Tier 2B, `49 / 93` (`AB`) and `49 / 98` (`BA`) clear branched intervals overlap an admitted branched family in the opposite direction (`105 / 206` union definitions lie inside these `49` two-way branched loci, alongside `15` exact marker-for-marker two-way definitions across `14` intervals). Because Route 3 partitions local `m >= 4` LD components independently in Half A and Half B, opposite directions routinely recover the same biological split with partially overlapping marker subsets (see Section 5).

### Breakdown by allele-frequency regime, polarity, and structure

Separating exact two-way (`AB ∩ BA`) Tier 1 admissions by maximum constituent reference MAF keeps rare founder haplotypes distinct from higher-frequency combinations that still pass the `pi_full <= 0.15` joint-frequency cap and `pooled_over_single > 0` multi-marker lift gate:

* **Rare (`< 3%` MAF):** `759` exact two-way clear cores (`1,821` `AB` / `1,624` `BA`) and `208` coldspot two-way cores, compared with `0 / 47,851` in the `587`-representative [MINI_Y_SURVEY.md](MINI_Y_SURVEY.md) scan.
* **Low frequency (`3%–5%` MAF):** `2,022` exact two-way clear cores (`3,689` `AB` / `3,457` `BA`) and `554` coldspot two-way cores. Combined `< 5%` clear admissions rise from `47` (`35` intervals) to `2,781` exact two-way definitions (`5,510` `AB` / `5,081` `BA`).
* **Moderate frequency (`5%–10%` MAF):** `9,389` exact two-way clear cores (`16,369` `AB` / `15,750` `BA`) and `2,765` coldspot two-way cores.
* **Common-component rare combinations (`10%–25%` MAF, joint `pi_full <= 0.15`):** `24,313` exact two-way clear cores (`42,596` `AB` / `42,237` `BA`) and `5,520` coldspot two-way cores.
* **Mixed-polarity microhaplotypes (`states` containing both `0` and `1`):** `713` exact two-way clear cores (`2,266` `AB` / `2,244` `BA`) and `119` coldspot two-way cores, entirely invisible under minor-allele-only coding.
* **Tier 2A composition (`11,992` exact two-way clear):** `3,772` `interior_nested` and `8,220` `flanking_extension`; `6,891` extend `2`-marker cores (`mc = 2`) and `5,101` extend `m >= 3` cores.
* **Tier 2B `2`-marker core rescue (`206` union clear / `50` coldspot):** `81 / 206` clear branched families (`7 / 15` exact two-way, `37 / 105` interval-two-way) and `17 / 50` coldspot branched families are anchored by a `2`-marker ancestral core (`mc = 2`) split into two competing descendant branches—a class unreachable by any `m >= 3` core-first search.

---

## 3. Recovery of prior benchmarks and archaic haplotypes

Joining the new admissions read-only against the frozen [MINI_Y_SURVEY.md](MINI_Y_SURVEY.md) ledgers (`cd1452c8...`), [mini_y_branches.tsv](mini_y_branches.tsv), and [archaic_supplement.json](archaic_supplement.json) tests whether relaxing the earlier bottlenecks recovers both known benchmarks and previously rejected physical lineages:

| Prior frozen benchmark | Definitions (`intervals`) | Exact definition match: `union` (`AB ∩ BA`) | Interval overlap: `union` (`AB ∩ BA`) | Merged benchmark intervals recovered: `union` (`AB ∩ BA`) |
|---|---:|---:|---:|---:|
| Prior clear admitted cores ([mini_y_cores.tsv](mini_y_cores.tsv)) | `47` (`35`) | `46 / 47` (`38 / 47`) | `47 / 47` (`47 / 47`) | `35 / 35` (`35 / 35`) |
| Prior coldspot admitted cores (`low_recombination`) | `16` (`7`) | `15 / 16` (`12 / 16`) | `16 / 16` (`16 / 16`) | `7 / 7` (`7 / 7`) |
| Prior modern-branch cores ([mini_y_branches.tsv](mini_y_branches.tsv), `0/33` admitted earlier) | `33` (`12`) | `21 / 33` (`8 / 33`) | `33 / 33` (`32 / 33`) | `12 / 12` (`11 / 12`) |
| Prior modern-phased clear cores (`2,162/2,183` rejected earlier) | `2,183` (`865`) | `785 / 2,183` (`453 / 2,183`) | `1,916 / 2,183` (`1,707 / 2,183`) | `717 / 865` (`613 / 865`) |
| Archaic companion haplotypes — all ([ARCHAIC.md](ARCHAIC.md)) | `73` | — | `70 / 73` any T1 (`68` clear, `23` coldspot) | `63 / 73` clear `AB ∩ BA` (`2` in Tier 2B) |
| Archaic companions — `MAF >= 5%` (`0/43` eligible at `< 5%` earlier) | `43` | — | `41 / 43` any T1 (`39` clear, `15` coldspot) | `37 / 43` clear `AB ∩ BA` (`1` in Tier 2B) |
| Archaic companions — `MAF < 5%` | `30` | — | `29 / 30` any T1 (`29` clear, `8` coldspot) | `26 / 30` clear `AB ∩ BA` (`1` in Tier 2B) |
| Catalog archaic / ILS annotations ([archaic_supplement.json](archaic_supplement.json)) | `231` | — | `210 / 231` clear union (`172 / 231` `AB ∩ BA`) | `15` overlap `tier2b_clear`, `1` `coldspot_t2b` |

The sole prior clear core not matched marker-for-marker (`core_beb0956566395803a0f3`, `6` markers on `chr20:40,615,883–40,743,136`) is superseded by its exact `7`-marker parent `core_f4cef619e449c083c9a2` (`core_2903319ca1d0a147fd91`), admitted in both `AB` and `BA`. All `33 / 33` modern-branch-bearing clear cores (`12 / 12` intervals) that failed the earlier `587`-representative test enter `tier1_clear` (`32 / 33` two-way at interval level), and `1,916 / 2,183` previously nominated modern-phased clear cores (`1,921 / 2,183` across clear tiers) overlap admitted clear loci.

---

## 4. Orthogonal checks on living phased and ancient diploid chromosomes

None of the modern phased donors or ancient diploid/trio genotypes entered discovery, ranking, or admission. Polarity mapping from minor-allele state (`states`) to first-assay-allele coordinates passed exact built-in self-checks on both orientations (`core_b70860c375c8b0c621c0` `first_allele = 000`: `134 / 134` phased copies; `core_b81a32884080e788d146` `first_allele = 111`: `120 / 120` phased copies). Across all `22` autosomes, every admitted marker appears in the `101`-individual ancient diploid/read grid (`68` shotgun `DG` + `33` read-archive, `97` representative, `12` external outside Atlas connected components, plus `4` Karasuk-3 parent-to-child transmitted copies), while non-palindromic `A/C` and `G/T` transversions align to the `1,399` trio-screened 1000 Genomes Phase 3 donors (`125,036 / 208,139` markers).

### Tier 1 exact two-way cores (`36,483` clear, `9,047` coldspot)

| Slice (`AB ∩ BA`) | Definitions | Phase 3 aligned | Phase `>= 1` copy (`>= 4` on `first`) | Phase Holm `<= 0.005` (`shuf`) | Ancient diploid / trio forced single-copy (`shuf`) | External `12` forced (`shuf`) | Karasuk-3 transmitted |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`tier1_clear` overall** | `36,483` | `10,082` | `10,079` (`10,068`) | `9,662` (`0`) | `18,777` (`1,551`) | `3,843` (`296`) | `3,683` |
| — `< 3%` MAF | `759` | `129` | `129` (`126`) | `123` (`0`) | `94` (`1`) | `14` (`0`) | `14` |
| — `3%–5%` MAF | `2,022` | `415` | `415` (`414`) | `393` (`0`) | `474` (`2`) | `48` (`1`) | `71` |
| — `5%–10%` MAF | `9,389` | `2,198` | `2,197` (`2,190`) | `2,103` (`0`) | `3,379` (`98`) | `467` (`10`) | `759` |
| — `10%–25%` MAF | `24,313` | `7,340` | `7,338` (`7,338`) | `7,043` (`0`) | `14,830` (`1,450`) | `3,314` (`285`) | `2,839` |
| — Minor-only polarity | `35,770` | `9,744` | `9,741` (`9,730`) | `9,358` (`0`) | `18,171` (`1,272`) | `3,613` (`210`) | `3,553` |
| — **Mixed polarity** | `713` | `338` | `338` (`338`) | `304` (`0`) | `606` (`279`) | `230` (`86`) | `130` |
| **`coldspot_t1` overall** | `9,047` | `2,562` | `2,560` (`2,558`) | `2,519` (`0`) | `4,692` (`307`) | `958` (`47`) | `910` |

In `tier1_clear`, `10,079 / 10,082` (`99.97%`) aligned two-way cores recur physically on living phased chromosomes, and `9,662 / 10,082` (`95.8%`) clear strict Holm FWER `<= 0.005` over all `10,082` tests with `0 / 10,082` passes under within-population marker permutation. Every MAF band sustains `94.7%–96.0%` Phase 3 Holm linkage, including `123 / 129` (`95.3%`) in the newly unlocked `< 3%` band and `304 / 338` (`89.9%`) among mixed-polarity microhaplotypes. On the `97` representative ancient diploids plus Karasuk-3, forced single-copy rates exceed the matched within-(`source|period`) site-permutation baseline across every band (`94` vs. `1` at `< 3%`, `474` vs. `2` at `3%–5%`, `3,379` vs. `98` at `5%–10%`, `14,830` vs. `1,450` at `10%–25%`, and `606` vs. `279` for mixed polarity, where the shuffled baseline is naturally higher because at least one constituent allele has `> 75%` frequency). Coldspot cores show even higher physical stability (`2,519 / 2,562 = 98.3%` Phase 3 Holm, `4,692 / 9,047 = 51.9%` forced ancient single-copy vs. `307 / 9,047` shuffled).

### Tier 2A exact two-way nested subclades and flanking extensions (`11,992` clear, `5,294` coldspot)

| Slice (`AB ∩ BA`) | Definitions | Phase 3 aligned | Phase `C+D >= 1` | Phase containment `>= 0.50` (`>= 0.80`) | Median containment (`n_ext >= 4`) | Strict nested subclade (`cont >= 0.80`, `core_frac < 0.80`) | Ancient diploid `C+D` forced (`shuf`) | Ancient diploid BOTH `C+D` & `C+~D` forced |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`tier2a_clear` overall** | `11,992` | `3,237` | `3,225` | `2,259` (`1,152`) | `0.689` | `293` | `4,579` (`101`) | `743` |
| — `interior_nested` | `3,772` | `966` | `958` | `676` (`380`) | `0.713` | `60` | `1,502` (`29`) | `123` |
| — `flanking_extension` | `8,220` | `2,271` | `2,267` | `1,583` (`772`) | `0.678` | `233` | `3,077` (`72`) | `620` |
| — `mc = 2` core | `6,891` | `2,293` | `2,293` | `1,673` (`886`) | `0.715` | `212` | `2,625` (`92`) | `447` |
| — `mc >= 3` core | `5,101` | `944` | `932` | `586` (`266`) | `0.629` | `81` | `1,954` (`9`) | `296` |
| **`coldspot_t2a` overall** | `5,294` | `1,865` | `1,860` | `1,475` (`688`) | `0.725` | `152` | `2,353` (`36`) | `332` |

Nearly every aligned Tier 2A extension co-occurs on the same living phased chromosome (`3,225 / 3,237` clear, `1,860 / 1,865` coldspot), with median phased containment `n(C+D) / n(D) = 0.689` (`0.725` in coldspots) and `4,579 / 11,992` forced single-copy placements in ancient diploids (`441` external outside Atlas) versus `101 / 11,992` in the shuffled control. In `743` clear cases (`332` coldspot), ancient diploids directly place *both* the derived haplotype (`C+D`) and the ancestral non-extension copy (`C+~D`) onto single ancient chromosomes.

### Tier 2B multi-branch families (`206` union clear, `50` union coldspot)

| Slice (`AB ∪ BA`) | Families | Phase full aligned (`both >= 1` / `each >= 2, <= 10% AB` / `zero C+A+B`) | Phase partial aligned (`both >= 1` / `each >= 2, <= 10% AB` / `zero C+A+B`) | Phase split test `p_excl <= 0.01` | Ancient diploid core forced | Ancient diploid BOTH `C+A` & `C+B` forced (`shuf`) | Strict `C+A+~B` & `C+B+~A` forced (`zero C+A+B`) | External `12` any (`both`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`tier2b_clear` overall** | `206` | `15` (`15` / `13` / `11`) | `65` (`65` / `55` / `44`) | `63 / 65` | `191 / 206` | `49 / 206` (`0`) | `34 / 206` (`32`) | `46` (`3`) |
| — Exact `AB ∩ BA` | `15` | `1` (`1` / `1` / `1`) | `4` (`4` / `4` / `3`) | `4 / 4` | `15 / 15` | `7 / 15` (`0`) | `5 / 15` (`4`) | `1` (`0`) |
| — Interval two-way (`49` loci) | `105` | `8` (`8` / `8` / `8`) | `31` (`31` / `30` / `26`) | `31 / 31` | `102 / 105` | `22 / 105` (`0`) | `16 / 105` (`15`) | `21` (`0`) |
| — **`mc = 2` ancestral core** | `81` | `7` (`7` / `5` / `4`) | `38` (`38` / `31` / `22`) | `36 / 38` | `77 / 81` | `24 / 81` (`0`) | `18 / 81` (`16`) | `20` (`1`) |
| — `mc >= 3` ancestral core | `125` | `8` (`8` / `8` / `7`) | `27` (`27` / `24` / `22`) | `27 / 27` | `114 / 125` | `25 / 125` (`0`) | `16 / 125` (`16`) | `26` (`2`) |
| **`coldspot_t2b` overall** | `50` | `1` (`1` / `1` / `1`) | `8` (`8` / `8` / `6`) | `8 / 8` | `46 / 50` | `16 / 50` (`0`) | `11 / 50` (`11`) | `10` (`1`) |

Every fully aligned (`15 / 15` clear, `1 / 1` coldspot) and partially aligned (`65 / 65` clear, `8 / 8` coldspot) Tier 2B branched family recovers *both* competing branches `C+A` and `C+B` on distinct living phased chromosomes. Within the `49` interval-two-way clear loci, `8 / 8` fully aligned families have `>= 2` copies of each branch and `0` `C+A+B` copies, and `31 / 31` partially aligned families clear the within-core population-stratified mutual-exclusivity exact test at `p <= 0.01`. On ancient diploids alone, `49 / 206` clear families (`16 / 50` coldspot) place both branches onto single ancient chromosome copies (`32 / 206` clear and `11 / 50` coldspot with explicit opposite-branch exclusion and zero `C+A+B` placements), compared with `0 / 206` (`0 / 50`) in the permuted-site control. Branched families anchored by `2`-marker cores (`mc = 2`, `81` clear) perform comparably to `mc >= 3` families (`38 / 38` aligned show both modern branches, `36 / 38` at `p_excl <= 0.01`, and `24 / 81` place both branches on single ancient diploid chromosomes vs. `0 / 81` shuffled).

---

## 5. Representative worked cases

The examples below illustrate the four classes unlocked by this design (all IDs and statistics recorded in [mini_y_families.json](mini_y_families.json)):

* **Exact two-way branched family with full Phase 3 support (`br_c1c208389bdceb24c15c`, `chr10:26,190,109–26,534,809`, `AB ∩ BA`):** Overlaps prior core `core_6de54c3ade99af5dc354`. A `4`-marker mixed-polarity core (`[1, 1, 1, 0]`) splits into a `5`-marker Branch A (`220` held-out hits across `156` sites) and a `2`-marker Branch B (`188` hits across `144` sites; weaker branch gain over `M1 = +110.8 nats`). On `2,798` living phased chromosomes, `250` copies carry the core, dividing into `79` `C+A`, `136` `C+B`, and `0` `C+A+B` (`p_excl = 1.46 × 10⁻¹⁷`).
* **Two-marker ancestral core split supported by both Phase 3 and ancient diploids (`br_66002b236f45fdd15809` in `BA` / `br_20588d6372e1c2601044` in `AB`, `chr1:198,071,724–198,544,313`, `0.15–0.24 cM`, interval-two-way):** In `BA`, a `2`-marker shared core splits into an `8`-marker Branch A (`296` hits, `208` sites) and a `2`-marker Branch B (`166` hits, `127` sites; weaker gain over `M1 = +175.5 nats`). Living phased donors show `1,187` core chromosomes splitting into `211` `C+A`, `358` `C+B`, and `0` `C+A+B` (`p_excl = 2.61 × 10⁻¹⁴`). High-coverage ancient diploids place both branches onto single chromosomes with opposite-branch exclusion (`2` `C+A+~B` dated `1225–1299 CE`, `3` in `AB` spanning `5625 BCE–1299 CE`; `1` `C+B+~A` dated `6020 BCE`; `0` `C+A+B`).
* **Exact two-way `2`-marker core splits (`br_172a564d1bfeb1bfe8bf`, `chr4:85,998,929–86,324,046` and `br_39ff904f349fe7dd6f0c`, `chr20:3,446,033–3,619,384`):** On `chr4`, a `2`-marker core splits into a `3`-marker Branch A (`108` hits, `95` sites) and `2`-marker Branch B (`307` hits, `234` sites; weaker gain `+90.6 nats`), matching `889` modern phased core chromosomes (`300` `C+A`, `381` `C+B`, `0` `C+A+B`, `p_excl = 2.58 × 10⁻²⁶`). On `chr20`, overlapping the Neanderthal-derived prior core `core_0fd7f064377a0328f7c5`, a `2`-marker core splits into a `4`-marker Branch A (`139` hits, `114` sites) and `1`-marker Branch B (`76` hits, `65` sites), with ancient diploids placing both `C+A+~B` (`1`) and `C+B+~A` (`1`) on single chromosomes (`0` `C+A+B`).
* **Branched families overlapping archaic companion haplotypes (`chr11:83.45–83.89 Mb` Neanderthal and `chr1:31.06–31.20 Mb` Denisovan):** Overlapping the `MAF >= 5%` Neanderthal companion `arch_0b6e61f86bcffae3`, both directions independently admit competing branches (`br_d4a69907388bb42cecba` in `AB`: `5`-marker core, `6`-marker A with `261` hits / `196` sites, `2`-marker B with `353` hits / `261` sites, weaker gain `+132.4 nats`; ancient diploids place `1` `C+A+~B` and `2` `C+B+~A`, `0` `C+A+B`; matched by `br_f94f208abb4e80b193fc` / `br_f8bf6c75c6716c796a61` in `BA`). Overlapping the `3%–5%` Denisovan companion `arch_4d93fe808b14ce80`, `br_f7a379599765996e8024` splits a `3`-marker core into `2`-marker A (`204` hits / `161` sites) and `3`-marker B (`226` hits / `157` sites, weaker gain `+197.3 nats`), with `1` `C+A+~B`, `1` `C+B+~A`, and `0` `C+A+B` forced in ancient diploids.
* **Mixed-polarity microhaplotype and rare `< 3%` intact core:** `core_7c6ec8935dd9e6c55627` (`chr7:32,248,910–32,363,512`, `AB ∩ BA`) pairs `5` alleles at `10.0%–14.2%` MAF in mixed polarity `[1, 1, 1, 1, 0]` (`pi_full = 0.116`, pooled gain over `M0 = +1,114.5 nats`, lift over best single marker `+585.3 nats`, `min_hits = 179`, `min_sites = 152`). At the opposite frequency extreme, `core_772cc11e2b9899e94bbd` (`chr14:97,995,064–98,086,867`, `AB ∩ BA`) combines `8` rare alleles (`0.84%–2.76%` MAF, `pi_full = 0.0156`, pooled gain `+594.7 nats`, lift over single marker `+359.2 nats`, `min_hits = 21`, `min_sites = 20`).

---

## 6. Limits and interpretation

* **Provenance of the `50 / 50` split:** Because the full `8,586`-component ancient archive had already been examined in earlier catalog studies, the site-isolated `AB` / `BA` split guards the newly fitted models and thresholds against within-study overfitting rather than supplying a fresh untouched ancient cohort. The `1,399` living Phase 3 donors, the `12` external ancient diploids outside Atlas components, and the `0 / 831,535` matched-stratum shuffled replay provide independent checks.
* **Frequency-band heterogeneity in Tier 1:** Two-thirds of exact two-way clear Tier 1 cores (`24,313 / 36,483`) contain at least one allele in `10%–25%` MAF. Although all satisfy joint `pi_full <= 0.15`, multi-marker lift over single variants, and `96.0%` Phase 3 Holm linkage, downstream historical queries should filter explicitly on `max(maf)` when targeting rare founder lineages (`< 3%`: `759`; `< 5%`: `2,781`).
* **Tier 2A polarity and recombination:** Route 4 tests minor alleles (`state = 1`) as asymmetric extensions (`0 / 11,992` major-allele extensions in Tier 2A), whereas Routes 1 and 3 admit mixed-polarity combinations. Because `8,220 / 11,992` two-way Tier 2A hits are flanking extensions, moderate phased containment (`median 0.689`) reflects real partial recombination between core and flank alongside stricter younger subclades (`293` clear aligned extensions with `containment >= 0.80` and `core_frac < 0.80`).
* **Marker-subset sensitivity in Tier 2B:** Only `15` clear branched families match identically across `AB` and `BA`, while `49 / 93` (`AB`) and `49 / 98` (`BA`) intervals overlap across directions. Treating interval-two-way branched loci (`49` clear, `15` coldspot) as the primary unit of locus replication avoids penalizing arbitrary SNP-subset choices inside dense LD clusters, while keeping exact two-way IDs (`15` clear, `3` coldspot) explicitly flagged.
* **Transversion-only primary grid and single-copy ambiguity:** Primary discovery excludes transitions to avoid ancient deamination artifacts and therefore misses transition-only branches (reserved for UDG-full and diploid follow-ups). Measured overlap on pseudohaploid genomes nominates a locus and does not resolve inheritance through one specific chromosome copy without diploid, phased, or family evidence.

---

## 7. Reproduction and archived evidence

Compact summary counts, top worked examples, and orthogonal annotation aggregates live in [mini_y_families.json](mini_y_families.json). The full compressed row-level admitted ledger (`mini_y_families_admitted.json.gz`, `25,141,438` bytes, `SHA-256` `a7e31e7707f12b4b11b9153b8db02acb01e3d314cf613bbb4039148d9b2fba7e`; uncompressed canonical JSON `SHA-256` `2aa6ffa71a71e51683a79599c8c8327a31c5975db77e341afe37d38cdfd15eb7`) and full per-family Tier 2B annotation table (`mini_y_families_annotations.json`) remain outside Git under `work/archives/mini-y-families/`. The frozen earlier survey ([MINI_Y_SURVEY_DESIGN.md](MINI_Y_SURVEY_DESIGN.md), [mini_y_cores.tsv](mini_y_cores.tsv), manifest `cd1452c8...`) remains unmodified.

```sh
# 1. Offline verification of design digest, determinism, zero shuffled passes, and invariants (stdlib only)
python3 -B -W error audits/verify_mini_y_families.py

# 2. Synthetic planted-truth controls and architecture boundaries
PYTHONPATH=.:$TOOLKIT:$TOOLKIT/genetic_kinship:$TOOLKIT/adaptive_kinship \
  python3 -B -W error -m unittest discover -s tests -p "test_mini_y_families.py"
python3 -B -W error -m unittest discover -s tests -p "test_architecture.py"

# 3. Full 22-autosome scan with chr21-22 in-process serial determinism check
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
PYTHONPATH=.:$TOOLKIT:$TOOLKIT/genetic_kinship:$TOOLKIT/adaptive_kinship \
  python3 -B -W error audits/mini_y_families.py \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --chroms 1-22 --verify-serial-chroms 21,22 --directions AB,BA \
  --workers 12 --n-boot 500 \
  --out work/archives/mini-y-families/mini_y_families_summary.json \
  --ledger-out work/archives/mini-y-families/mini_y_families_admitted.json.gz

# 4. Orthogonal join against Phase 3, ancient diploids, prior benchmarks, and archaic annotations
OPENBLAS_NUM_THREADS=1 PYTHONPATH=. \
  python3 -B -W error audits/mini_y_families_annotate.py \
  --summary work/archives/mini-y-families/mini_y_families_summary.json \
  --ledger work/archives/mini-y-families/mini_y_families_admitted.json.gz \
  --inputs-dir "$SURVEY_INPUTS" --phase-dir "$PHASE_DIR" \
  --diploid-dir "$DIPLOID_PREPARED" --diploid-manifest "$DIPLOID_MANIFEST" \
  --prior-survey-dir "$PRIOR_PRIMARY" --prior-branches-tsv audits/mini_y_branches.tsv \
  --archaic-json audits/archaic_supplement.json --workers 12 \
  --out work/archives/mini-y-families/mini_y_families_annotations.json \
  --merged-out audits/mini_y_families.json
```
