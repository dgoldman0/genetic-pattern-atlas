# Out-of-Sample Akbari Transfer of Remaining Atlas Lineage Cores, Nested Subclades, and Partial-Map Branched Families

Allowing partial marker coverage immediately opens almost four-fifths of the previously discovered branched autosomal lineage families to independent evaluation in the Akbari captures, multiplying the number of loci that clear both prediction and competition tests by an order of magnitude while maintaining zero false admissions under matched shuffling. The same independent cohort also replicates a large majority of the newly unlocked rare intact cores, mixed-polarity microhaplotypes, and asymmetric nested subclades from the Atlas survey, showing high containment of derived markers inside ancestral cores alongside thousands of core-carrying loci with large unexplained fractions that invite rival-branch searches. Dropping the handful of Akbari test profiles flagged by pattern-coherence quality control leaves every single branched-family admission unchanged. All of these genome-wide checks use only the existing test representatives, keeping the entire Akbari reserve untouched for downstream confirmation.

[Pre-registered design](AKBARI_FAMILIES_DESIGN.md) · [Compact summary](akbari_families.json) · [Partial-map Tier 2B table](akbari_partial_branches.tsv) · [Runner](akbari_families.py) · [Standalone verifier](verify_akbari_families.py)

---

## 1. Scope, controls, and determinism

This audit executes [AKBARI_FAMILIES_DESIGN.md](AKBARI_FAMILIES_DESIGN.md) (`SHA-256` `254ac8a8...`) on the `4,909` independent Akbari test representatives (`role=test` in [partition.tsv](../work/archives/akbari-branches/partition.tsv); `0` reserve groups touched) using models, `LOCO PC1..PC10` ancestry baselines (`M0`), single-marker competitors, and carrier thresholds fitted strictly on the frozen 45-panel Atlas (`91f503e7...`) and the archived [MINI_Y_FAMILIES.md](MINI_Y_FAMILIES.md) ledger (`a7e31e77...`).

* **Exact historical replay:** Before projecting any partial-map Tier 2B model onto the `139,195`-transversion shared Akbari map, every definition's full-marker historical fit reproduced its archived `pooled_gain_m1` to within `0.0001` nats.
* **Planted-truth unit tests & worker-count determinism:** All `5 / 5` tests in [test_family_transfer.py](../tests/test_family_transfer.py) and [test_architecture.py](../tests/test_architecture.py) passed before scoring. The `12`-worker run (`77.71 s`, `OPENBLAS_NUM_THREADS=1`) matched serial in-process scoring byte-for-byte on `chr21` (`9ef9e1a3...`) and `chr22` (`0cf7b6a2...`).
* **Zero shuffled admissions (`0` suspended families):** Across all five Holm-controlled test arms (`t2b_pred`, `t2b_comp`, `t1_full`, `t1_vs_bg`, `t2a`), the matched-stratum shuffled Akbari control produced **`0` admissions**.
* **Stage A QC sensitivity (`0` discordant calls):** Excluding the `9` `test`-role `qc_alert` profiles from [AKBARI_COHERENCE.md](AKBARI_COHERENCE.md) (`4,900` remaining test reps) yielded **`0` changed prediction decisions and `0` changed competition decisions** across all `172` partial-map Tier 2B definitions.

---

## 2. Partial-map Tier 2B branched families (`172` untested definitions across `108` intervals)

Restricting to definitions with `100%` of markers on the Akbari map in [AKBARI_BRANCHES.md](AKBARI_BRANCHES.md) tested only `36 / 256` definitions (`27` intervals), finding `4` prediction passes, `17` competition passes, and `1` definition passing both (`br_86420f36` on `chr10`). Projecting frozen historical fits onto partial shared subsets retaining `core >= 1`, `A >= 1`, and `B >= 1` unlocks **`172` additional definitions (`108` merged intervals; `208 / 256` total definitions across `130 / 164` merged intervals combined)**:

| Partial-map Tier 2B slice | Tested (`intervals`) | Gain `> M1` both (`> M0` both) | Prediction passed (`intervals`) | Competition passed (`intervals`) | **Same def passed BOTH (`intervals`)** | Either passed (`intervals`) | Shuffled passed |
|---|---:|---:|---:|---:|---:|---:|---:|
| Outside coldspots (`clear`) | `137` (`96`) | `101` (`99`) | `16` (`13`) | `56` (`42`) | **`11` (`8`)** | `61` (`47`) | `0` |
| Recombination coldspots | `35` (`21`) | `32` (`30`) | `7` (`3`) | `17` (`9`) | **`2` (`1`)** | `22` (`11`) | `0` |
| **All partial-map (`4,909` reps)** | **`172` (`108`)** | **`133` (`129`)** | **`23` (`15`)** | **`73` (`50`)** | **`13` (`9`)** | **`83` (`56`)** | **`0`** |
| QC-clean sensitivity (`4,900` reps) | `172` (`108`) | `132` (`129`) | `23` (`15`) | `73` (`50`) | `13` (`9`) | `83` (`56`) | — |

Combining [akbari_branches.tsv](akbari_branches.tsv) and [akbari_partial_branches.tsv](akbari_partial_branches.tsv), **`14` definitions across `10` distinct autosomal loci** now pass *both* strict Holm prediction (paired-neighbor mask beating single-template, ancestry `M0`, and best historical single marker) and strict Holm competition (`A` and `B` each enriched with core and mutually depleted on core carriers). The `9` newly unlocked doubly passing loci are:

| Locus (GRCh37) | Representative ID (`coldspot`) | Orig → Shared `c/a/b` | `vs_single` nats (`pred Holm`) | Joint / Expected (`comp Holm`) | `a_only / b_only` |
|---|---|---|---:|---:|---:|
| `chr1:58,883,610–59,055,260` | `br_bb70a21c25c94d80885d` (`0`; +1 overlapping def) | `3/5/3 → 2/4/3` | `+628.1` (`5.83 × 10⁻¹⁰`) | `88 / 163.0` (`4.44 × 10⁻³⁸`) | `254 / 449` |
| `chr1:101,442,367–101,653,125` | `br_ba496115aed33b617053` (`0`) | `3/4/1 → 3/1/1` | `+149.1` (`1.87 × 10⁻³`) | `23 / 64.2` (`3.07 × 10⁻¹⁷`) | `263 / 311` |
| `chr2:13,156,385–13,472,659` | `br_65a171d36bcd97965914` (`0`, `mc = 2`) | `2/6/3 → 2/6/2` | `+427.1` (`2.63 × 10⁻⁴`) | `26 / 58.9` (`8.69 × 10⁻¹⁵`) | `219 / 176` |
| `chr5:92,995,477–93,548,877` | `br_4db526b43924a07783fe` (`1`; +1 overlapping def) | `6/5/6 → 3/2/6` | **`+1,300.6`** (`6.18 × 10⁻²⁰`) | `13 / 32.3` (`7.87 × 10⁻⁹`) | `84 / 252` |
| `chr8:120,360,488–120,501,956` | `br_51897bd62e54be69d19b` (`0`, `mc = 2`) | `2/8/6 → 2/4/4` | `+763.9` (`1.13 × 10⁻⁷`) | `40 / 55.8` (`7.41 × 10⁻⁷`) | `466 / 41` |
| `chr9:6,202,701–6,719,060` | `br_18ab78764b4a443fae29` (`0`) | `3/6/4 → 2/5/1` | `+335.6` (`2.58 × 10⁻³`) | `39 / 74.6` (`2.04 × 10⁻¹¹`) | `199 / 403` |
| `chr9:122,133,105–122,253,740` | `br_ace611c38ff0acdb0483` (`0`, `mc = 2`) | `2/4/4 → 2/4/3` | `+594.8` (`9.66 × 10⁻¹³`) | `26 / 39.0` (`4.35 × 10⁻⁶`) | `51 / 179` |
| `chr20:21,703,615–21,968,219` | `br_12789350a3c8ad7d04bd` (`0`; +2 overlapping defs) | `4/3/6 → 4/3/2` | `+366.0` (`1.42 × 10⁻¹¹`) | `11 / 32.0` (`1.19 × 10⁻¹¹`) | `124 / 250` |
| `chr22:46,622,384–46,795,141` | `br_e5378ef7f6c50ae9a4d1` (`0`) | `4/7/7 → 3/6/1` | `+516.6` (`3.10 × 10⁻⁷`) | `49 / 72.2` (`7.67 × 10⁻⁵`) | `282 / 250` |

Two notable single-arm highlights directly guide Stage D densification:
* The Denisovan-companion branched family `br_f7a379599765996e8024` (`chr1:31.06–31.20 Mb`) clears competition at `Holm = 3.33 × 10⁻¹⁴` (`26` joint vs. `58.6` expected, `239` A-only, `130` B-only) while losing prediction on its `1`-marker shared core (`orig 3/2/3 → shared 1/2/2`), making it a prime candidate for native-map / transition densification.
* The `chr2:72.50–73.09 Mb` coldspot (`br_9a920f26`, `br_a974cde0`) delivers `+818.5` to `+936.1` nats over best single markers (`pred Holm <= 2.02 × 10⁻²⁹`), failing competition solely because `0` individuals had complete observations across all `17–18` shared markers (`complete = 0`).

---

## 3. Tier 1 rare (`< 5%` MAF) and mixed-polarity intact cores (`2,378` exact two-way definitions)

Across all `2,378` unique exact two-way (`AB ∩ BA`) rare/low-frequency or mixed-polarity cores retaining `>= 3` shared Akbari transversions (`Holm <= 0.015`, `0` shuffled passes):

| Tier 1 exact two-way slice | Tested (`full map`) | Passed `vs M0` + conditional (`intervals`) | Passed strict `vs best single SNP` (`intervals`) | Shuffled passed |
|---|---:|---:|---:|---:|
| Rare `< 3%` MAF (`clear`) | `277` (`182`) | `211` (`80`) — `76.2%` | `110` (`42`) — `39.7%` | `0` |
| Rare `< 3%` MAF (`coldspot`) | `112` (`82`) | `96` (`24`) — `85.7%` | `65` (`18`) — `58.0%` | `0` |
| Low-freq `3%–5%` MAF (`clear`) | `964` (`578`) | `817` (`245`) — `84.8%` | `609` (`175`) — `63.2%` | `0` |
| Low-freq `3%–5%` MAF (`coldspot`) | `359` (`199`) | `318` (`80`) — `88.6%` | `252` (`65`) — `70.2%` | `0` |
| Mixed-polarity (`clear`) | `571` (`435`) | `437` (`277`) — `76.5%` | `122` (`91`) — `21.4%` | `0` |
| Mixed-polarity (`coldspot`) | `95` (`74`) | `81` (`59`) — `85.3%` | `28` (`21`) — `29.5%` | `0` |
| **All primary Tier 1** | **`2,378` (`1,550`)** | **`1,960` (`681`) — `82.4%`** | **`1,186` (`364`) — `49.9%`** | **`0`** |

Over `82%` of rare and mixed-polarity intact cores replicate predictive enrichment over ancestry, assay, and coverage baselines across every leave-one-out marker cut, and half clear the stricter multi-marker synergy gate over the best individual marker—lower among mixed-polarity cores (`21%–30%`) largely because `3`-marker mixed cores have only two remaining markers per cut when one is hidden.

---

## 4. Tier 2A nested subclades and flanking extensions (`9,281` exact two-way definitions)

Across all `9,281` exact two-way (`AB ∩ BA`) Tier 2A extensions with `core_shared >= 2` and the extension marker present on the Akbari map (`Holm <= 0.015`, `0` shuffled passes):

| Tier 2A slice | Tested (`full map`) | Replicated (`%`) | Median containment `q_hat(C \| D)` | Strict nested (`q_hat >= 0.80`) | Rival-branch promotion candidates (`>=50` `C+~D`, `>=30%`) | Shuffled passed |
|---|---:|---:|---:|---:|---:|---:|
| Clear (`outside coldspots`) | `5,957` (`4,817`) | `4,718` (`79.2%`) | `0.904` | `3,532` | `4,061` | `0` |
| Coldspot (`low_recombination`) | `3,324` (`2,759`) | `2,323` (`69.9%`) | `0.936` | `1,897` | `1,995` | `0` |
| `interior_nested` | `3,224` (`2,554`) | `2,473` (`76.7%`) | `0.933` | `2,066` | `2,090` | `0` |
| `flanking_extension` | `6,057` (`5,022`) | `4,568` (`75.4%`) | `0.907` | `3,363` | `3,966` | `0` |
| **All Tier 2A** | **`9,281` (`7,576`)** | **`7,041` (`75.9%`)** | **`0.918`** | **`5,429`** | **`6,056`** | **`0`** |

The top rival-branch candidates include `chr10:26.19–26.30 Mb` (independently recovering the doubly validated `br_86420f36` branched locus) alongside high-carrier ancestral cores on `chr8:50.67 Mb` (`1,245` `C+~D` carriers), `chr2:31.63 Mb` (`1,036` `C+~D`), `chr12:103.34 Mb` (`944` `C+~D`), and `chr17:51.19 Mb` (`895` `C+~D`) where Stage D/E searches can look for competing sister branches.

---

## 5. Verification and reproduction

Run the standalone standard-library verifier from the repository root (`akbari_families_ledger.json.gz` is archived outside Git under `work/archives/akbari-families/`):

```sh
python3 -BS -W error audits/verify_akbari_families.py --archive work/archives/akbari-families
python3 -B -W error -m unittest tests/test_family_transfer.py tests/test_architecture.py -v
```
