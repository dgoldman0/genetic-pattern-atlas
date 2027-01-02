# Reverse-Direction Akbari-to-Atlas Discovery and Ancient-Only Haplotype Audit (Stage E)

Reversing the direction of discovery—searching for intact haplotype cores and competing branched families inside the high-coverage Akbari captures and testing them out of sample across the site-dated historical archive—recovers dozens of new branched autosomal lineage families and hundreds of new intact core intervals that the earlier historical survey missed, while keeping shuffled controls at zero admissions. Every newly discovered branched locus replicates across multiple archaeological sites with published burial dates, and every strand-unambiguous branched family recovers both competing sister branches on living phased chromosomes without leaving either branch extinct. Auditing all anciently replicated patterns against living reference chromosomes reveals that almost every aligned haplotype survives intact today, and that nearly all apparent modern absences arise when a single-template core test merges mutually exclusive sister branches or recombined sub-haplotypes across pseudohaploid draws rather than from widespread lineage extinction. All reverse-direction discovery, internal candidate screening, and modern reference checks leave the entire Akbari reserve untouched.

[Pre-registered design](AKBARI_DISCOVERY_DESIGN.md) · [Compact summary](akbari_discovery.json) · [Novel branched loci](akbari_novel_branches.tsv) · [Track 5 audit table](ancient_only_haplotypes.tsv) · [Runner](akbari_discovery.py) · [Standalone verifier](verify_akbari_discovery.py)

---

## 1. Scope, leakage isolation, and controls

This audit executes [AKBARI_DISCOVERY_DESIGN.md](AKBARI_DISCOVERY_DESIGN.md) (`SHA-256` `100aa6ea...`) across all `22` autosomes over the `139,195` shared autosomal transversions (`MAF < 0.25` in the `2,069`-person Atlas `reference` cohort; MHC and `8p23` masked; centromeres and `chr17q21.31` excluded):

* **Zero reserve spent (`reserve_spent = 0`):** Discovery uses strictly the `4,909` Akbari `role=test` representatives ([partition.tsv](../work/archives/akbari-branches/partition.tsv) `b2bfe54e...`). All `1,637` Akbari reserve groups (`2,023` people) remain untouched.
* **Independent multi-assay baseline and site-dated evaluation:** Both `LOCO PC1..PC10` and the ancestry/assay/coverage ridge-logistic baseline `M0` are fitted strictly on the untouched `2,069`-person Atlas `reference` cohort, preventing capture-to-shotgun extrapolation. Out-of-sample Tarone-Holm evaluation runs strictly on the `8,586` non-reference 45-panel Atlas connected family components spanning `2,642` distinct archaeological sites (`0` shared individuals, `0` shared sites, `0` shared capture pipelines with Akbari).
* **Zero shuffled admissions across all five test families (`0` suspended):** Independently permuting every marker (carrying missingness with calls) within `(assay, coverage, LOCO PC1..PC4)` strata separately in Akbari and Atlas yielded **`0` admissions** across all four reverse-discovery families (`0 / 38,903` `tier1_clear`, `0 / 6,202` `tier1_coldspot`, `0` `tier2b_clear`, `0` `tier2b_coldspot`) and **`0` admissions** in the Akbari-internal `Roles 0+1 → Role 2` candidate check.
* **Worker-count determinism:** The `12`-worker 22-autosome run (`511.57 s`, `OPENBLAS_NUM_THREADS=1`) reproduced serial in-process scoring byte-for-byte on `chr21` (`9232091d...`) and `chr22` (`5a4cf805...`).

---

## 2. Reverse-direction discovery (`Akbari 4,909 → Site-Dated 45-panel Atlas 8,586`)

Discovering on `4,909` high-coverage Akbari profiles and evaluating on the full `8,586`-component Atlas (`2×` larger evaluation cohort than the `4,293`-component half-splits of [MINI_Y_FAMILIES.md](MINI_Y_FAMILIES.md)) admits **`53,278` intact Tier 1 cores** and **`79` Tier 2B branched lineage families** (`FWER <= 0.05` across all four families combined), adding **`30` brand-new branched loci** and **`503` brand-new intact core intervals** not overlapping any union interval in [MINI_Y_FAMILIES.md](MINI_Y_FAMILIES.md):

| Reverse-direction family (`alpha`) | Tested (`testable`) | Admitted defs (`merged ivs`) | **Novel defs vs. `MINI_Y_FAMILIES`** | **Novel merged intervals** | Rare `< 3%` / `< 5%` / Mixed (novel) | Shuffled admitted (`tested`) |
|---|---:|---:|---:|---:|---|---:|
| **Tier 1 — Reciprocal Core (`clear`, `0.025`)** | `301,905` (`232,907`) | `42,995` (`4,784`) | **`679`** | **`479`** | `32` / `48` / `397` | `0` (`38,903`) |
| **Tier 1 — Coldspot (`0.005`)** | `32,101` (`25,711`) | `10,283` (`1,171`) | **`34`** | **`24`** | `3` / `4` / `17` | `0` (`6,202`) |
| **Tier 2B — Branched Family (`clear`, `0.015`)** | `339` (`147`) | `71` (`63`) | **`28`** | **`25`** | — | `0` (`0`) |
| **Tier 2B — Coldspot (`0.005`)** | `17` (`14`) | `8` (`8`) | **`5`** | **`5`** | — | `0` (`0`) |

### Top newly discovered site-dated branched loci (`33` novel definitions across `30` loci)

Every novel branched locus replicates across dozens to hundreds of independent site-dated Atlas communities with low cross-branch incompatibility (`incompat_ratio <= 1.5`). To prevent core-only individuals with zero observed branch-specific markers from supplying a branch date, carrier date spans below require at least one observed core marker, **at least one observed target branch-specific marker** (zero mismatches), and zero matching rival-branch markers; stricter complete-branch spans (all core and target branch markers observed) are reported alongside them in [akbari_novel_branches.tsv](akbari_novel_branches.tsv):

| Locus (GRCh37) | ID (`coldspot`) | `mc / ma / mb` | Atlas hits `A / B` (`sites A / B`) | Weaker / Pooled gain `> M1` (nats) | `incompat_ratio` | Branch-attributed Atlas date spans (`A` / `B`) |
|---|---|---|---:|---:|---:|---|
| `chr9:82,869,027–83,455,264` | `br_43996814710f2a86f134` (`0`) | `6 / 3 / 6` | `308 / 248` (`235 / 210`) | `+0.0 / +1,736.2` | `0.55` | `13,461 BCE–1845 CE` (`363`) / `12,071 BCE–1825 CE` (`152`) |
| `chr2:43,460,514–44,044,680` | `br_88ba4f6823795da84e70` (`0`) | `10 / 3 / 2` | `773 / 415` (`535 / 319`) | `+246.0 / +1,237.6` | `0.33` | `8408 BCE–1811 CE` (`98`) / `8756 BCE–1669 CE` (`82`) |
| `chr20:9,155,339–9,576,620` | `br_618336100e297d6e6a69` (`0`) | `11 / 3 / 4` | `220 / 260` (`170 / 212`) | **`+466.0 / +1,008.6`** | **`0.11`** | `5200 BCE–1725 CE` (`94`) / `7641 BCE–1733 CE` (`95`) |
| `chr14:66,795,952–67,878,125` | `br_99757777b81871620643` (`1`) | `7 / 5 / 1` | `910 / 119` (`573 / 108`) | `+106.6 / +658.8` | `0.81` | `8240 BCE–1833 CE` (`123`) / `23,640 BCE–1550 CE` (`13`) |
| `chr6:133,901,157–134,056,722` | `br_af7f0ef8eec28e8429ad` (`0`) | `2 / 2 / 3` | `462 / 244` (`323 / 202`) | `+190.9 / +649.5` | `0.83` | `6255 BCE–1725 CE` (`223`) / `12,071 BCE–1442 CE` (`51`) |
| `chr3:5,892,059–6,140,244` | `br_304b0aff45e5e8e108ae` (`0`) | `4 / 2 / 1` | `261 / 88` (`213 / 80`) | `+3.3 / +612.6` | `0.29` | `31,259 BCE–1783 CE` (`180`) / `6151 BCE–1845 CE` (`84`) |
| `chr2:205,192,185–205,685,674` | `br_a2fe2031045b5f4260a3` (`0`) | `7 / 2 / 1` | `348 / 241` (`283 / 200`) | `+71.7 / +609.4` | `0.63` | `9038 BCE–1850 CE` (`142`) / `43,925 BCE–1825 CE` (`168`) |
| `chr2:118,369,880–118,400,566` | `br_306a9333ffa6bfa4858c` (`0`) | `2 / 4 / 1` | `243 / 289` (`187 / 224`) | `+29.5 / +591.3` | `0.63` | `6153 BCE–1812 CE` (`45`) / `8128 BCE–1725 CE` (`197`) |
| `chr9:19,554,109–19,603,778` | `br_d79cf0e5c18f79cb7fae` (`0`) | `2 / 2 / 3` | `344 / 435` (`256 / 330`) | `+165.5 / +420.3` | `0.70` | `23,640 BCE–1592 CE` (`101`) / `12,505 BCE–1751 CE` (`123`) |
| `chr22:38,878,758–39,214,774` | `br_244bcc6908444b861c02` (`0`) | `2 / 3 / 1` | `59 / 225` (`55 / 184`) | `+43.4 / +393.5` | `0.30` | `3650 BCE–1250 CE` (`14`) / `31,642 BCE–1825 CE` (`166`) |

---

## 3. Leakage-free Akbari-internal reserve-ready candidates (`0` reserve spent)

Running Route 3 branched nomination strictly inside Akbari `Roles 0+1` (`3,282` reps) and evaluating strictly out-of-sample on Akbari `Role 2` (`1,627` reps) nominated `339` branched candidates (`0` shuffled), of which `18` cleared Role `2` competition (`Holm <= 0.025`, `0` shuffled passes). Just **`2` passing branched loci** lie outside all `MINI_Y_FAMILIES` and Part 1 Atlas-replicated branched intervals and are archived as leakage-free reserve-ready candidates without spending the `1,637` reserve:

* `br_5c7b40b73f7df3298314` (`chr9:7,541,338–7,545,181`, `2/1/1`, `Role 2` competition `Holm = 9.64 × 10⁻⁴`, `91` A-only, `78` B-only, `8` joint vs. `21.6` expected; `83` A / `122` B branch-attributed Atlas carriers spanning `5850 BCE–1725 CE` and `6613 BCE–1540 CE`, including `64` / `92` complete-branch carriers).
* `br_836ae6a5aafcd104d154` (`chr16:7,356,555–7,451,726`, `2/4/1`, `Role 2` competition `Holm = 2.53 × 10⁻³`, `105` A-only, `80` B-only, `20` joint vs. `34.4` expected, `vs_single = +94.8 nats`; `60` A / `64` B branch-attributed Atlas carriers spanning `7968 BCE–1562 CE` and `8128 BCE–1825 CE`, including `6` / `18` complete-branch carriers).

---

## 4. Track 5 — Ancient-only haplotype audit (`1,399` 1000G Phase 3 living donors)

Auditing all doubly-replicated ancient families—both Atlas→Akbari ([AKBARI_BRANCHES.md](AKBARI_BRANCHES.md), [AKBARI_FAMILIES.md](AKBARI_FAMILIES.md)) and reverse-direction Akbari→Atlas—against `2,798` phased chromosomes from `1,399` trio-screened 1000 Genomes Phase 3 living donors yields a sharply calibrated result:

| Ancient-replicated cohort | Total defs | Phase 3 aligned (`A/C`, `G/T`) | Modern present (`>= 6` copies) / Both branches | Depleted (`1–5` copies) | `repulsion_branch_composite` (`0` copies) | `extinct_decoupled` (`0` copies) | `extinct_allele_absent` (`0` copies) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Atlas → Akbari Tier 1** (`< 5%` / mixed) | `1,960` | `935` | `933` (`99.8%`) | `2` | `0` | `0` | `0` |
| **Atlas → Akbari Tier 2B** (`71` loci) | `103` | `6` | **`6 / 6`** (`3` zero-`AB`) | `0` | — | `0` | `0` |
| **Akbari → Atlas Tier 1** (`clear` + `coldspot`) | `53,278` | `36,414` | `35,967` (`98.8%`) | `211` | `114` | `121` | `1` |
| **Akbari → Atlas Tier 2B** (`clear` + `coldspot`) | `79` | `45` | **`45 / 45`** (`32` zero-`AB`) | `0` | — | `0` | `0` |

Three empirical cross-checks clarify what the `236` zero-copy Phase 3 cores (`114` `repulsion_branch_composite` + `121` `extinct_decoupled` + `1` `extinct_allele_absent`) actually represent:

1. **Every aligned branched family survives on both sister branches (`51 / 51`):** Across all `45` aligned reverse-direction and `6` aligned Atlas→Akbari Tier 2B branched families, **`51 / 51` recover both competing branches intact in Phase 3** (`35 / 51` with `0` recombinant `C+A+B` copies) and **`0 / 51`** show sister-branch extinction.
2. **Nearly all `0`-copy Tier 1 cores reflect `K = 1` composites of surviving sister branches or recombined sub-haplotypes, not extinct cis haplotypes:** Beyond the `114` cores explicitly flagged as `repulsion_branch_composite` (`>= 2` `(m - 1)` subsets with `>= 20` modern copies while `min_pair_cis <= 2`), inspecting all `122` remaining `0`-copy cores shows that `102 / 122` still retain at least one `(m - 1)` subset with `>= 10` living copies (e.g., 3-way recombined triangles where every pair exists in Phase 3 yet the 3-marker combination is `0`). Cross-checking all **`236 / 236`** zero-copy Phase 3 cores directly against the `101` high-coverage ancient diploids (`ce98b233...` / `diploid-6116618`) yields `75` trans-ambiguous `POSSIBLE` overlaps and only **`1 / 236` forced single-copy placement**: `core_d2aa7ce1340d6ebdfc98` (`chr1:238,286,612–238,357,976`, `3` markers inside the known `ancestral_retained_ils` locus, `1` forced `2900 BCE` shotgun `DG` carrier with oriented diploid dosages `[1, 2, 2]` against `0 / 2,798` modern copies).
3. **Genuine rare-core depletion and allele absence are rare and localized:** Only `1` aligned core (`core_682fdc5a0efeb198c09f`, `chr1:35,971,008–36,132,368`, `15` Atlas sites) includes a marker with `0 / 2,798` modern Phase 3 observations, and only `2 / 935` Atlas→Akbari rare (`< 5%`) cores (`core_9487e5025903e9348645` and `core_e821358686478f164831`, both on `chr4:156.87–157.12 Mb` adjacent to the newly discovered branched locus `br_4c06a2c7c11514294016`, `max_maf <= 0.021`) drop to `3–5 / 2,798` modern copies.

---

## 5. Verification and reproduction

The full compressed Stage E ledger (`akbari_discovery_ledger.json.gz`) is archived outside Git under `work/archives/akbari-discovery/` and mirrored on the compute host. Run the standalone standard-library verifier from the repository root:

```sh
python3 -BS -W error audits/verify_akbari_discovery.py --archive work/archives/akbari-discovery
```
