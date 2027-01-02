# Genome-Wide Native-Map and UDG-Calibrated Transition Densification of Replicated Branched Families

Scanning the full native marker map around every branched autosomal lineage family that replicated in the Akbari captures adds dense branch-distinguishing markers across every single locus while keeping false discoveries absent across all shuffled controls. Native-only transversions outside the shared historical panel expand nearly every family, and opening transitions strictly on partially damage-repaired captures multiplies branch marker density severalfold with virtually complete directional agreement on shared sites in the independent historical archive. Because every transition and almost all added transversions avoid strand-ambiguous base pairs, every previously unaligned branched locus gains multiple strand-safe markers that open direct comparison against modern phased reference chromosomes. All discovery and evaluation stays inside the existing split of the Akbari test set, leaving the entire Akbari reserve untouched.

[Pre-registered design](BRANCH_DENSIFICATION_DESIGN.md) · [Compact summary](branch_densification.json) · [Per-locus table](branch_densification_loci.tsv) · [Runner](branch_densification.py) · [Standalone verifier](verify_branch_densification.py)

---

## 1. Scope, calibration gates, and controls

This audit executes [BRANCH_DENSIFICATION_DESIGN.md](BRANCH_DENSIFICATION_DESIGN.md) (`SHA-256` `cec88940...`) across all `71` Akbari-replicated Tier 2B merged loci (`103` definitions spanning `20` autosomes that cleared prediction or competition in [AKBARI_BRANCHES.md](AKBARI_BRANCHES.md) or [AKBARI_FAMILIES.md](AKBARI_FAMILIES.md); `67` loci outside the `5` regions previously expanded on transversions in [BRANCH_CONFIGURATIONS.md](BRANCH_CONFIGURATIONS.md)).

* **Strict role separation (`0` reserve groups used):** All marker nomination runs strictly within Discovery Roles `0` (`1,623` TV / `1,389` `partial`-UDG) and `1` (`1,659` TV / `1,413` `partial`-UDG) of the `4,909` Akbari test representatives, freezing marker lists and signs before touching Evaluation Role `2` (`1,627` TV / `1,402` `partial`-UDG). None of the `1,637` Akbari reserve groups are accessed.
* **Stage C UDG calibration gate:** Arm 2 (transitions) restricts both nomination and evaluation strictly to `udg == "partial"` & `tv_only_guard == "0"` profiles (`4,204 / 4,909` test reps), the tier that cleared the `< 0.003` Mendelian deamination gate in [AKBARI_KIN_PHASING.md](AKBARI_KIN_PHASING.md).
* **Role `2` tail resolution (`M_nominated > 250` Monte Carlo floor amendment):** Scaling from `5` regions to `71` loci yields `603` TV and `3,142` transition nominations (`M_nominated > 250`), where a fixed `9,999`-permutation floor (`10⁻⁴`) cannot mathematically clear Holm at `alpha = 0.025` (`0.025 / 603 = 4.1 × 10⁻⁵`). We therefore added the Skovgaard (1987) / Booth–Butler (1990) exact conditional permutation double-saddlepoint (`skovgaard_permutation_p` in [branch_configurations.py](../pattern_atlas/models/branch_configurations.py), validated against direct exact permutations on skewed rare stratified samples in [test_branch_configurations.py](../tests/test_branch_configurations.py)) and required **both** `Holm(p_sp) <= 0.025` and `hits_perm == 0` across `9,999` direct within-stratum permutations.
* **Zero shuffled nominations and admissions (`5` full replays):** Permuting candidate target markers within `(role, stratum)` while holding real defining-marker branch contrasts intact across `5` independent full discovery-and-evaluation replays produced **`[0, 0, 0, 0, 0]` nominations and `[0, 0, 0, 0, 0]` passes** in both Arm 1 (TV) and Arm 2 (`partial`-UDG transitions).
* **Worker-count determinism:** The `12`-worker run (`121.08 s`, `OPENBLAS_NUM_THREADS=1`) reproduced serial in-process scoring byte-for-byte on `chr18` (`eed9431c...`) and `chr21` (`e2a9cad6...`).

---

## 2. Genome-wide marker densification across `71` replicated Tier 2B loci

Within `±100 kb` of the `71` merged loci on the `1,150,639`-marker native Akbari map (`TGENO.snp` `1189e253...`), scanning `2,635` non-defining transversions and `12,002` non-defining transitions recovered **`3,162` replicated branch-distinguishing markers** (`521` TVs + `2,641` `partial`-UDG transitions), raising median branch-informative marker count per locus from `7` original shared defining markers by **`+42` added markers** (`+6` TVs, `+35` transitions; range `+8` to `+96`):

| Arm (`alpha = 0.025` Holm) | Candidates scanned | Nominated (`Roles 0 & 1`) | Passed Role `2` (`new 67 loci`) | Shared 1240K / Native-only | Interior / Flank (`±100 kb`) | Non-palindromic | Independent 45-panel Atlas same sign (`\|z\| >= 3`) | Loci gaining `>= 1` (`>= 5`) | Shuffled passed (`5` replays) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **Arm 1 — Transversions** (`4,909` reps) | `2,635` | `603` | **`521`** (`478`) | `239` / `282` | `334` / `187` | `485` | **`239 / 239`** (`237 / 239`) | `70 / 71` (`49 / 71`) | `0, 0, 0, 0, 0` |
| **Arm 2 — `partial`-UDG Transitions** (`4,204` reps) | `12,002` | `3,142` | **`2,641`** (`2,436`) | `1,678` / `963` | `1,892` / `749` | `2,641` | **`1,674 / 1,678`** (`1,659 / 1,678`) | `71 / 71` (`71 / 71`) | `0, 0, 0, 0, 0` |
| **Combined (`71` loci)** | **`14,637`** | **`3,745`** | **`3,162`** (`2,914`) | `1,917` / `1,245` | `2,226` / `936` | **`3,126`** | **`1,913 / 1,917`** (`1,896 / 1,917`) | **`71 / 71`** (`71 / 71`) | **`0` / `0`** |

Three structural findings stand out across the `71` loci:

1. **Independent historical Atlas concordance aligns across both transversions and `partial`-UDG transitions:** Across all `239` passing shared transversions scored in the separate `8,586`-component 45-panel Atlas, **`239 / 239`** (`100%`) align in sign (`237 / 239` at `|z_atlas| >= 3.0`). Across all `1,678` passing shared `partial`-UDG transitions—even though the 45-panel Atlas pools mixed UDG and non-UDG captures—**`1,674 / 1,678`** (`99.8%`) align in sign and **`1,659 / 1,678`** (`98.9%`) reach `|z_atlas| >= 3.0` in the same direction, weighing against post-mortem deamination driving Arm 2 calls.
2. **Resolution of the Phase 3 strand-ambiguity bottleneck (`44 / 44` loci gain non-palindromic markers):** Of the `71` loci, `44` previously lacked Phase 3 alignment because defining `A/T` or `C/G` transversions were palindromic or absent from the reference grid. Every single one of those **`44 / 44` unaligned loci** gains **`>= 5` non-palindromic branch-distinguishing markers** (`3,126` total non-palindromic additions across all `71` loci: `485` `A/C` or `G/T` TVs plus `2,641` `A/G` or `C/T` transitions). Because the existing frozen Phase 3 reader ([phase3.py](../pattern_atlas/adapters/phase3.py)) excludes transitions, that TV-only grid covers `>= 1` added marker on `32 / 44` unaligned loci and `>= 5` on `9 / 44`; realizing all `44 / 44` loci therefore requires a transition-aware Phase 3 alignment against the full 1000 Genomes 1240K reference.
3. **Native-only and flanking span extensions:** Over a third of passing markers (`1,245 / 3,162`: `282` TVs + `963` transitions) lie on the native Akbari Twist1.44M/v4.0 map outside the historical 1240K grid, and `936 / 3,162` (`187` TVs + `749` transitions) extend branches into the `±100 kb` flanks beyond the original defining spans.

---

## 3. Densification of the `10` doubly-validated loci and highlighted families

Every doubly-passing branched locus from [AKBARI_BRANCHES.md](AKBARI_BRANCHES.md) and [AKBARI_FAMILIES.md](AKBARI_FAMILIES.md)—including all `6` that were previously unaligned in Phase 3—gains dense non-palindromic branch markers (full `71`-locus breakdown in [branch_densification_loci.tsv](branch_densification_loci.tsv)):

| Locus (GRCh37) | Prev Phase 3 | Orig shared markers | Added TV (`native`) | Added `partial`-UDG Ti (`native`) | Total added (`non-palindromic`) | Extended span (GRCh37) |
|---|---|---:|---:|---:|---:|---|
| `chr1:58,824,110–59,055,260` | `0` | `12` | `+6` (`3`) | `+31` (`14`) | `+37` (`37`) | `58,824,110–59,153,010` |
| `chr1:101,442,367–101,653,125` | `0` | `5` | `+4` (`3`) | `+27` (`6`) | `+31` (`31`) | `101,350,306–101,675,844` |
| `chr2:13,156,385–13,472,659` | `0` | `10` | `+3` (`2`) | `+36` (`15`) | `+39` (`39`) | `13,146,645–13,486,778` |
| `chr5:92,201,702–93,548,877` (`coldspot`) | `0` | `12` | `+8` (`5`) | `+41` (`10`) | `+49` (`49`) | `92,201,702–93,643,116` |
| `chr8:120,360,488–120,501,956` | `1` | `10` | `+20` (`8`) | `+76` (`38`) | **`+96`** (`92`) | `120,294,297–120,597,417` |
| `chr9:6,202,701–6,719,060` | `0` | `8` | `+13` (`10`) | `+52` (`28`) | `+65` (`64`) | `6,149,006–6,719,060` |
| `chr9:122,133,105–122,253,740` | `1` | `9` | `+4` (`1`) | `+29` (`12`) | `+33` (`32`) | `122,035,992–122,319,889` |
| `chr10:26,190,109–26,534,809` (`in_prev5`) | `1` | `11` | `+12` (`4`) | `+67` (`21`) | `+79` (`78`) | `26,167,135–26,631,707` |
| `chr20:21,703,615–21,968,219` | `1` | `9` | `+3` (`2`) | `+14` (`5`) | `+17` (`17`) | `21,623,171–22,043,921` |
| `chr22:46,614,274–46,795,141` | `0` | `10` | `+1` (`1`) | `+47` (`8`) | `+48` (`48`) | `46,591,752–46,817,565` |

Among single-arm loci highlighted in Stage B, the Denisovan-companion branched locus on `chr1:31,062,584–31,201,980` (`br_f7a37959`, previously `5` shared markers and `0` Phase 3 alignment) gains **`+8` interior non-palindromic markers** (`+1` native-only TV + `+7` `partial`-UDG transitions), and the `chr2:72,490,319–73,089,477` coldspot (previously unaligned in Phase 3) gains **`+63` non-palindromic markers** (`+11` TVs + `+52` `partial`-UDG transitions).

---

## 4. Verification and reproduction

The full per-marker nomination and evaluation ledger (`densification_markers.tsv.gz`, `3,745` rows) is archived outside Git under `work/archives/branch-densification/` and mirrored on the compute host. Run the standalone standard-library verifier from the repository root:

```sh
python3 -BS -W error audits/verify_branch_densification.py --archive work/archives/branch-densification
```
