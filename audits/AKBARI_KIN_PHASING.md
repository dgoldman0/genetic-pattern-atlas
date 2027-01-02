# Akbari First-Degree Pedigree Resolution, Empirical UDG Transition Calibration, and Familial Branch Segregation

Window-level mismatch variance separates parent-offspring pairs from full siblings across the Akbari close-kin screening graph, recovering nuclear trios and multi-child families whose maternal mitochondrial lineages match their children without exception. Across those nuclear trios, partially damage-repaired captures show negligible excess cytosine-deamination error at rare sites and clear our transition calibration gate, opening transitions on damage-repaired captures for branch densification while keeping untreated-library guards separate. On withheld parental chromosome blocks, multi-child pooling and couple-restricted co-parent conditioning replicate earlier close-kin sparsity repair gains across every independent family component outside the reserve. In contrast, pseudohaploid nuclear trios and parent-offspring pairs show enriched familial co-segregation of intact branch patterns above unrelated pairs from distinct families—including dual-branch parent-offspring sharing on several previously unaligned loci—yet leave single-copy physical phase unresolved on their own because single-allele calls remain compatible with inheriting the core from one parent and a branch allele from the other.

[Pre-registered design](AKBARI_KIN_PHASING_DESIGN.md) · [Compact summary](akbari_kin_phasing.json) · [Resolved trios](akbari_pedigree_summary.tsv) · [Branch transmissions](akbari_branch_transmissions.tsv) · [Runner](akbari_kin_phasing.py) · [Standalone verifier](verify_akbari_kin_phasing.py)

---

## 1. First-degree pedigree resolution (`0` reserve pairs used)

Starting from `1,319` first-degree screening pairs (`joint_r_tv <= 0.78`) in [shared.tsv](../../genetic-networks/current/context/akbari/shared.tsv), excluding all `163` pairs involving any member of the `1,637` Akbari reserve groups left **`1,156` non-reserve candidate pairs across `1,406` individuals**. Across non-overlapping `15 Mb` autosomal transversion windows, calling the exact per-site binomial-variance model (`window_mismatch_stats` in [pedigree_phasing.py](../pattern_atlas/models/pedigree_phasing.py)) separated:

* **`382` Parent-Offspring (`PO`) pairs** (`sd_excess <= 0.055`, `dispersion <= 1.60`, `(frac_ibd0 + frac_ibd2) <= 0.08`)
* **`471` Full-Sibling (`FS`) pairs** (`sd_excess >= 0.085`, `dispersion >= 2.00`, `(frac_ibd0 + frac_ibd2) >= 0.12`)
* **`303` unresolved `ambiguous_1st` pairs** (excluded from trio and quartet construction)

After excluding `461` candidate parent pairs with `r_tv < 0.92`, `PO`/`FS` graph topology alone resolved **`36` directed M+F nuclear trios**, **`7` M+F multi-child nuclear quartets**, and **`46` multi-child parents** (`139` directed parent-to-child edges; [akbari_pedigree_summary.tsv](akbari_pedigree_summary.tsv)). Two independent audits withheld from pedigree resolution agree closely:
* **Maternal mitochondrial concordance:** **`31 / 31` (`100%`)** trios with both maternal and offspring `mt` calls share the exact published mitochondrial haplogroup label.
* **Published date gap:** Median `mean_ce(child) - mean_ce(parents)` is `0.0` years.
* **High-coverage nuclear quartets for future diploid calling (Option 5):** Among the `7` reconciled quartets, the highest-coverage families are `S47626_Fluffle.19_SQ.TW` + `S47625_Fluffle.19_SQ.TW` (`C`, `650 CE`, `2` children, `min_cov = 5.73x`) and `I31051.TW` + `I31053.TW` (`SW`, `700 BCE`, `2` children, `min_cov = 4.51x`).

---

## 2. Empirical Mendelian UDG transition calibration (`711,580` shared markers)

Evaluating all `36` non-reserve nuclear trios across `139,195` shared transversions and `572,385` shared transitions at sites where both parents observe the major allele (`F = 0, M = 0`) measures child discordant minor-allele draw rates for deamination-prone transitions (`C→T`, `G→A`) against non-deamination transitions (`T→C`, `A→G`) and MAF-matched transversions:

| Child UDG tier (`Akbari total`) | Ultra-rare `[0, 0.005)` TV rate (`n`) | `[0, 0.005)` `C→T / G→A` rate (`excess vs. TV`) | `[0, 0.005)` `T→C / A→G` rate | Pooled `[0, 0.05)` excess `C→T / G→A` vs. TV | Pooled `[0, 0.05)` excess `T→C / A→G` vs. TV | Pre-registered Stage D gate (`< 0.003`) |
|---|---:|---:|---:|---:|---:|---|
| **`partial`** (`8,017`) | `0.000435` (`618,176`) | `0.000529` (**`+0.000094`**) | `0.000382` | **`+0.002825`** | `-0.000256` | **Pass** |
| `USER,partial` (`1,063`) | `0.000339` (`38,296`) | `0.000846` (`+0.000507`) | `0.000623` | `+0.004739` | `+0.000102` | Miss (`+0.0047` pooled) |
| `tv_only_guard = 1` (`56`) | `0.000379` (`15,819`) | `0.001268` (`+0.000889`) | `0.000256` | `+0.003554` | `-0.000618` | Miss (untreated guard) |

Across the `382` classified `PO` pairs, `both_partial` pairs (`370` pairs) exhibit `r_ti / r_tv = 1.0101` (`r_tv = 0.7201`, `r_ti = 0.7274`, `+0.0073`), while `mixed_USER_partial` (`5` pairs) show `1.0183` and `both_USER` (`1` pair) `1.0282`. In the ultra-rare `[0, 0.005)` bin where within-bin CpG allele-frequency tilt is minimal, **`partial`-UDG captures show only `+0.000094` (`0.009%`) excess `C→T / G→A` discordance over transversions** (`9.5×` lower than `tv_only_guard = 1` at `+0.000889`), whereas the larger `+0.0025–0.0026` differences in `[0.005, 0.05)` largely reflect higher mean within-bin allele frequencies of hypermutable CpG transitions in the 1240K panel.

**Stage D operational gate:** Stage D evaluates transitions strictly on `partial`-UDG (`udg == "partial"`, `tv_only_guard == "0"`, `8,017 / 9,371` profiles) as a separate transition arm reported alongside the transversion-only arm, while excluding `tv_only_guard = 1` and `USER,partial` from transition nomination/evaluation to respect the pre-registered `< 0.003` threshold.

---

## 3. Independent `KIN_REPAIR` Module C1 replication (`46` multi-child parents, `7` couples)

Scoring withheld parental `2 cM` transversion blocks (`chr 1–22`) across all `46` non-reserve multi-child parents (`27` independent family components, `80,944` blocks, `5,293,902` sites) and `7` M+F couples (`6` independent components, `24,640` blocks, `1,643,176` sites, strictly restricted to each couple's shared full-sibling children) reproduces [KIN_REPAIR.md](KIN_REPAIR.md) on a completely independent ancient cohort:

| Stratum (`blocks / comps`) | Slice (`sites`) | `ref` Brier | `unrel_k` Brier | `best_child` Brier | `sib_exch` Brier | `coparent_exch` Brier | Primary contrast (`p`; comp wins) |
|---|---|---:|---:|---:|---:|---:|---|
| Multi-child parents (`80,944 / 27`) | `whole` (`5,293,902`) | `0.111370` | `0.119617` | `0.104077` | **`0.099919`** | — | `sib_exch` vs. `best_child`: **`-3.995%`** (`0.001`; **`27/27`**); vs. `unrel_k`: **`-16.468%`** (`0.001`; `27/27`) |
| Multi-child parents | `gap` (`177,853`) | `0.122100` | `0.130243` | `0.122100` | **`0.113248`** | — | `sib_exch` vs. `best_child`: **`-7.249%`** (`0.001`; **`27/27`**); vs. `unrel_k`: **`-13.049%`** (`0.001`; `27/27`) |
| Multi-child parents | `both` (`4,324,931`) | `0.109726` | `0.117994` | `0.102018` | **`0.097307`** | — | `sib_exch` vs. `best_child`: **`-4.618%`** (`0.001`; **`27/27`**) |
| M+F couples (`24,640 / 6`) | `whole` (`1,643,176`) | — | — | `0.103423` | `0.099079` | **`0.097226`** | `coparent_exch` vs. `sib_exch`: **`-1.870%`** (`0.001`; **`6/6`**) |
| M+F couples | `gap` (`60,825`) | — | — | `0.123856` | `0.115040` | **`0.114417`** | `coparent_exch` vs. `sib_exch`: **`-0.542%`** (`0.001`; **`6/6`**) |
| M+F couples | `both` (`1,400,341`) | — | — | `0.101825` | `0.097238` | **`0.095218`** | `coparent_exch` vs. `sib_exch`: **`-2.077%`** (`0.001`; **`6/6`**) |

Every independent family component (`27 / 27` for `sib_exch` vs. `best_child` and `unrel_k`; `6 / 6` across whole-block, gap, and overlap slices for couple-restricted `coparent_exch` vs. `sib_exch`) improves, supporting the transfer of Mendelian multi-child pooling and co-parent conditioning across assays and cohorts.

---

## 4. Familial branch co-segregation across `208` Akbari-testable Tier 2B definitions

Across the `36` non-reserve nuclear trios, all `382` classified `PO` pairs, and `471` full-sibling pairs ([akbari_branch_transmissions.tsv](akbari_branch_transmissions.tsv)), compared against `99` matched-region component-excluded unrelated shuffles (excluding the child and all kin-component members from synthetic parent and pair draws):

* **Interpretive boundary — familial co-segregation, not forced physical phase:** On pseudohaploid calls (one random allele per site), observing `0` alleles in a co-parent does not exclude that co-parent from carrying a branch or core allele on its unobserved chromosome copy. A matching trio or parent-offspring pattern therefore remains compatible with trans inheritance (inheriting the core from one parent and an extension allele from the other, tested explicitly in [test_pedigree_phasing.py](../tests/test_pedigree_phasing.py)). Consequently, the counts below quantify **familial co-segregation consistent with intact transmission**; physical single-copy phase still requires diploid genotypes (as in [MINI_Y_DIPLOID.md](MINI_Y_DIPLOID.md)) or phased reference chromosomes.
* **Nuclear trio enrichment (`5.21×` above component-excluded shuffles):** Observed trio matches total **`21` (`11` `C+A` + `10` `C+B`) across `17 / 208` definitions**, compared with **`4.03` (`2.08` `A` + `1.95` `B`)** across `99` component-excluded shuffles (`0 / 208` dual-branch in trios vs. `0.02` shuffled). Notable single-branch trio matches on previously unaligned loci include the doubly passed `chr5:92.99–93.55 Mb` coldspot (`br_4db526b4` and `br_cf3db658`, driven by one mother-child pair; `tx_a = 1` vs. `0.00` shuffled) and `chr10:72.83–72.98 Mb` (`br_6c4195b7`, `tx_a = 2` vs. `0.25` shuffled).
* **All classified `PO` pairs (`382` pairs; `5.34×` enrichment and `5` dual-branch definitions):** Across all `382` classified `PO` pairs, exact intact branch co-sharing totals **`118` matches (`54` `A` + `64` `B`) across `55 / 208` definitions** versus **`22.11` (`10.17` `A` + `11.94` `B`)** under component-excluded unrelated-pair shuffles. Five definitions (`5 / 208` vs. `0.43` shuffled expectation) observe **both competing branches** in distinct parent-offspring pairs—all five already carry ancient diploid both-branch evidence while previously lacking Phase 3 alignment:
  * `br_ba496115aed33b617053` (`1-ba496115`, `chr1:101.44–101.65 Mb`, doubly passed in Stage B; `5` of `8` defining markers on Akbari): Branch A in `I42816.TW`–`I43065.TW` (`SW`, `600`/`450 BCE`, `excluded` role) and Branch B in `I34388.TW`–`I34404.TW` (`SE`, `750 CE`, `group_member`).
  * `br_f7a379599765996e8024` (`chr1:31.06–31.20 Mb`, Denisovan-companion locus, competition pass): Branch A in `I40842.TW`–`I40864.TW` (`SW`, `600 BCE`) and Branch B in `I32403.TW`–`I33253.TW` (`E`, `300`/`275 BCE`).
  * `br_4d8d6116765ba1966e26` (`chr1:15.81–16.08 Mb`, competition pass): `2` Branch A pairs (`SW` `450 BCE`, `C` `1050 CE`) and `1` Branch B pair (`C` `1050 CE`).
  * `br_92b3df0cbd1f89609232` (`chr2:235.67–235.70 Mb`, competition pass): `5` Branch A pairs (`1800 BCE–500 CE`) and `3` Branch B pairs (`600 BCE–850 CE`).
  * `br_ec3d9413f94cd5202831` (`chr12:63.53–63.60 Mb`): `1` Branch A pair (`SW` `2000 BCE`) and `2` Branch B pairs (`SW` `650 BCE`, `C` `850 CE`).
* **Full-sibling opposite-branch segregation stays at null:** Across `471` `FS` pairs, `11` opposite-branch segregations across `9` definitions match the `12.25` component-excluded shuffled expectation.

---

## 5. Verification and determinism

All `9 / 9` synthetic and architecture tests in [test_pedigree_phasing.py](../tests/test_pedigree_phasing.py) and [test_architecture.py](../tests/test_architecture.py) passed before scoring. The `12`-worker run (`78.69 s`, `OPENBLAS_NUM_THREADS=1`) matched serial in-process scoring byte-for-byte on `chr21` (`d1b5f910...`) and `chr22` (`359f5393...`).

```sh
python3 -BS -W error audits/verify_akbari_kin_phasing.py --archive work/archives/akbari-kin-phasing
PYTHONPATH=.:tests:/media/projectspace/genetic-network-discovery python3 -B -W error -m unittest test_pedigree_phasing test_architecture -v
```
