# Akbari First-Degree Pedigree Resolution, Empirical UDG Transition Calibration, and Familial Branch Segregation

Window-level mismatch variance cleanly separates parent-offspring pairs from full siblings across the Akbari close-kin screening graph, recovering nuclear trios and multi-child families whose maternal mitochondrial lineages match their children without exception. Across those nuclear trios, partially damage-repaired captures show negligible excess cytosine-deamination error at rare sites and clear our transition calibration gate, opening transitions on damage-repaired captures for branch densification while keeping untreated-library guards separate. On withheld parental chromosome blocks, multi-child pooling and co-parent conditioning replicate earlier close-kin sparsity repair gains across every independent family component outside the reserve. In contrast, pseudohaploid nuclear trios show enriched familial co-segregation of single branches above unrelated pairs, yet leave single-copy physical phase unresolved on their own—because single-allele observations in a co-parent remain compatible with inheriting the core from one parent and a branch allele from the other—and remain underpowered to observe both competing branches within the same locus.

[Pre-registered design](AKBARI_KIN_PHASING_DESIGN.md) · [Compact summary](akbari_kin_phasing.json) · [Resolved trios](akbari_pedigree_summary.tsv) · [Branch transmissions](akbari_branch_transmissions.tsv) · [Runner](akbari_kin_phasing.py) · [Standalone verifier](verify_akbari_kin_phasing.py)

---

## 1. First-degree pedigree resolution (`0` reserve pairs used)

Starting from `1,319` first-degree screening pairs (`joint_r_tv <= 0.78`) in [shared.tsv](../../genetic-networks/current/context/akbari/shared.tsv), excluding all `163` pairs involving any member of the `1,637` Akbari reserve groups left **`1,156` non-reserve candidate pairs across `1,406` individuals**. Across non-overlapping `15 Mb` autosomal transversion windows, exact binomial-variance-standardized dispersion separated:

* **`487` Parent-Offspring (`PO`) pairs** (`sd_excess <= 0.055`, `dispersion <= 1.60`, `(frac_ibd0 + frac_ibd2) <= 0.08`)
* **`464` Full-Sibling (`FS`) pairs** (`sd_excess >= 0.085`, `dispersion >= 2.00`, `(frac_ibd0 + frac_ibd2) >= 0.12`)
* **`205` unresolved `ambiguous_1st` pairs** (excluded from trio and quartet construction)

After excluding `461` candidate parent pairs with `r_tv < 0.92`, `PO`/`FS` graph topology alone resolved **`54` directed M+F nuclear trios**, **`14` M+F multi-child nuclear quartets**, and **`65` verified multi-child parents** (`191` directed parent-to-child edges; [akbari_pedigree_summary.tsv](akbari_pedigree_summary.tsv)). Two independent audits withheld from pedigree resolution agree closely:
* **Maternal mitochondrial concordance:** **`47 / 47` (`100%`)** trios with both maternal and offspring `mt` calls share the exact published mitochondrial haplogroup label.
* **Published date gap:** Median `mean_ce(child) - mean_ce(parents)` is `0.0` years.
* **High-coverage nuclear quartets for future diploid calling (Option 5):** Among the `14` verified quartets, the highest-coverage families are `I46334.TW` + `I45532.TW` (`SW`, `650 BCE`, `2` children, `min_cov = 9.58x`), `S47626_Fluffle.19_SQ.TW` + `S47625_Fluffle.19_SQ.TW` (`C`, `650 CE`, `2` children, `min_cov = 5.73x`), and `I31051.TW` + `I31053.TW` (`SW`, `700 BCE`, `2` children, `min_cov = 4.51x`).

---

## 2. Empirical Mendelian UDG transition calibration (`711,580` shared markers)

Evaluating all `54` verified non-reserve nuclear trios across `139,195` shared transversions and `572,385` shared transitions at sites where both parents observe the major allele (`F = 0, M = 0`) measures child discordant minor-allele draw rates for deamination-prone transitions (`C→T`, `G→A`) against non-deamination transitions (`T→C`, `A→G`) and MAF-matched transversions:

| Child UDG tier (`trios`) | Ultra-rare `[0, 0.005)` TV rate (`n`) | `[0, 0.005)` `C→T / G→A` rate (`excess vs. TV`) | `[0, 0.005)` `T→C / A→G` rate | Pooled `[0, 0.05)` excess `C→T / G→A` vs. TV | Pooled `[0, 0.05)` excess `T→C / A→G` vs. TV | Pre-registered Stage D gate (`< 0.003`) |
|---|---:|---:|---:|---:|---:|---|
| **`partial`** (`8,017` in Akbari) | `0.000398` (`957,386`) | `0.000534` (**`+0.000136`**) | `0.000362` | **`+0.002858`** | `-0.000235` | **Pass** |
| `USER,partial` (`1,063` in Akbari) | `0.000265` (`60,319`) | `0.000757` (`+0.000492`) | `0.000527` | `+0.004181` | `+0.000052` | Miss (`+0.0042` pooled) |
| `tv_only_guard = 1` (`56` in Akbari) | `0.000379` (`15,819`) | `0.001268` (`+0.000889`) | `0.000256` | `+0.003554` | `-0.000618` | Miss (untreated guard) |

Across the `487` verified `PO` pairs, `both_partial` pairs (`473` pairs) exhibit `r_ti / r_tv = 1.0104` (`r_tv = 0.7193`, `r_ti = 0.7268`, `+0.0075`), while `mixed_USER_partial` (`6` pairs) show `1.0200` and `both_USER` (`1` pair) `1.0282`. Crucially, in the ultra-rare `[0, 0.005)` bin where within-bin CpG allele-frequency tilt is minimal, **`partial`-UDG captures show only `+0.000136` (`0.014%`) excess `C→T / G→A` discordance over transversions** (`6.5×` lower than `tv_only_guard = 1` at `+0.000889`), whereas the larger `+0.0025–0.0026` differences in `[0.005, 0.05)` largely reflect higher mean within-bin allele frequencies of hypermutable CpG transitions in the 1240K panel.

**Stage D operational gate:** Stage D may evaluate transitions strictly on `partial`-UDG (`udg == "partial"`, `tv_only_guard == "0"`, `8,017 / 9,371` profiles) as a separate transition arm reported alongside the transversion-only arm, while excluding `tv_only_guard = 1` and `USER,partial` from transition nomination/evaluation to respect the pre-registered `< 0.003` threshold.

---

## 3. Independent `KIN_REPAIR` Module C1 replication (`65` multi-child parents, `14` couples)

Scoring withheld parental `2 cM` transversion blocks (`chr 1–22`) across all `65` verified non-reserve multi-child parents (`31` independent family components, `114,384` blocks, `7,652,152` sites) and `14` verified M+F couples (`10` independent components, `49,279` blocks, `3,390,024` sites) reproduces [KIN_REPAIR.md](KIN_REPAIR.md) on a completely independent ancient cohort:

| Stratum (`blocks / comps`) | Slice (`sites`) | `ref` Brier | `unrel_k` Brier | `best_child` Brier | `sib_exch` Brier | `coparent_exch` Brier | Primary contrast (`p`; comp wins) |
|---|---|---:|---:|---:|---:|---:|---|
| Multi-child parents (`114,384 / 31`) | `whole` (`7,652,152`) | `0.111244` | `0.119377` | `0.103915` | **`0.099540`** | — | `sib_exch` vs. `best_child`: **`-4.211%`** (`0.001`; **`31/31`**); vs. `unrel_k`: **`-16.617%`** (`0.001`; `31/31`) |
| Multi-child parents | `gap` (`199,133`) | `0.122174` | `0.129303` | `0.122174` | **`0.113455`** | — | `sib_exch` vs. `best_child`: **`-7.137%`** (`0.001`; **`31/31`**); vs. `unrel_k`: **`-12.256%`** (`0.001`; `31/31`) |
| Multi-child parents | `both` (`6,431,110`) | `0.109727` | `0.117906` | `0.102013` | **`0.097145`** | — | `sib_exch` vs. `best_child`: **`-4.773%`** (`0.001`; **`31/31`**) |
| M+F couples (`49,279 / 10`) | `whole` (`3,390,024`) | — | — | `0.103869` | `0.098902` | **`0.096906`** | `coparent_exch` vs. `sib_exch`: **`-2.018%`** (`0.001`; **`10/10`**) |
| M+F couples | `gap` (`78,608`) | — | — | `0.124656` | `0.114186` | **`0.113438`** | `coparent_exch` vs. `sib_exch`: **`-0.655%`** (`0.002`; **`9/10`**) |
| M+F couples | `both` (`2,938,064`) | — | — | `0.102400` | `0.097002` | **`0.094810`** | `coparent_exch` vs. `sib_exch`: **`-2.259%`** (`0.001`; **`10/10`**) |

Every independent component (`31 / 31` for `sib_exch` vs. `best_child` and `unrel_k`; `10 / 10` whole-block and `9 / 10` gap-site for `coparent_exch` vs. `sib_exch`) improves, supporting the transfer of Mendelian multi-child pooling and co-parent conditioning across assays and cohorts.

---

## 4. Familial branch co-segregation across `208` Akbari-testable Tier 2B definitions

Across the `54` non-reserve nuclear trios and `464` full-sibling pairs ([akbari_branch_transmissions.tsv](akbari_branch_transmissions.tsv)):

* **Interpretive boundary — familial co-segregation, not forced physical phase:** On pseudohaploid calls (one random allele per site), observing `0` alleles in a co-parent does not exclude that co-parent from carrying a branch or core allele on its unobserved chromosome copy. A matching trio pattern therefore remains compatible with trans inheritance (inheriting the core from one parent and an extension allele from the other, tested explicitly in [test_pedigree_phasing.py](../tests/test_pedigree_phasing.py)). Consequently, the counts below quantify **familial co-segregation consistent with intact transmission**; establishing forced single-copy physical phase in ancient families still requires diploid genotypes (as in [MINI_Y_DIPLOID.md](MINI_Y_DIPLOID.md) and Option 5) or phased reference chromosomes.
* **Parent-child branch co-segregation is enriched `3.84×` above unrelated-parent shuffles:** Observed trio matches total **`29` (`15` `C+A` + `14` `C+B`) across `21 / 208` definitions**, compared with **`7.55` (`3.85` `A` + `3.70` `B`)** across `99` same-region unrelated-parent shuffles.
* **Single-branch familial segregation at previously unaligned loci:** The newly doubly validated `chr5:92.99–93.55 Mb` coldspot (`br_4db526b4`, `br_cf3db658` — `+1,300.6 nats` in Stage B, lacking both Phase 3 alignment and ancient diploid placement) shows trio co-segregation of Branch A (`tx_a = 1` vs. `0.010–0.020` shuffled). Additional Phase-3-unaligned competition-passing loci with trio co-segregation include `chr10:72.83–72.98 Mb` (`br_6c4195b7`, `tx_a = 2` vs. `0.26` shuffled) and `chr5:154.83–155.10 Mb` (`br_24b77d6c`, `tx_b = 1` vs. `0.21` shuffled).
* **Power limit on dual-branch observation:** **`0 / 208`** definitions observe *both* Branch A and Branch B co-segregating separately inside these `54` pseudohaploid trios (`0.11` shuffled expectation), and opposite-branch full-sibling segregation (`11` observed across `9` definitions vs. `12.17` shuffled) stays at null. Because observing an exact `k`-marker heterozygous haplotype intact on single-draw pseudohaploid data decays as `0.5^k` per carrier, closing the dual-branch physical phasing gap still depends on modern phased alignment (expanded by non-palindromic markers in Stage D) or true ancient diploid calls from high-coverage captures (Option 5).

---

## 5. Verification and determinism

All `7 / 7` synthetic and architecture tests in [test_pedigree_phasing.py](../tests/test_pedigree_phasing.py) and [test_architecture.py](../tests/test_architecture.py) passed before scoring. The `12`-worker run (`72.8 s`, `OPENBLAS_NUM_THREADS=1`) matched serial in-process scoring byte-for-byte on `chr21` (`e2be1993...`) and `chr22` (`046b6c2c...`).

```sh
python3 -BS -W error audits/verify_akbari_kin_phasing.py --archive work/archives/akbari-kin-phasing
python3 -B -W error -m unittest tests/test_pedigree_phasing.py tests/test_architecture.py -v
```
