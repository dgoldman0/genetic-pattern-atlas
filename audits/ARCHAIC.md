# Archaic Hominin and Ancestral Outgroup Patterns in the Genetic Pattern Atlas

Adding archaic hominins and ancestral outgroups as a read-only layer separates archaic introgression from retained ancestral sharing across the frozen pattern catalog, while a separate companion scan recovers common introgressed haplotypes outside the original rarity ceiling. Within existing rare patterns, ancestral polarization prevents deep African-shared haplotypes from being mistaken for introgression; it also resolves the Tibetan adaptation locus into a multi-origin tract combining Denisovan core variants, a shared-archaic downstream allele, and two downstream alleles absent from the available sequenced archaic genomes. At the same time, holding local array bait density fixed removes apparent enrichment of rare catalog clusters at classic introgression loci, showing that high-frequency archaic tracts were largely filtered out by rarity thresholds rather than absent from the genomes. Lifting those rarity thresholds in a separate companion scan yields dozens of out-of-sample replicating Neanderthal and Denisovan haplotypes across previously uninspected chromosomes, far exceeding strictly spacing- and frequency-matched modern-human controls.

[Pre-registered design](ARCHAIC_DESIGN.md) · [Complete numerical ledger](archaic.json) · [Runner](archaic.py) · [Standalone verifier](verify_archaic.py)

---

## Study scope, inputs, quality control, and verification

This audit executes **Modules A1 and A2** under the pre-registered protocol committed in [ARCHAIC_DESIGN.md](ARCHAIC_DESIGN.md) (`SHA-256` `e3a71a937446457f9bae96f13d9726f446bb60d3cc88660ed5ef1c2190b8c157`). Every calculation ran strictly read-only without modifying `atlas-catalog` (`91f503e7...`, `13,152` dated people) or `genetic-networks` (`5b5f6c49...`).

- **Pinned archaic panel and orientation checks:** All `21` extracted rows from the pinned AADR v66.p1 `2M` matrix share exact SNP-grid identity (`GRID = 8ded7425...`, `1,243,531` SNPs). Orientation against the frozen `8baa81f0...` bundle matches `304,381 / 304,381` (`100.000%`, `0` opposite homozygotes) on `Ust_Ishim.DG` and `261,559 / 261,637` (`99.970%`) on `I3950.DG` vs. `I3950.SG`. Assay replicates were checked and excluded from scoring to prevent double-counting (`AltaiNeanderthal.DG` vs. `_snpAD.DG`: `99.978%`, `0` opposite homozygotes; `Denisova3.DG` vs. `_snpAD.DG`: `99.986%`, `0`; `Chagyrskaya8.DG` vs. `.SG`: `100.000%`, `0`). Primary scoring uses `Core4` + `Denisova25.SG` (`5` diploid archaics), `Ext4` (`Denisova11.SG`, `Mandrin_1600.WGC.SG`, `Mezmaiskaya1.SG`) enters `human_derived` exclusion (requiring `0` derived alleles across all `8` `Core4 + Ext4` archaics), and `Sens5` (`Questionable` late Neanderthals) enters only as read-only sensitivity annotations.
- **Strict split isolation:** Sub-Saharan African derived-allele frequencies (`p_SSA`) were computed strictly on the `173` SSA individuals inside `catalog + reference` (`>= 20` observed calls), never touching held-out `fit`. Reference frequencies (`p_ref`) and `LOCO PC1..PC10` were fitted strictly on `reference` (`2,069` people), pair discovery and two-copy models strictly on `catalog` (`8,273` people; `7,847` connected-component representatives for nuisance residualization), and replication strictly on `held_all` (`3,915` family reps; `non-SSA`) plus `fit_only`.
- **Two-tier ancestral polarization (Tier 2 EPO gate passed):** On the `304,417` unmasked autosomal `1240K` transversions, strict homozygous `Chimp.REF == Gorilla.REF` (**Tier 1**, `tier1_ape_strict`) polarizes `122,354` sites (`40.2%`). Cross-validating uppercase high-confidence bases from Ensembl Release 75 (`homo_sapiens_ancestor_GRCh37_e71.tar.bz2`, `SHA-256` `5ec0d8bb169ea820f737492ee07e9a3d07063c0e4bc1449e65cc5588043e5a0f`) against Tier 1 yields **`121,393 / 121,394` (`99.9992%`) concordance** on unmasked transversions (`1` discordant site masked; `614,451 / 614,468` = `99.9972%` across the full `1.24M` grid), clearing pre-registered **Gate A2b (`>= 99.0%`)** and adding `+168,708` polarized transversions for **`291,061` (`95.6%`)** total (**Tier 1+2**, `tier12_epo_e71`).
- **Verification and determinism:** All six synthetic planted-truth unit tests in [test_archaic.py](../tests/test_archaic.py) and three boundary tests in [test_architecture.py](../tests/test_architecture.py) passed under `-W error` before empirical scoring. The full 22-autosome run (`6` workers, `OPENBLAS_NUM_THREADS=1`, `130.1 s` cached / `191.3 s` cold) matched byte-identical digests against in-process serial re-scoring on chromosomes `21` and `22` (`serial_determinism.all_byte_identical == true`). All pins, QC checks, strict `Ctrl 2` bounds, and gates reconcile under `python3 -B -W error audits/verify_archaic.py` (`archaic.json` `SHA-256` `a85b71ddd99551a64220a2a89412d90d6fabcc9555b98bedaf2a51caf9947d98`).

### Pre-registered decision gate summary

| Gate | Pre-registered criterion | Observed outcome | Status |
|---|---|---|---|
| **Gate A2b (Tier 2 EPO)** | Ensembl GRCh37 e71 uppercase bases agree with Tier 1 `Chimp == Gorilla` on $\ge 99.0\%$ of overlapping unmasked TVs | `121,393 / 121,394` (`99.9992%`), `1` discordant masked; `+168,708` polarized TVs (`291,061` total) | **Passed** |
| **Gate A2a (Tier 1+2, unpeeked `18` chr)** | Archaic pairs beat strictly matched `Ctrl 2` ($p \le 0.005$), replicating clusters beat `Ctrl 1` ($p \le 0.005$), with $> 0$ normal-bait (`<= p90`) and $> 0$ novel `>= 5%` hits | `12.50×` over `Ctrl 2` (`475 / 1,706` vs. `38 / 1,706`, McNemar $p < 10^{-8}$, paired chrom boot $p = 0.0005$); `54` vs. `0` clusters ($p = 0.0005$); `10` novel `>= 5%`; *caveat*: all `11` fixed-bin `<= p90` hits straddle `500 kb` bin edges (see below) | **Qualified pass** (see bait-window note) |
| **Gate A2a (Tier 1 alone, unpeeked `18` chr)** | Same criteria restricted to Tier 1 (`122,354` polarized TVs, `p90 = 1.0` arch TV / `500 kb`) | `6.60×` over `Ctrl 2` (`66 / 143` vs. `10 / 143`, $p < 10^{-8}$); `15` vs. `2` clusters ($p = 0.002$); `3` novel `>= 5%`; **`0` in `<= p90`** (mechanical ceiling at `p90 = 1`) | **Not met** (coverage ceiling) |

### Site-level archaic-derived transversion landscape (`p_SSA < 0.01`, `p_ref in [0.005, 0.50]`)

| Polarization tier | Polarized TVs | Archaic-derived (`p_SSA < 0.01`) | `Core4`-only (`< 0.01`) | `p_SSA < 0.02` sensitivity | Both lineages callable | Nean-only / Den-only / Shared | MAF `< 3%` / `3–5%` / `5–15%` / `15–50%` | `500 kb` bait `med / p90 / p99` |
|---|---:|---:|---:|---:|---:|---|---|---|
| **Tier 1 (`ape_strict`)** | `122,354` | `880` | `879` | `1,158` | `879` (`99.9%`) | `597 / 58 / 225` | `288 / 185 / 345 / 62` | `0 / 1 / 2` |
| **Tier 1+2 (`epo_e71`)** | `291,061` | **`2,795`** | `2,652` | `3,343` | **`2,787` (`99.7%`)** | **`1,916 / 205 / 674`** | **`1,621 / 471 / 612 / 91`** | `0 / 2 / 4` |

Unlocking `Chagyrskaya8.DG` (`90.2%` TV callability) and `Denisova25.SG` (`90.1%` TV callability) under Tier 2 EPO triples the pool of archaic-derived transversions (`880 -> 2,795`) while keeping `99.7%` (`2,787 / 2,795`) callable in both Neanderthal and Denisovan lineages, preventing non-HO missingness in `Altai`, `Vindija`, or `Denisova3` from misclassifying lineage origin.

---

## Module A1 — Archaic vs. ancestral classification of frozen `atlas-catalog`

### 1. Rare clusters (`3,131` total; `1,067` with `m >= 3`), shuffled null, and bait-density control

| Catalog subset · tier (`n` patterns) | Archaic-derived (Nean / Den / Shared) | Mixed archaic composite | Ancestral retained (ILS) | Deep archaic SSA-shared | Modern-human derived | Unpolarized |
|---|---:|---:|---:|---:|---:|---:|
| **All rare clusters · Tier 1** (`3,131`) | `14` (`12 / 2 / 0`) | `35` | `693` | `59` | `1,322` | `1,008` |
| **All rare clusters · Tier 1+2** (`3,131`) | **`113`** (`92 / 13 / 8`) | **`225`** | **`686`** | `171` | `1,919` | `17` |
| **`m >= 3` rare clusters · Tier 1** (`1,067`) | `11` (`10 / 1 / 0`) | `26` | `329` | `43` | `488` | `170` |
| **`m >= 3` rare clusters · Tier 1+2** (`1,067`) | **`75`** (`62 / 9 / 4`) | **`124`** | **`187`** | `78` | `601` | `2` |
| **Study 73 regional · Tier 1+2** (`449` clusters) | **`44`** (`31 / 10 / 3`) | `50` | `64` | `21` | `267` | `3` |
| **Study 73 Tier-1 · Tier 1+2** (`122` clusters) | **`31`** (`22 / 6 / 3`) | `19` | `20` | `4` | `48` | `0` |
| **Unmasked `local_combinations` · Tier 1+2** (`614` with $\ge 3$ alleles) | `4` (`4 / 0 / 0`) | `41` | `62` | `15` | `492` | `0` |

*Sensitivity at `max_ssa = 0.02`: `m >= 3` archaic-derived clusters rise modestly from `11` to `17` on Tier 1 and from `75` to `89` (`73` Nean, `9` Den, `7` shared) on Tier 1+2.*

Three main findings govern existing catalog patterns:

1. **Strong excess above MAF-bin- and chromosome-matched shuffled nulls (`200` draws):** On Tier 1+2, `75` `m >= 3` rare clusters classify as `archaic_derived` against a null mean of **`5.845` (max `15`, $p = 0.00498$)**, and **`31`** satisfy exact diploid single-copy `forced` carriage in a primary archaic against a null mean of **`0.405` (max `3`, $p = 0.00498$)** (`76.5×` enrichment). Tier 1 alone replicates the excess (`11` vs. null mean `0.425`, max `3`, $p = 0.00498$; `2` `forced` vs. `0.025`, $p = 0.00498$). The top pure archaic-derived cluster in `atlas-catalog` is `rcl_8e72de4066a9e2c3` (`chr14:66,647,042–67,874,500`, **`GPHN`**, `9 / 12` low-SSA Neanderthal sites on Tier 1+2; `5 / 6` on Tier 1), followed by `rcl_0d81820a724502f1` (`chr4`, `6 / 10`), `rcl_9ea13e5bd1bb3962` (`chr12`, `6 / 9`), `rcl_6c7eb5d862dcd0c4` (`chr5`, `6 / 8`), `rcl_ea61efb926e14145` (`chr5`, `5 / 6`), and `rcl_41fe092fffa93bbd` (`chr5`, `5 / 5`). Among `614` unmasked `local_combinations`, `lc:vtx_061294b3f8de0bac` (`chr2` **`IFIH1`**, `5 / 12` low-SSA Neanderthal) leads the `41` archaic–modern composites alongside `4` pure Neanderthal chains (including `lc:vtx_1bd952d29b589e1b` on `chr3`, `4 / 8`, and `forced` Vindija `lc:vtx_427a5988d3921768` on `chr4`, `3 / 4`).
2. **Bait-density stratification qualifies `< 3%` Tier A archaic enrichment (`999` permutations across `5,320` `500 kb` bins):** Without conditioning on local `1240K` archaic-derived transversion density, `m >= 3` archaic-derived (or `>= 2`-site composite) rare clusters appear enriched inside the `26` `500 kb` bins overlapping `SWEEPS.md`'s `15` Tier A archaic loci (`19.98×`, $p = 0.051$ on Tier 1; `4.05×`, $p = 0.085$ on Tier 1+2 including composites). Holding local archaic-derived TV density fixed (`0, 1, 2, 3+` strata alongside pericentromeric status, total TV density quintile, and `cM/Mb` quintile) collapses that enrichment to **`3.10×` ($p = 0.323$) on Tier 1 and `1.05×` ($p = 0.601$; archaic-derived only `0.73×`, $p = 0.785$) on Tier 1+2**. Most canonical archaic-introgression haplotypes sit at `MAF 5%–30%`, above `atlas-catalog`'s `< 3%` rare-pair filter; within `< 3%` rare pairs alone, overlap with Tier A loci reflects `1240K` archaic-admixture bait concentration.
3. **Admitted `47` mini-Y cores (`Study 91`) separate into retained ancestral ILS vs. Neanderthal introgression:** On Tier 1+2 (`0` unpolarized cores), `10 / 43` `deep_ooa_or_pre_lgm` cores are **retained ancestral ILS**—including three exact `forced` Altai homozygotes in Sub-Saharan Africa (`core_d24ae9d0bf3240e10284` `chr1`, `core_f37c012a4942dd2e8446` `chr13`, `core_95179f798feac18857b8` `chr14`, each `3 / 3` ancestral)—illustrating why archaic matching without outgroup polarization mistakes ancestral retention for introgression. Conversely, `core_0fd7f064377a0328f7c5` (`chr20:3,446,033–3,585,602`, `North_Africa_Canaries`, `2 / 3` low-SSA Neanderthal, `forced` Vindija) and Karasuk-3's `pan_continental_diffuse` core `core_c4172644873ca7c3827b` (`chr12:119,527,390–119,553,341`, `2 / 3` low-SSA Neanderthal, `forced` Vindija) are genuine **Neanderthal-derived** mini-Y cores, while a second diffuse core (`core_fa826cde19afc8deb264`, `chr13:69,596,276–69,681,186`, `Siberia_FarEast`) is `forced` Altai on its single polarized site (`1 / 1` low-SSA Neanderthal, short of the `>= 2`-polarized threshold).

### 2. Worked dossier — *EPAS1–TMEM247* (`rcl_25978aeb469536e4`, `20` sites, `chr2:46,552,202–46,870,805`)

Tier 2 EPO raises polarization across the `20`-site *EPAS1–TMEM247* cluster from `6 / 20` (Tier 1) to **`19 / 20` (`9 / 9` Zongri–Gelintang shared sites)**, directly answering the open question from `adna-cross-site-kinship/paper2/epas1` regarding the three co-traveling downstream *TMEM247* variants (`46690452`, `46693993`, `46724022`):

| GRCh37 `bp` | Tract (`ZG9`) | `p_SSA` / `p_EA` | Anc `T1` / `T2` | `Den3` / `Den25` | `Alt` / `Vin` / `Chag` | `Den11` / `Mand` / `Mez1` | Site origin |
|---:|---|---|---:|---|---|---|----|
| `46,552,202` | *EPAS1* core | `0.086 / 0.066` | `0 / 0` | `2 / 2` | `1 / 2 / 2` | `2 / 2 / -` | Derived shared archaic (SSA-present) |
| `46,553,781` | *EPAS1* core (`ZG9`) | `0.000 / 0.046` | `0 / 0` | **`2 / 2`** | `0 / 0 / 0` | `0 / - / -` | **Derived Denisovan-specific** |
| `46,558,530` | *EPAS1* core (`ZG9`) | `0.000 / 0.068` | `0 / 0` | **`2 / 2`** | `0 / 0 / 0` | `- / - / -` | **Derived Denisovan-specific** |
| `46,571,017` | *EPAS1* core | `0.032 / 0.104` | `0 / 0` | `2 / 2` | `0 / 0 / 0` | `0 / - / -` | Derived Denisovan (SSA `3.2%`) |
| `46,571,435` | *EPAS1* core (`ZG9`) | `0.000 / 0.110` | `0 / 0` | **`2 / 2`** | `0 / 0 / 0` | `0 / 0 / 0` | **Derived Denisovan-specific** |
| `46,588,019` | *EPAS1* core | `0.000 / 0.083` | `- / 0` | `0 / 0` | `0 / 0 / 0` | `0 / 0 / 0` | Derived, absent in sequenced archaics |
| `46,588,331` | *EPAS1* core (`ZG9`) | `0.000 / 0.079` | `- / 0` | `0 / 0` | `0 / 0 / 0` | `- / 0 / -` | **Derived, absent in sequenced archaics** |
| `46,589,323` | *EPAS1* core (`ZG9`) | `0.115 / 0.094` | `- / 2` | `2 / 2` | `0 / 0 / 0` | `0 / 0 / 0` | **Retained ancestral (ILS)** |
| `46,597,756` | *EPAS1* core | `0.000 / 0.083` | `- / -` | `2 / 2` | `2 / 2 / 2` | `2 / 2 / -` | Unpolarized (all archaics `2`) |
| `46,598,025` | *EPAS1* core (`ZG9`) | `0.000 / 0.149` | `- / 0` | **`2 / 2`** | `0 / 0 / 0` | `2 / - / 0` | **Derived Denisovan-specific** |
| `46,600,661` | *EPAS1* core | `0.110 / 0.077` | `- / 0` | `2 / 2` | `0 / 0 / 0` | `2 / 0 / -` | Derived Denisovan (SSA `11.0%`) |
| `46,635,682` | Downstream | `0.000 / 0.003` | `- / 0` | `- / 1` | `- / - / 2` | `2 / - / -` | Derived shared archaic |
| `46,687,977` | Downstream | `0.000 / 0.088` | `- / 0` | `- / 1` | `- / - / 2` | `0 / 2 / -` | Derived shared archaic |
| **`46,690,452`** | **Downstream (`ZG9`)** | `0.000 / 0.106` | `- / 0` | **`- / 1`** | **`- / - / 2`** | **`2 / - / 2`** | **Derived shared archaic** |
| **`46,693,993`** | **Downstream (`ZG9`)** | `0.000 / 0.119` | `- / 0` | **`- / 0`** | **`- / - / 0`** | **`0 / - / 0`** | **Derived, absent in sequenced archaics** |
| `46,722,048` | Downstream | `0.000 / 0.000` | `- / 0` | `- / 0` | `- / - / 1` | `0 / 0 / 0` | Derived Neanderthal (`Chag` het) |
| **`46,724,022`** | **Downstream (`ZG9`)** | `0.000 / 0.087` | `- / 0` | **`- / 0`** | **`- / - / 0`** | **`0 / 0 / -`** | **Derived, absent in sequenced archaics** |
| `46,788,632` | Downstream | `0.177 / 0.078` | `0 / 0` | `2 / 2` | `0 / 0 / 0` | `0 / 0 / 0` | Derived Denisovan (SSA `17.7%`) |
| **`46,863,851`** | **Downstream** | `0.000 / 0.064` | `- / 0` | **`- / 2`** | **`- / - / 0`** | **`2 / 0 / 0`** | **Derived Denisovan-specific** |
| `46,870,805` | Downstream | `0.000 / 0.063` | `- / 0` | `- / 0` | `- / - / 0` | `- / - / -` | Derived, absent in sequenced archaics |

The full `20`-site Tibetan Plateau haplotype classifies as `mixed_archaic_composite` on Tier 1+2 (`9 / 19` low-SSA derived archaic + `4` SSA-present archaic + `1` retained ancestral + `5` derived sites absent from sequenced archaics + `1` unpolarized). Among the three downstream *TMEM247* Zongri–Gelintang variants, **`46,690,452` is shared archaic** (carried in `Chagyrskaya8`, `Denisova11`, `Mezmaiskaya1`, and heterozygous in `Denisova25`), whereas **`46,693,993` and `46,724,022` are derived and absent from all available called archaic genomes** (`0` in `Denisova25`, `Chagyrskaya8`, `Denisova11`, `Mandrin`, and `Mezmaiskaya1`; uncalled in `Denisova3`). Because `Denisova25` represents an early Altai Denisovan while the introgressing Tibetan *EPAS1* source belonged to a diverged Denisovan population ([Zhang et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8179186/)), absence in the available sequenced archaics remains compatible with either post-introgression modern-human mutations that hitchhiked alongside the Denisovan *EPAS1* core or derived alleles private to an unsampled Denisovan lineage.

---

## Module A2 — 22-autosome companion archaic-guided discovery (`MAF 0.5%–50%`)

Running the separate companion scan strictly on `catalog` (`2`-half `z >= 4.0`, `1 kb–500 kb`, `<= 0.5 cM`) and validating strictly out-of-sample on held-out `non-SSA` `LOCO PC1..PC10` (`r >= 0.30`, $p \le 0.001$, `fit_only` `r > 0`) separates archaic introgression from both MAF-matched (`Ctrl 1`) and strictly spacing+MAF+local-density matched (`Ctrl 2`: `|Δlog bp| <= 0.25`, `|ΔcM| <= 0.05`, `|ΔMAF| <= 0.02`, zero fallback) human-derived controls:

| Tier · scope | Archaic SNPs / pairs tested (`pass`) | `Ctrl 2` matched (`rate`) | Matched pair pass: Arch vs. `Ctrl 2` (`fold`; McNemar `p`; chrom boot `p`) | Matched held-out pair `PC10_nonSSA_r`: Arch vs. `Ctrl 2` (`>= 0.30`; boot `p`) | Replicating `m >= 3` clusters: Arch vs. `Ctrl 1` (`boot p`) | Replicated by MAF `<3%` / `3–5%` / `>=5%` | Novel vs. `atlas-catalog` (all / `>=5%`) | Normal bait (`<= p90`) |
|---|---:|---:|---|---|---:|---|---:|---:|
| **Tier 1+2 · unpeeked `18` chr** | `2,208` / `1,735` (`487`) | `1,706` (`98.3%`) | **`27.84%`** (`475`) vs. `2.23%` (`38`) (**`12.50×`**; `<1e-8`; `0.0005`) | **`+0.1479`** vs. `+0.0045` (`397` vs. `20`; `0.0005`) | **`54` vs. `0`** (`0.0005`) | `18 / 6 / 30` | **`12` (`10`)** | **`11`** |
| **Tier 1+2 · all `22` chr** | `2,795` / `2,262` (`652`) | `2,218` (`98.1%`) | **`28.49%`** (`632`) vs. `2.48%` (`55`) (**`11.49×`**; `<1e-8`; `0.0005`) | **`+0.1499`** vs. `+0.0073` (`522` vs. `38`; `0.0005`) | **`73` vs. `0`** (`0.0005`) | `23 / 7 / 43` | **`15` (`13`)** | **`11`** |
| **Tier 1 · unpeeked `18` chr** | `669` / `228` (`110`) | `143` (`62.7%`) | **`46.15%`** (`66`) vs. `6.99%` (`10`) (**`6.60×`**; `<1e-8`; `0.0005`) | **`+0.1641`** vs. `+0.0116` (`39` vs. `2`; `0.0005`) | **`15` vs. `2`** (`0.0020`) | `3 / 3 / 9` | `3` (`3`) | `0` (`p90=1`) |
| **Tier 1 · all `22` chr** | `880` / `327` (`148`) | `216` (`66.1%`) | **`42.13%`** (`91`) vs. `6.48%` (`14`) (**`6.50×`**; `<1e-8`; `0.0005`) | **`+0.1576`** vs. `+0.0123` (`56` vs. `4`; `0.0005`) | **`21` vs. `2`** (`0.0005`) | `3 / 3 / 15` | `3` (`3`) | `0` (`p90=1`) |

*Empirical `Ctrl 2` match balance on Tier 1+2 (`all 22 chr`, `2,218` matched pairs): `max |Δlog bp| = 0.247` (`mean 0.056`), `max |ΔcM| = 0.0498` (`mean 0.0106`), `max |ΔMAF| = 0.0196` (`mean 0.0044`). Discordant 1:1 matched pairs: `604` archaic-only vs. `27` control-only (`459` vs. `22` on unpeeked `18` chr). **Window-boundary caveat on `Normal bait (<= p90)`:** All `11 / 11` Tier 1+2 clusters flagged `<= p90` (`<= 2` archaic TVs per fixed `500 kb` bin) straddle a fixed `500 kb` grid boundary (`span 38–424 kb`); centering a `500 kb` window on any `m >= 3` cluster necessarily includes at least its own `3` markers (`> 2 = p90`). Consequently, fixed-bin `<= p90` does not measure capture-panel independence, and the `normal-bait` sub-clause of Gate A2a is mechanically degenerate whenever `p90 <= 2`; non-circular capture-panel density diagnostics (total `1240K` TV density and excluding-self flanking archaic-TV density) are evaluated separately in [ARCHAIC_TRAJECTORIES.md](ARCHAIC_TRAJECTORIES.md).*

### Key biological and structural findings across the `73` Tier 1+2 replicating haplotypes

1. **Exact boundary validation of frozen `atlas-catalog`:** Every single `< 3%` MAF archaic discovery (`23 / 23`, `100%`) overlaps existing `atlas-catalog` rare pairs or local combinations—including `EPAS1/TMEM247` (`chr2:46,558,530–46,863,851`, `m = 7`, `r = +0.585`, `fit = +0.645`) and `GPHN` (`chr14:66,708,275–67,874,500`, `m = 9`, `r = +0.586`, `fit = +0.580`)—indicating that the frozen catalog already captures rare (`< 3%`) archaic tracts reliably. Above `3%` MAF, `28 / 50` haplotypes had zero `rare_pair` overlap (`26` in `MAF >= 5%`), `13` of which overlapped only multi-window `local_combinations` (such as `IFIH1` `chr2:162,999,263–163,357,921`, `m = 6`, `r = +0.491`, and `SIPA1L2` `chr1:232,537,416–232,803,899`, `m = 7`, `r = +0.457`), leaving **`15` completely novel replicating haplotypes** (`13` in `>= 5%` MAF, `2` in `3–5%`) with zero overlap against `rare_pair`, `local_combination`, or `mini_y_47`.
2. **Geography, diploid archaic validation, and ancient time depth:** Across all `73` replicating haplotypes, **`53 / 73`** satisfy diploid `forced` single-copy carriage in a primary Neanderthal (`Altai`, `Vindija`, or `Chagyrskaya8`) and **`4 / 73`** satisfy diploid `forced` carriage in a primary Denisovan (`Denisova3` or `Denisova25`). Held-out peak regions align with out-of-Africa archaic introgression: `40` peak in `WestEurasia`, `18` in `EastEurasia_CentralAsia`, `12` in `Americas`, `3` in `Oceania`, and **`0` in `Africa`**. Confident held-out carriers extend directly into the Initial and Early Upper Paleolithic, including Ranis (`RNI081` and `RNI085`, `~43,925 BCE`, Germany) on a novel `5`-marker Neanderthal tract (`chr4:130,678,626–131,034,224`, `MAF 9.6%–11.3%`) and a `chr8` tract (`chr8:33,805,812–34,193,749`), Peștera Muierii (`Muierii2`, `~32,465 BCE`, Romania, `5` Neanderthal haplotypes), and Dolní Věstonice (`Vestonice16`, `~27,850 BCE`, Czechia, `SIPA1L2`).
3. **Complete table of the `15` completely novel (`0` `atlas-catalog` overlap) replicating haplotypes (Tier 1+2):**

| Locus (`GRCh37`) | Markers (`span`) | `MAF` med / max | `PC10_nonSSA_r` (`fit_r`) | Lineage (`N / D / S`) | Diploid `forced` | Fixed `500 kb` bin count | Peak held-out region (`n` carriers) | Earliest held-out carrier |
|---|---:|---:|---:|---|---|---:|---|---|
| `chr13:110,108,969–110,110,343` | `3` (`1 kb`) | `0.116 / 0.131` | **`+0.567`** (`+0.599`) | **`0 / 3 / 0`** | **Den** | `3` | `WestEurasia` (`208`) | `Kolyma1` (Russia, `-7825`) |
| `chr14:74,377,761–74,612,974` | `3` (`235 kb`) | `0.191 / 0.200` | **`+0.567`** (`+0.509`) | `2 / 0 / 1` | **Nean** | `1`* | `WestEurasia` (`289`) | `MNN006` (Russia, `-8702`) |
| `chr10:13,781,759–13,820,804` | `3` (`39 kb`) | `0.036 / 0.056` | **`+0.521`** (`+0.417`) | `3 / 0 / 0` | **Nean** | `5` | `EastEurasia_CentralAsia` (`59`) | `DA249` (Russia, `-5890`) |
| `chr3:62,362,817–62,461,034` | `3` (`98 kb`) | `0.049 / 0.056` | **`+0.521`** (`+0.573`) | `2 / 0 / 1` | **Nean** | `3` | `WestEurasia` (`66`) | `NEO555` (Russia, `-6506`) |
| `chr14:86,332,425–86,610,956` | `3` (`278 kb`) | `0.044 / 0.060` | **`+0.489`** (`+0.377`) | `3 / 0 / 0` | **Nean** | `2`* | `EastEurasia_CentralAsia` (`35`) | `Kolyma1` (Russia, `-7825`) |
| `chr1:31,028,001–31,116,010` | `3` (`88 kb`) | `0.039 / 0.040` | **`+0.458`** (`+0.411`) | **`0 / 2 / 1`** | **Den** | `5` | `EastEurasia_CentralAsia` (`59`) | `Kolyma1` (Russia, `-7825`) |
| `chr4:130,678,626–131,034,224` | `5` (`355 kb`) | `0.096 / 0.113` | **`+0.434`** (`+0.409`) | `5 / 0 / 0` | — | `4` | `EastEurasia_CentralAsia` (`140`) | **`RNI081`** (Germany, `-43925`) |
| `chr11:98,997,576–99,227,243` | `3` (`229 kb`) | `0.115 / 0.170` | **`+0.413`** (`+0.396`) | `3 / 0 / 0` | **Nean** | `2`* | `WestEurasia` (`130`) | `I2138` (Russia, `-6829`) |
| `chr9:33,635,148–33,973,415` | `3` (`338 kb`) | `0.066 / 0.085` | **`+0.399`** (`+0.375`) | `3 / 0 / 0` | **Nean** | `3` | `WestEurasia` (`59`) | `I1763` (Ukraine, `-8131`) |
| `chr11:2,677,645–2,758,018` | `3` (`80 kb`) | `0.042 / 0.045` | **`+0.397`** (`+0.434`) | `0 / 0 / 3` | **Nean+Den** | `3` | `EastEurasia_CentralAsia` (`63`) | `NEO116` (Russia, `-6192`) |
| `chr4:169,155,982–169,340,431` | `4` (`184 kb`) | `0.069 / 0.162` | **`+0.366`** (`+0.390`) | `1 / 2 / 1` | — | `4` | `Americas` (`95`) | `Kolyma1` (Russia, `-7825`) |
| `chr8:6,487,331–6,525,964` | `3` (`38 kb`) | `0.063 / 0.093` | **`+0.362`** (`+0.410`) | `3 / 0 / 0` | **Nean** | `2`* | `WestEurasia` (`63`) | `Yumin` (China, `-6250`) |
| `chr22:20,750,594–20,934,972` | `4` (`184 kb`) | `0.121 / 0.123` | **`+0.358`** (`+0.314`) | `4 / 0 / 0` | **Nean** | `4` | `EastEurasia_CentralAsia` (`223`) | `I13098` (Russia, `-6284`) |
| `chr5:147,332,977–147,639,280` | `4` (`306 kb`) | `0.050 / 0.052` | **`+0.314`** (`+0.347`) | `1 / 0 / 3` | — | `3` | `EastEurasia_CentralAsia` (`89`) | `NE35` (China, `-7040`) |
| `chr12:130,167,993–130,224,189` | `4` (`56 kb`) | `0.043 / 0.074` | **`+0.305`** (`+0.253`) | `4 / 0 / 0` | — | `9` | `Americas` (`80`) | `DA248` (Russia, `-5696`) |

*Asterisks (`*`) mark clusters straddling a fixed `500 kb` grid boundary; all `15` contain `>= 3` archaic-derived markers inside a cluster-centered `500 kb` window (non-circular total-TV and excluding-self flanking density counts are tabulated in [ARCHAIC_TRAJECTORIES.md](ARCHAIC_TRAJECTORIES.md)).*

---

## Synthesis and open limits

Attaching archaic hominins and great-ape/EPO ancestral outgroups as a read-only analytical layer beside `atlas-catalog` delivers two complementary capabilities without disturbing human catalog fitting or `schema: 1`:

- **Mechanistic annotation of frozen human patterns (Module A1):** Ancestral polarization separates genuine archaic introgression (`113` rare clusters, `75` with `m >= 3` at `p = 0.00498`, plus Karasuk-3 `chr12` and `chr20` Neanderthal mini-Y cores) from `686` retained ancestral ILS clusters and `10` ancestral deep mini-Y cores, while resolving the extended *EPAS1–TMEM247* Tibetan haplotype into a composite carrying Denisovan core variants, shared-archaic `46,690,452`, and two downstream sites (`46,693,993`, `46,724,022`) absent from available sequenced archaics (open to either post-introgression mutation or unsampled Denisovan diversity). Controlling `1240K` archaic bait density also tempers `< 3%` enrichment claims at canonical Tier A loci, pointing directly to the frequency ceiling.
- **Controlled companion discovery above the rarity ceiling (Module A2):** Lifting the human MAF ceiling (`0.5%–50%`) under Tier 2 Ensembl GRCh37 e71 EPO polarization recovers `73` replicating archaic haplotypes genome-wide (`54` vs. `0` in `Ctrl 1` on `18` strictly unpeeked autosomes; `12.5×` over strictly spacing+MAF+density matched `Ctrl 2`, McNemar $p < 10^{-8}$), including `15` haplotypes with zero overlap against `atlas-catalog`.

Two empirical limits bound interpretation. First, `1240K` capture density remains sparse for archaic-informative transversions outside archaic-admixture bait panels, and fixed `500 kb` `<= p90` (`<= 2` archaic TVs) counts cannot separate normal-density loci from bait spikes for `m >= 3` clusters because all `11` fixed-bin `<= p90` hits straddle `500 kb` bin boundaries; the strongest protection against capture-panel spatial bias here comes from the `12.5×` excess over strictly spacing+MAF+density matched `Ctrl 2` pairs (`+0.148` vs. `+0.005` held-out pair correlation) together with non-circular total-TV and excluding-self flanking diagnostics in [ARCHAIC_TRAJECTORIES.md](ARCHAIC_TRAJECTORIES.md). Second, whole-genome sequencing and additional Denisovan genomes beyond `Denisova3` and `Denisova25` would sharpen lineage attribution for deep shared-archaic sites (`674 / 2,795`), resolve whether unobserved downstream *EPAS1–TMEM247* alleles originated in humans or unsampled Denisovans, and clarify Oceanic/East Asian Denisovan tracts currently under-sampled by `1240K`.

---

## Reproduction

Run the standalone standard-library verifier from the repository root:

```sh
python3 -B -W error audits/verify_archaic.py
```

To regenerate [archaic.json](archaic.json) on a Linux compute host using the pinned Discovery toolkit (`adaptive_kinship 0.6.0`, `genetic_kinship 0.2.7`, `genetic_network 0.10.0`), supply the pinned read-only input paths and the Ensembl Release 75 archive (`homo_sapiens_ancestor_GRCh37_e71.tar.bz2`, `SHA-256` `5ec0d8bb169ea820f737492ee07e9a3d07063c0e4bc1449e65cc5588043e5a0f`) as explicit arguments:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
nice -n 15 python3 -B -W error -m audits.archaic \
  --aadr-dir "$AADR_2M_DIR" --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --study73-tsv "$STUDY73_TSV" --core-triage-tsv "$CORE_TRIAGE_TSV" \
  --epas1-pairs-tsv "$EPAS1_PAIRS_TSV" \
  --epo-tar-bz2 "$ENSEMBL_GRCH37_E71_TAR_BZ2" \
  --archaic-cache work/archaic_panel.npz --epo-cache work/epo_e71_grid.npz \
  --chroms 1-22 --verify-serial-chroms 21,22 --workers 6 \
  --n-shuffle 200 --n-perm 999 --out work/archaic.json
```
