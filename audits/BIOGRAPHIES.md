# Haplotype Biographies Across Time

Treating `atlas-catalog`'s stored patterns (`14,766` `ibd_clade` cores, `935` `local_combination`s, `3,131` connected `rare_pair` clusters yielding `3,204` rare haplotypes, and `13,801` `short_ld` templates) as chronological objects across `13,152` dated ancient individuals (`43,925 BCE` to `1890 CE`) recovers four empirical regularities that marginal single-SNP frequencies and pairwise `>= 12 cM` IBD cannot measure alone.

1. **Two-copy EM removes the era-coverage bias that breaks binary pattern counts.** Under `50%` random marker masking on held-out medieval families, native binary `rare_pair` carriage collapsed to a median `0.308×` of its full-coverage rate (`n = 714` haplotypes), whereas exact two-copy EM haplotype frequency (`pattern_atlas.models.recognition`) held at `1.005×` (`n = 2,689`). Across scales, carrier temporal span widens sharply as genetic length shrinks: `ibd_clade` cores (`6–12 cM`) span a median IQR of `0.5` years (`p90 = 63.5` yr, `1` country), compared with `2,163` yr (`8` countries) for held-out rare clusters (`< 0.9 cM`), `2,545` yr (`11` countries) for held-out `local_combination`s (`1–2.5 cM`), and `2,832` yr (`27` countries) for held-out `short_ld` templates (`0.5 cM`).
2. **Ancestry-, assay-, and coverage-controlled temporal trajectories replicate strongly on held-out families inside `WestEurasia` (`9,365` people), while `EastEurasia_CentralAsia` (`2,156` people) remains power- and confounding-limited.** Inside `WestEurasia`, `263 / 3,204` rare haplotypes (`53` rising, `210` falling) and `52 / 935` `local_combination`s (`49` falling, `3` rising) cleared BH-FDR `< 0.05` and `|t| >= 3.5` on `catalog` (versus `35` and `6` under ancestry-stratified date permutation). On `3,915` independent held-out `fit + reference` families, `48 / 53` (`90.6%`) rising rare haplotypes replicated with the same sign (`18 / 53` at one-sided `p < 0.05`), `114 / 210` (`54.3%`) falling rare haplotypes replicated same-sign (`59 / 210` at `p < 0.05`), and `41 / 52` (`78.9%`) `local_combination`s replicated same-sign (`27 / 52` at `p < 0.05`). Biographical archetypes nominated on `catalog` replicated at `78.8%` (`1,092 / 1,386` deep persistent), `68.2%` (`212 / 311` early declining), `57.7%` (`45 / 78` horizon emergent), and `1 / 1` localized transient.
3. **Mesoscale `1–2.5 cM` coupling decays roughly three times faster over `8,000` years than `< 0.5 cM` rare-cluster coupling on the exact same held-out West Eurasian families.** From `Neolithic_CA` (`6000–3000 BCE`) to `Post_Med` (`>= 1500 CE`), held-out two-copy chain coupling gain (`mean_dll`) across `local_combination`s fell `51.7%` (`+0.0283 → +0.0137`, binary `obs/exp` excess `1.532× → 1.303×`), while `< 0.5 cM` rare-cluster masked Brier gain dropped `18.1%` (`15.82% → 12.96%`). Among `21` post-Neolithic `m >= 3` rare clusters, `17 / 21` (`catalog`) and `19 / 21` (`heldout`) had individual constituent rare alleles already circulating at `>= 0.5%` MAF before `3000 BCE`, distinguishing newly coupled combinations from pre-coupled ancestral blocks.
4. **Nested `< 0.5 cM` rare clusters carried inside `6–12 cM` `ibd_clade` cores trace those cores backward to earlier precursors and forward to fragmented descendants in disjoint individuals.** Across `1,227` paired `ibd_clade` cores (`1,342` core-carried nested rare clusters vs. `110,820` uncarried overlapping clusters at the exact same genomic coordinates), disjoint `catalog + reference` carriers (`10,342` people with zero `fit` overlap) matched the core's macro-region at `43.7%` vs. `33.7%` among earlier precursors (`p = 3.03 × 10⁻³⁹`, median lookback `8,790` yr) and `58.8%` vs. `37.8%` among later descendants (`p = 7.46 × 10⁻⁷⁰`, median persistence `968` yr), with nearly double to `2.5×` the same-country rate (`p = 2.59 × 10⁻¹⁵` precursors; `p = 3.92 × 10⁻²⁶` descendants).

All numbers follow the [pre-registered design](BIOGRAPHIES_DESIGN.md) and are pinned in [biographies.json](biographies.json) (SHA-256 `e047ea7d69f3f4c062f26f483cb6ae1d0d4fcb5c3e25474b6078aace79003ff7`).

## Module B1: Coverage-invariance control and multi-scale lifespans

Masking `50%` of observed genotypes on held-out `Early_Med + High_Late_Med` families showed that binary pair counts distort era comparisons when call rates change, whereas two-copy EM remains invariant:

| Estimator (`50%` masked / `100%` observed) | Eligible haplotypes | Median ratio | Mean ratio | IQR (`p25–p75`) |
|---|---:|---:|---:|---:|
| Native binary `rare_pair` detection rate | `714` | `0.3077` | `0.3097` | `0.2196–0.4000` |
| Mean two-copy carrier posterior `P(Z >= 1)` | `2,689` | `1.0076` | `1.0053` | `0.9505–1.0632` |
| Exact two-copy EM chromosome frequency `pi_EM` | `2,689` | **`1.0048`** | **`1.0041`** | `0.8341–1.1753` |

Multi-scale temporal lifespans and geographic footprints across all `13,152` dated individuals (`catalog` `8,273`; held-out `fit + reference` `3,915` family reps; `ibd_clade` on `fit` `2,810`):

| Scale & split | Patterns (`n >= 2`) | Median carriers | Median IQR (yr) | `p90` IQR (yr) | Median `10–90%` span (yr) | Median full span (yr) | Median countries / sites / regions |
|---|---:|---:|---:|---:|---:|---:|---|
| `ibd_clade` (`6–12 cM`, all) | `14,766` | `3.0` | `0.5` | `63.5` | `2.4` | `3.0` | `1` / `1` / `1` |
| `ibd_clade` (`>= 5` `fit` carriers) | `1,925` | `6.0` | `0.0` | `70.2` | `0.0` | `0.0` | `1` / `1` / `1` |
| `rare_pair` cluster (`copy P>=0.8`, `catalog`) | `3,204` | `26.0` | `2,349.0` | `4,143.2` | `5,199.4` | `8,400.5` | `15` / `24` / `3` |
| `rare_pair` cluster (`copy P>=0.8`, `heldout`) | `3,145` | `12.0` | `2,162.5` | `4,094.8` | `4,270.4` | `6,750.0` | `8` / `12` / `2` |
| `local_combination` (`copy P>=0.8`, `catalog`) | `802` | `30.0` | `2,578.5` | `5,233.5` | `5,417.6` | `9,328.5` | `16` / `28` / `3` |
| `local_combination` (`copy P>=0.8`, `heldout`) | `748` | `16.0` | `2,544.5` | `5,035.5` | `4,815.5` | `7,258.0` | `11` / `15` / `2` |
| `short_ld` (`copy P>=0.8`, `catalog`) | `12,879` | `134.0` | `2,494.0` | `3,536.1` | `5,600.4` | `15,338.0` | `38` / `115` / `4` |
| `short_ld` (`copy P>=0.8`, `heldout`) | `12,807` | `70.0` | `2,832.2` | `3,854.0` | `5,543.0` | `9,227.0` | `27` / `59` / `4` |

Note that `ibd_clade` cores sit mostly inside single cemeteries or contemporary horizons (median IQR `< 1` yr), whereas `rare_pair` clusters occupy a tighter geographic footprint than common `short_ld` templates (`8` vs. `27` countries and `12` vs. `59` sites in held-out) while preserving multi-millennial persistence.

## Module B2: Ancestry-controlled temporal shifts and biographical archetypes

Controlling individual carrier posteriors for `LOCO PC1..PC10`, assay class (`1240k`, `Shotgun`, `Twist`, `Other`), and per-pattern marker call fraction isolates temporal shifts beyond macro-ancestry turnover:

| Layer & macro-region | Tested | Raw sig (`catalog`) | Adj sig (`catalog`: rise / fall) | Permuted-date null | Held-out same-sign (`k/n`) | Held-out one-sided `p<0.05` (`k/n`) | `fit`-only `p<0.05` (`k/n`) |
|---|---:|---:|---|---:|---:|---:|---:|
| Rare haplotypes · `WestEurasia` | `3,204` | `309` | `263` (`53` / `210`) | `35` | `162 / 263` (`61.6%`) | `77 / 263` (`29.3%`) | `47 / 263` (`17.9%`) |
| ↳ Rising subset · `WestEurasia` | `—` | `—` | `53` | `—` | **`48 / 53` (`90.6%`)** | **`18 / 53` (`34.0%`)** | `—` |
| ↳ Falling subset · `WestEurasia` | `—` | `—` | `210` | `—` | `114 / 210` (`54.3%`) | `59 / 210` (`28.1%`) | `—` |
| `local_combination` · `WestEurasia` | `935` | `156` | `52` (`3` / `49`) | `6` | **`41 / 52` (`78.9%`)** | **`27 / 52` (`51.9%`)** | `11 / 52` (`21.2%`) |
| Rare haplotypes · `EastEurasia_CentralAsia` | `3,204` | `135` | `112` (`1` / `111`) | `49` | `56 / 112` (`50.0%`) | `8 / 112` (`7.1%`) | `6 / 112` (`5.4%`) |
| `local_combination` · `EastEurasia_CentralAsia` | `935` | `39` | `22` (`1` / `21`) | `11` | `11 / 22` (`50.0%`) | `3 / 22` (`13.6%`) | `3 / 22` (`13.6%`) |

Three mechanisms stand out in the replicated `WestEurasia` trajectories:
- **Asymmetry of `local_combination` shifts (`49 / 52` falling):** Mesoscale `1–2.5 cM` combinations predominantly decline over time even after `LOCO PC1..PC10` adjustment (`78.9%` same-sign, `51.9%` at `p < 0.05` on held-out families), aligning with recombination breakdown and post-Neolithic/Bronze Age turnover.
- **Historical trans-regional gene flow among rising West Eurasian rare haplotypes (`48 / 53` same-sign):** Top held-out-replicated rising multi-marker rare haplotypes in West Eurasia trace to older African/Mediterranean or East Asian/Steppe reservoirs that enter Europe after the Bronze/Iron Age even after controlling for genome-wide PCs—for example `rcl_48b00a6095b15108:h1` (`chr1:229.89–230.05 Mb`, `10` markers, `t_cat = +5.27`, `t_held = +3.11`, `p = 1.9 × 10⁻³`, `t_fit = +2.17`, earliest held-out `2700 BCE` Egypt, `4` Spain / `3` Kenya / `2` Cameroon), `rcl_c564f133e736fbe3:h1` (`chr2:237.19–237.20 Mb`, `4` markers, `t_cat = +4.81`, `t_held = +3.34`, `p = 8.5 × 10⁻⁴`, `t_fit = +2.33`, Neolithic China/Mongolia roots expanding into Iron Age/Medieval Hungary and Europe), and `rcl_866a8aaf8abb1bb5:h1` (`chr6:137.31–137.34 Mb`, `4` markers, `t_cat = +4.40`, `t_held = +3.01`, `p = 2.7 × 10⁻³`, `t_fit = +2.20`, earliest held-out `5089 BCE` Tunisia, expanding in Spain/Europe).
- **Paleolithic/Mesolithic haplotype loss and selection-adjacent declines:** Top held-out-replicated falling rare haplotypes include Paleolithic/Mesolithic hunter-gatherer haplotypes that nearly vanish after `6000 BCE` (`rcl_e0e889cecb0b4c98:h1` `chr11:22.61 Mb`, `t_cat = -13.35`, `t_held = -10.14`, `p = 1.2 × 10⁻²³`, `t_fit = -11.23`, `3.6% → 0.0%` held-out; `rcl_baace96aa980e30a:h1` `chr6:167.82 Mb`, `t_held = -14.50`, `p = 6.6 × 10⁻⁴⁵`; `rcl_47d343e391dfb40b:h1` `chr13:107.30 Mb`, `t_held = -6.77`, `t_fit = -7.25`), plus haplotypes adjacent to canonical West Eurasian selection loci (`rcl_c2e2e59426b9574c:h1` `chr11:61.02–61.22 Mb` near `FADS1/FADS2`, falling from `7.3%` Paleo/Meso to `0.5%` Post-Med in held-out, `t_held = -2.93`, `t_fit = -3.29`; and archetype leader `rcl_2529d41e747a443c:h1` `chr15:48.61–48.63 Mb` near `SLC24A5`, falling from `24.0%` Paleo/Meso to `0.9%` Early Med in held-out; proximity alone does not establish selection without dedicated linkage tests).
- **Boundary in `EastEurasia_CentralAsia`:** With smaller per-era counts (`44` Paleo/Meso and `44` Post-Med pooled across heterogeneous East, Central, and South Asian panels), the permuted-date null already produced `49` rare hits (`44%` of observed `112`), and held-out replication stayed near chance (`50.0%` same-sign, `7.1%` at `p < 0.05`). Fine-grained regional sub-panels are needed for East/Central Asian time series.

### Biographical archetypes (`3,204` eligible rare haplotypes)

| Archetype | `WestEurasia` (`cat` → `held` rep) | `Global` (`cat` → `held` rep) | Representative held-out-replicated example |
|---|---:|---:|---|
| `deep_persistent` | `1,386` → **`1,092` (`78.8%`)** | `1,903` → **`1,537` (`80.8%`)** | `rcl_c0320066f77f841e:h1` (`chr10:21.66–22.75 Mb`, `13` markers, `7075 BCE` Romania `I4654` to `1812 CE`, `8,887` yr span) |
| `early_declining` | `311` → **`212` (`68.2%`)** | `330` → **`237` (`71.8%`)** | `rcl_2529d41e747a443c:h1` (`chr15:48.61–48.63 Mb`, `24.0%` Paleo/Meso → `0.9%` Early Med held-out) |
| `horizon_emergent` | `78` → **`45` (`57.7%`)** | `46` → **`23` (`50.0%`)** | `rcl_1821f53d81340f65:h1` (`chr17:37.38–38.51 Mb`, `0.0%` pre-Bronze → `2.4–7.4%` Bronze–Post-Med held-out; earliest `2901 BCE` Russia `I12685`) |
| `localized_transient` | `1` → **`1` (`100%`)** | `1` → **`1` (`100%`)** | `rcl_2638831c92c990ca:h1` (`chr11:65.99–66.77 Mb`, `5/5` held-out carriers in Colombia, `1175–1558 CE`, IQR `75` yr) |

## Module B3: Scale-dependent coupling decay and component-vs.-pattern birth lag

Evaluating strictly on held-out `WestEurasia` families across all `8` eras separates the slow recombination decay of `< 0.5 cM` rare clusters from the steeper decay of `1–2.5 cM` `local_combination` chains:

| Era (`WestEurasia` held-out) | Rare cluster LOO Brier gain | Rare cluster `other1` minor rate (`n`) | `local_combination` chain `mean_dll` (`n`) | `local_combination` binary `obs/exp` |
|---|---:|---:|---:|---:|
| `Paleo_Meso` (`< -6000`) | `14.70%` | `0.3405` (`3,994`) | `+0.02326` (`73,510`) | `1.547×` |
| `Neolithic_CA` (`-6000..-3000`) | `15.82%` | `0.3388` (`20,857`) | `+0.02833` (`330,422`) | `1.532×` |
| `Bronze_Age` (`-3000..-1000`) | `14.01%` | `0.3235` (`20,465`) | `+0.01868` (`389,591`) | `1.464×` |
| `Iron_Age` (`-1000..0`) | `13.68%` | `0.3191` (`19,928`) | `+0.02024` (`327,896`) | `1.425×` |
| `Roman_LateAnt` (`0..500`) | `13.74%` | `0.3293` (`15,431`) | `+0.01844` (`259,729`) | `1.396×` |
| `Early_Med` (`500..1000`) | `13.68%` | `0.3247` (`43,367`) | `+0.01949` (`675,072`) | `1.478×` |
| `High_Late_Med` (`1000..1500`) | `13.15%` | `0.3291` (`15,845`) | `+0.01558` (`325,322`) | `1.386×` |
| `Post_Med` (`>= 1500`) | `12.96%` | `0.3246` (`2,545`) | `+0.01367` (`51,281`) | `1.303×` |

From `Neolithic_CA` to `Post_Med`, `1–2.5 cM` chain coupling `mean_dll` dropped `51.7%` (and binary excess above `1.0` dropped `43.0%`), roughly three times the `18.1%` relative decline in `< 0.5 cM` rare-cluster masked Brier gain across the same individuals.

In the **component-vs.-pattern birth-lag check** (`m >= 3` rare clusters whose earliest confident coupled catalog carrier with `>= 2` minor draws appears in `Bronze_Age` or later):
- Across all `21` such clusters, `17 / 21` (`catalog`, median max component MAF `0.0121`) and `19 / 21` (`heldout`, median `0.0108`) already had at least one constituent SNP circulating at `>= 0.5%` MAF in `Paleo_Meso + Neolithic_CA` (`12 / 21` had `>= 2` constituents at `>= 0.5%`), while `9 / 21` had `0` pre-Bronze coupled carriers in `heldout`.
- Restricting to the `9` strictest globally emergent `m >= 3` clusters (`0` pre-Bronze confident catalog carriers, `N_eff >= 250`), `5 / 9` (`catalog`) and `7 / 9` (`heldout`) had pre-existing uncoupled constituent alleles (`4 / 9` with `0` pre-Bronze held-out coupled carriers), separating haplotypes assembled from older alleles from blocks entering together.

## Module B4: Cross-scale `ibd_clade` core fragmentation tracing

Across `1,227` `ibd_clade` cores (`fit` carriers) that physically overlapped both core-carried nested rare clusters (`1,342` core–cluster pairs, `mean P >= 0.35`, `>= 2` `fit` carriers at `P >= 0.5`) and matched uncarried overlapping control clusters at the same cores (`110,820` pairs, `mean P < 0.05`), tracing confident carriers (`P >= 0.8`, `>= 1` minor draw) strictly in **disjoint `catalog + reference` individuals (`10,342` people)** yields strong geographic and temporal continuity:

| Disjoint (`catalog + reference`) continuity metric | Paired cores (`n`) | Core-carried nested cluster | Matched uncarried overlap control | Mean diff (`W / T / L`) | Wilcoxon `p` |
|---|---:|---:|---:|---:|---:|
| All disjoint carriers: same macro-region | `1,227` | **`0.4632`** | `0.3397` | `+0.1235` (`901 / 0 / 326`) | `1.51 × 10⁻⁵⁵` |
| All disjoint carriers: same country | `1,227` | **`0.0613`** | `0.0315` | `+0.0299` (`744 / 97 / 386`) | `1.11 × 10⁻⁴⁹` |
| Earlier precursors (`< core_min_ce`): same macro-region | `1,218` | **`0.4369`** | `0.3368` | `+0.1001` (`850 / 6 / 362`) | `3.03 × 10⁻³⁹` |
| Earlier precursors (`< core_min_ce`): same country | `1,218` | **`0.0642`** | `0.0359` | `+0.0282` (`502 / 306 / 410`) | `2.59 × 10⁻¹⁵` |
| Later descendants (`> core_max_ce`): same macro-region | `1,196` | **`0.5883`** | `0.3776` | `+0.2108` (`867 / 7 / 322`) | `7.46 × 10⁻⁷⁰` |
| Later descendants (`> core_max_ce`): same country | `1,196` | **`0.0744`** | `0.0303` | `+0.0441` (`487 / 385 / 324`) | `3.92 × 10⁻²⁶` |
| Descendant persistence span after core (yr) | `1,227` | `1,520.1` | `1,479.4` | `+40.7` (`829 / 0 / 398`) | `5.88 × 10⁻²⁵` |

Across all `1,342` core-carried pairs, `1,334` had earlier disjoint precursors (median lookback `8,790` yr) and `1,307` had later disjoint descendants (median persistence `968` yr beyond the core's latest `fit` carrier). Representative worked biographies (disjoint `catalog + reference` carriers only):

| `ibd_clade` core (`fit` era, country) | Nested rare cluster (`m`, span, `p_core`) | Disjoint precursors (`n`, earliest) | Disjoint descendants (`n`, latest) | Region match |
|---|---|---|---|---:|
| `vtx_12b0a7d0510ae0da` `chr2:64–74 cM` (`5150 BCE`, Germany, `n=2`) | `rcl_25978aeb469536e4:h1` (`20` SNPs, `0.308 cM`, `0.754`) | `13` (`27,850 BCE` Czechia `Vestonice16`) | `47` (`1725 CE` UK `J02`) | `98.4%` |
| `vtx_1fbc6aa05ffa2325` `chr8:80–90 cM` (`738–647 BCE`, Slovenia, `n=2`) | `rcl_4b3994cd317d79f4:h2` (`5` SNPs, `0.293 cM`, `0.823`) | `12` (`43,925 BCE` Czechia `ZKU002`) | `20` (`1675 CE` Denmark `CGG100317`) | `100.0%` |
| `vtx_8cee6ffa71da6d74` `chr2:112–122 cM` (`725 CE`, Austria, `n=8`) | `rcl_46ae8aa572b27126:h1` (`3` SNPs, `0.097 cM`, `0.410`) | `15` (`6550 BCE` Turkey `cch471`) | `13` (`1350 CE` Italy `R61`) | `100.0%` |
| `vtx_3429dc9ddb741b91` `chr1:172–182 cM` (`600 CE`, Italy, `n=5`) | `rcl_aa396a558f28208e:h1` (`3` SNPs, `0.161 cM`, `0.499`) | `31` (`5245 BCE` Hungary `I1895`) | `19` (`1725 CE` UK `J32_Hui`) | `100.0%` |
| `vtx_61902e219ab12b3d` `chr13:58–68 cM` (`900–984 CE`, Yemen, `n=2`) | `rcl_659cefd6dc484b28:h1` (`4` SNPs, `0.143 cM`, `0.837`) | `28` (`6750 BCE` Jordan `I1699`) | `9` (`1725 CE` UK `J27`) | `97.4%` |
| `vtx_0ab2721435c7468c` `chr11:38–48 cM` (`97–75 BCE`, UK, `n=2`) | `rcl_5b1b1b767346612c:h1` (`3` SNPs, `0.047 cM`, `0.598`) | `20` (`15,095 BCE` Italy `Mura`) | `15` (`1550 CE` Spain `I7424`) | `97.1%` |

## Verification and reproduction

Two independent runs on the pinned Linux compute environment (Python `3.13.18`, NumPy `2.5.5`, Discovery `0.4.1`/`0.8.5`/`0.2.5`, `OPENBLAS_NUM_THREADS=1`) with `--workers 4` (`218.4 s`) and `--workers 3` (`268.4 s`) produced byte-identical JSON reports (`cmp` exit `0`, `118,782` bytes, SHA-256 `e047ea7d69f3f4c062f26f483cb6ae1d0d4fcb5c3e25474b6078aace79003ff7`).

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
nice -n 15 python3 -B -W error -m audits.biographies \
  --store work/archives/atlas-catalog/store \
  --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/biographies-primary.json --workers 4
nice -n 15 python3 -B -W error -m audits.biographies \
  --store work/archives/atlas-catalog/store \
  --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/biographies-repeat.json --workers 3
cmp work/biographies-primary.json work/biographies-repeat.json
cmp audits/biographies.json work/biographies-primary.json
```
