# Cis-Hitchhiking, Selective Sweeps, and Conserved Divergent Haplotypes

[Pre-registered design](SWEEPS_DESIGN.md) · [Results and input digests](sweeps.json)

Blind pattern discovery across ancient human genomes recovers the strongest selective sweeps, archaic haplotypes, and deep balanced polymorphisms well above local marker-density and recombination-rate controls, yet shows no general enrichment at subtler or secondary published selection loci. On sparse ancient calls, unsupervised multi-marker rare haplotypes track regional frequency shifts more reliably than any single constituent site and match supervised multi-site regressions, while longer multi-block combinations trail supervised regressions and do not retain excess linkage as a class beyond genome-wide ascertainment drift. The strongest genome-wide property that generalizes beyond individual cases is disjoint cross-block hitchhiking paired with diploid homozygote phase pinning, where carrying two copies of one block predicts flanking alleles monotonically across millennia in held-out families. At the same time, raw cluster rankings mix genuine adaptive haplotypes with structural duplications and pericentromeric spans, and bridged two-haplotype clusters divide roughly evenly among regionally exclusive lineages, coexisting variants, and redundant splits.

All analyses execute [SWEEPS_DESIGN.md](SWEEPS_DESIGN.md) (`SHA-256: 09d1da3f23b4f2cfee29631b15730708a3f10e1218816197ce40c1cf834d5005`) read-only on the frozen `atlas-catalog` store (`manifest.json` `SHA-256: 91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`, `3,131` connected rare clusters, `1,140` `m >= 3` rare haplotypes, `919` unmasked `short_ld`-backed `local_combination`s, and `73` bridged `K = 2` clusters) using conservative connected-component representatives (`cat_cc = 7,999`, held-out `held_cc = 2,530`, strict non-reference `fit_cc = 587`) and leave-one-chromosome-out ancestry controls (`LOCO PC1..PC10`). Full numerical outputs are stored in [sweeps.json](sweeps.json) (`275,134` bytes, `SHA-256: f43240dcaf6d71ab7ecef6f8dc0b100c37b6d0926e1ebb1c27bb3d333f3ba34d`), with `chr21,22` per-chromosome records spot-checked byte-identical across `--workers 6`, `--workers 2`, and serial `--workers 1` (`OPENBLAS_NUM_THREADS=1`).

## Summary of pre-registered decision gates

| Module | Primary question | Pre-registered outcome | Held-out summary (`held_cc` / `fit_cc`) |
|---|---|---|---|
| **S1** | Confound-matched enrichment at published selection & archaic loci | **Mixed — Tier A met; Tier B uninspected NOT MET** | Tier A (`excl. EPAS1`, `84` bins): `rare_max_pairs` `2.93×` (`p = 0.001`), `lc_max_abs_t` `1.73×` (`p = 0.001`), `has_lc` `1.30×` (`p = 0.009`); **Tier B uninspected (`53` bins)**: all `7` metrics at null (`p >= 0.350`, `±150 kb` identical) |
| **S2a** | Multi-locus temporal trajectory power vs. single-SNP baselines (`clean`, `err_1.0%`, `mask_50%`) | **NOT MET at `p <= 0.01` gate** | `rare_pair` doubles–triples `BestConstitSNP` `p < 0.05` replication (`22/106` vs. `10/106` clean; `9/29` vs. `3/29` rising, `p = 0.046–0.118`) and matches `AdditiveSNP`; on `local_combination`s, supervised `AdditiveSNP` outperforms `Pattern` in every regime (`32/60` vs. `22/60` clean) |
| **S2b** | Frequency-invariant cis-coupling retention `ΔJ_AB(Late − Early)` at sweeps vs. matched neutral | **NOT MET as a class** | Background `ΔJ_AB` rises `+0.194` across `913` LCs (`p = 0.001`); rising (`27`, `+0.119` vs. `+0.288`, `p = 0.894`) and sweep-overlapping (`57`, `+0.186` vs. `+0.221`, `p = 0.663`) LCs do not exceed matched neutral, though top individual sweeps (`LCT/MCM6 +0.82/+1.40`, `5q31 +0.14/+0.19`, `BNC2 +0.37/+0.32`) stay positive on both splits |
| **S3** | Disjoint cis-hitchhiking and two-copy (`Z = 2`) homozygote phase-pinning | **MET on `local_combination`s; replicated cis + exploratory low-mass pinning on `rare_pair`** | Replicated cis: `159/286` rare clusters (`+3,489.0` / `+1,217.7` nats, `p = 0.001`) and `410/919` LCs (`+5,044.7` / `+1,806.7` nats, `p = 0.001`). LC monotonic pinning: `590/757` (`77.9%`) posterior-weighted and `82/134` (`61.2%`) strict `P(Z=2) >= 0.80` (`Δ_2vs1 = +0.077`, `p = 0.001`); `46` LCs pin across `>= 2,000` yr. Rare clusters have `0/286` at `mass_z2 >= 2.0` (`pi^2` ceiling) and `183/204` (`89.7%`, `p = 0.001`) at exploratory `mass_z2 >= 0.25` |
| **S4** | Confound `R²` decomposition and `73` `K = 2` bridged-cluster audit | **Descriptive — low confound `R²`; heterogeneous `K = 2` classes** | Four technical/map covariates explain `2.86%` of `log(1 + n_pairs)` and `1.88%` of `LC min_z` (`12.07%` of physical span); *EPAS1* stays `#1 / 3,131` (`z = +6.68`). Of `73` `K = 2` clusters on `held_cc`, `23` are `divergent_exclusive` (`9` replicate on `fit_cc`), `24` `neutral_coexisting`, `16` `nested_or_cooccurring`, `10` `sparse_unpowered` |

## Synthetic model checks

Before scoring ancient genotypes, six planted-truth unit tests in [test_sweeps.py](../tests/test_sweeps.py) checked every statistical primitive in [pattern_atlas/models/sweeps.py](../pattern_atlas/models/sweeps.py):

- **Neutral recombination decay vs. marginal-frequency invariance (`Nulls 1–2`):** Under constant cis log-odds coupling `J_AB = 2.2` when marginal carrier probabilities double (`0.12 -> 0.24`), raw per-person `mean(ΔLL_i)` shifts positively by `+0.07`, whereas the 4-state latent binary `J_AB` estimator stays invariant (`|ΔJ_AB| < 0.25`); under neutral recombination decay (`J_AB: 2.4 -> 1.0`), `ΔJ_AB < 0` is recovered accurately.
- **Bait-density and recombination-desert null (`Null 3`):** Stratified resampling across `(pericentromeric, tv_density_quintile, cm_per_mb_quintile)` and confound OLS neutralize synthetic enrichment driven purely by high transversion density and low `cM/Mb`.
- **Planted sweeps, `Z = 2` phase-pinning, and `K = 2` exclusivity (`Positives 1–3`):** Multi-marker rare clusters exceed `BestConstitSNP` under `1%` error and `50%` masking on a planted sweep; Left-only diploid posteriors recover monotonic Right-block expected dosage (`E[Z_R | Z_L=2] > E[Z_R | Z_L=1] > E[Z_R | Z_L=0]`) with zero cross-block marker leakage; and `k2_exclusivity_stats` separates mutually exclusive `K = 2` regional haplotypes (`r_pc10 < 0`) from redundant co-occurring splits (`r_pc10 > +0.15`).

## Module S1: Confound-matched enrichment at published selection and archaic loci

Across `5,283` unmasked `500 kb` autosomal bins (`>= 5` eligible `1240K` transversions), every target bin matched its exact `(pericentromeric, tv_density_quintile, cm_per_mb_quintile)` stratum (`0` unmatched bins across all tiers) against `999` stratified null draws excluding all `88` benchmark intervals (`50` Tier A canonical, `8` Tier A-extended scoped comparators, `30` Tier B strictly uninspected).

| Benchmark tier (`±100 kb`, `n` matched bins) | `has_lc` obs / null (`p`) | `lc_max_abs_t` obs / null (`p`) | `has_rare_m3` obs / null (`p`) | `rare_max_markers` obs / null (`p`) | `rare_max_pairs` obs / null (`p`) | `has_k2_bridge` obs / null (`p`) |
|---|---:|---:|---:|---:|---:|---:|
| **All benchmark (`88` loci, `151` bins)** | `0.411` / `0.357` (`0.075`) | `0.635` / `0.454` (`0.016`) | `0.318` / `0.241` (`0.011`) | `2.29` / `1.63` (`0.001`) | `4.24` / `1.75` (`0.001`) | `0.040` / `0.023` (`0.136`) |
| **Tier A canonical (`50` loci, `86` bins)** | `0.500` / `0.389` (`0.013`) | `0.863` / `0.512` (`0.001`) | `0.442` / `0.250` (`0.001`) | `3.05` / `1.70` (`0.001`) | `6.69` / `1.90` (`0.001`) | `0.070` / `0.026` (`0.022`) |
| **Tier A excl. *EPAS1* (`49` loci, `84` bins)** | `0.500` / `0.386` (`0.009`) | `0.876` / `0.506` (`0.001`) | `0.440` / `0.250` (`0.001`) | `2.86` / `1.71` (`0.001`) | `5.67` / `1.94` (`0.001`) | `0.060` / `0.026` (`0.052`) |
| **Tier A sweeps (`32` loci, `53` bins)** | `0.566` / `0.381` (`0.003`) | `1.156` / `0.507` (`0.001`) | `0.396` / `0.250` (`0.010`) | `2.53` / `1.70` (`0.004`) | `4.75` / `1.96` (`0.005`) | `0.038` / `0.027` (`0.428`) |
| **Tier A archaic (`15` loci, `26` bins)** | `0.423` / `0.401` (`0.487`) | `0.418` / `0.522` (`0.718`) | `0.462` / `0.267` (`0.027`) | `3.00` / `1.84` (`0.013`) | `5.73` / `2.05` (`0.017`) | **`0.154` / `0.025` (`0.002`)** |
| **Tier B uninspected (`30` loci, `53` bins)** | `0.340` / `0.321` (`0.456`) | `0.430` / `0.396` (`0.350`) | `0.170` / `0.228` (`0.883`) | `1.38` / `1.52` (`0.720`) | `1.15` / `1.53` (`0.780`) | `0.000` / `0.019` (`1.000`) |
| **Tier B uninspected `±150 kb` (`60` bins)** | `0.333` / `0.319` (`0.449`) | `0.427` / `0.395` (`0.350`) | `0.167` / `0.224` (`0.908`) | `1.33` / `1.51` (`0.776`) | `1.13` / `1.51` (`0.817`) | `0.000` / `0.019` (`1.000`) |

The contrast between Tier A and Tier B sets a clear scope boundary for blind pattern discovery on the `1240K` transversion grid:

- **Tier A (`39 / 50` loci overlapped):** Even with *EPAS1/TMEM247* excluded, major canonical selective sweeps enrich in both `local_combination` incidence (`56.6%` vs. `38.1%`, `p = 0.003`), held-out West Eurasian temporal shift (`2.28×`, `p = 0.001`), and rare-cluster pair count (`2.43×`, `p = 0.005`), while adaptive archaic-introgression loci enrich strongly in `K = 2` bridged rare clusters (`6.24×`, `p = 0.002`, driven by *EPAS1*, *MUC19/LRRK2*, and *MC1R*) and `m >= 3` rare clusters (`1.73×`, `p = 0.027`) without elevating West Eurasian `local_combination` temporal shift (`p = 0.718`). Eleven Tier A loci show zero overlap within `±100 kb` (*FADS1/2*, *TLR1/6/10*, *IRF4*, *FUT2*, *ABO*, *TRPM8*, *HBB*, *MFSD12*, *CREBRF*, *SLC30A9*, *PNPLA3*; note that *FADS1/2* sits just outside `100 kb` of an adjacent rare cluster noted in `BIOGRAPHIES.md`).
- **Tier B strictly uninspected (`16 / 30` loci overlapped; `0 / 7` metrics enriched):** Although several Tier B loci carry notable individual patterns—*TLR5* (`6`-marker `10`-pair cluster + `1` LC), *TPCN2* (`4`-marker `6`-pair cluster + `3` LCs), *TCF7L2* (`2` LCs, `min_z = 6.74`), *SLC22A1* (`4` LCs, `min_z = 6.69`, `|t_held| = 1.93`), *PCDH15* (`3` LCs, `|t_held| = 1.92`), *APOA5* (`2` LCs), *CIITA/CLEC16A* (`2` LCs), and *HERC1* (`4` LCs)—`14 / 30` loci have zero overlap (*TRPV6*, *HMOX2*, *GC*, *APOBEC3B*, *G6PC2*, *PCSK9*, *SPINK5*, *GCH1*, *DTNBP1*, *FTO*, *EDARADD*, *CYP2R1*, *KCNQ1*, *BMP3*), and the `30`-locus tier as a whole matches neutral background at both `±100 kb` and `±150 kb`. Two mechanisms explain this split: Tier A focuses on the highest-amplitude hard/archaic haplotype blocks in the human genome (and carried prior scoping familiarity), whereas subtler, older, or polygenic selection candidates in Tier B do not generate long multi-transversion haplotypes above matched genomic background.

## Module S2a: Multi-locus temporal trajectories vs. single-SNP baselines

Evaluating all `919` `local_combination`s and all `1,140` `m >= 3` rare haplotypes inside `WestEurasia` (`cat_cc = 5,601`, `held_cc = 1,798`, `fit_cc = 415`) and `EastEurasia_CentralAsia` (`cat_cc = 1,379`, `held_cc = 407`, `fit_cc = 97`) across untouched calls (`clean`), `1.0%` symmetric genotyping error (`err_1.0%`), and `50%` held-out marker masking (`mask_50%`) separates the two pattern scales sharply.

### WestEurasia primary comparison (`cat_cc`-nominated `BH-FDR < 0.05` & `|t_cat| >= 3.0`, plus unfiltered all-pattern check)

| Layer & regime | Subset (`n`) | `Pattern` held `t` (`p < 0.05`) | `BestConstitSNP` held `t` (`p < 0.05`) | `AdditiveSNP` held `t` (`p < 0.05`) | `MatchedNeutral` held `t` | `Pat − Best` held (`p`) / fit (`p`) | `Pat − Add` held (`p`) |
|---|---|---:|---:|---:|---:|---:|---:|
| **`rare_pair` `clean`** | Nominated all (`106`) | `+0.428` (`22/106`, `20.8%`) | `+0.278` (`10/106`, `9.4%`) | `+0.439` (`19/106`, `17.9%`) | `−0.118` | `+0.150` (`0.118`) / `+0.094` (`0.202`) | `−0.011` (`0.531`) |
| **`rare_pair` `clean`** | Nominated rising (`29`) | `+0.986` (`9/29`, `31.0%`) | `+0.632` (`3/29`, `10.3%`) | `+1.024` (`9/29`, `31.0%`) | `+0.431` | `+0.354` (`0.060`) / `−0.069` (`0.617`) | `−0.037` (`0.780`) |
| **`rare_pair` `err_1.0%`** | Nominated all (`60`) | `+0.516` (`16/60`, `26.7%`) | `+0.413` (`8/60`, `13.3%`) | `+0.531` (`14/60`, `23.3%`) | `−0.221` | `+0.103` (`0.243`) / `+0.095` (`0.191`) | `−0.015` (`0.549`) |
| **`rare_pair` `err_1.0%`** | Nominated rising (`8`) | `+1.498` (`4/8`, `50.0%`) | `+0.613` (`1/8`, `12.5%`) | `+1.342` (`4/8`, `50.0%`) | `−0.181` | `+0.885` (`0.074`) / `+0.367` (`0.169`) | `+0.156` (`0.479`) |
| **`rare_pair` `mask_50%`** | Nominated all (`106`) | `+0.360` (`16/106`, `15.1%`) | `+0.316` (`11/106`, `10.4%`) | `+0.461` (`18/106`, `17.0%`) | `−0.228` | `+0.044` (`0.370`) / `+0.079` (`0.218`) | `−0.100` (`0.854`) |
| **`rare_pair` `mask_50%`** | Nominated rising (`29`) | `+0.852` (`5/29`, `17.2%`) | `+0.594` (`3/29`, `10.3%`) | `+0.952` (`6/29`, `20.7%`) | `+0.224` | `+0.258` (`0.046`) / `+0.130` (`0.216`) | `−0.100` (`0.846`) |
| **`rare_pair` `clean`** | All unfiltered (`1,140`) | `+0.213` (`118/1,140`, `10.4%`) | `+0.188` (`77/1,140`, `6.8%`) | `+0.281` (`119/1,140`, `10.4%`) | `−0.037` | `+0.025` (`0.278`) / `+0.005` (`0.415`) | `−0.068` (`0.932`) |
| **`local_comb` `clean`** | Nominated all (`60`) | `+1.275` (`22/60`, `36.7%`) | `+0.873` (`18/60`, `30.0%`) | **`+2.078` (`32/60`, `53.3%`)** | `+0.397` | `+0.402` (`0.085`) / `+0.187` (`0.166`) | `−0.803` (`0.997`) |
| **`local_comb` `clean`** | Nominated rising (`6`) | `+1.984` (`2/6`, `33.3%`) | `+2.397` (`4/6`, `66.7%`) | **`+4.607` (`6/6`, `100.0%`)** | `+0.306` | `−0.413` (`0.829`) / `−0.306` (`0.693`) | `−2.623` (`1.000`) |
| **`local_comb` `err_1.0%`** | Nominated all (`56`) | `+1.249` (`18/56`, `32.1%`) | `+0.829` (`17/56`, `30.4%`) | **`+1.789` (`26/56`, `46.4%`)** | `+0.417` | `+0.420` (`0.103`) / `+0.409` (`0.047`) | `−0.540` (`0.939`) |
| **`local_comb` `mask_50%`** | Nominated all (`60`) | `+0.723` (`17/60`, `28.3%`) | `+0.735` (`10/60`, `16.7%`) | **`+1.452` (`24/60`, `40.0%`)** | `+0.242` | `−0.012` (`0.516`) / `−0.103` (`0.665`) | `−0.730` (`0.988`) |
| **`local_comb` `clean`** | All unfiltered (`919`) | `+0.392` (`116/919`, `12.6%`) | `+0.617` (`172/919`, `18.7%`) | **`+1.521` (`422/919`, `45.9%`)** | `+0.321` | `−0.225` (`0.998`) / `−0.079` (`0.981`) | `−1.129` (`1.000`) |

Two practical conclusions follow directly from this table:

1. **Rare clusters (`3–20` markers) add practical noise resilience over single SNPs without needing time-supervised fitting.** Across every noise regime in `WestEurasia` (and in `EastEurasia_CentralAsia`, where `err_1.0%` unfiltered `Pat − Best = +0.073`, `p = 0.019`), `rare_pair` carrier posteriors double to triple the one-sided `p < 0.05` held-out replication rate of `BestConstitSNP` (`20.8%` vs. `9.4%` clean; `31.0%` vs. `10.3%` rising; `50.0%` vs. `12.5%` under `1%` error) and match supervised ridge `AdditiveSNP` (`+0.428` vs. `+0.439`), yet the mean signed-`t` margin stays modest (`p = 0.046–0.243`) and does not clear the strict pre-registered `p <= 0.01` gate.
2. **Common `1–2.5 cM` `local_combination` posteriors do not outperform supervised multi-SNP regression for temporal prediction.** Because a `local_combination` spans `~400–600` common SNPs across `2–3` windows, ridge `AdditiveSNP` freely pools every time-shifted SNP across the region (capturing both sweeps and residual sub-regional drift beyond `PC10`, hitting `422/919 = 45.9%` at `p < 0.05` even unfiltered), whereas the unsupervised chain posterior tracks one specific multi-window haplotype. The two strongest replicated rising `local_combination`s in `WestEurasia` remain canonical sweeps—`vtx_3b6cd42457b4ec42` (`5q31/SLC22A4/IRF1`, `t_cat = +9.95`, `t_held = +4.95`, `t_fit = +3.02`) and `vtx_c972152192574eec` (`LCT/MCM6`, `t_cat = +5.88`, `t_held = +3.90`, `t_fit = +3.10`)—alongside strongly declining combinations such as `vtx_b32d6b62e5fb79fc` (`chr2:197.83–199.32 Mb`, `t_held = −4.48`, `t_fit = −2.40`, opposing a rising combination at the same coordinates), `vtx_f90c4ad5313ea98c` (`chr6:47.26–48.93 Mb`, `t_held = −4.37`), `vtx_39410f9651011fc0` (`chr7:50.88–51.71 Mb`, `t_held = −4.02`, *COBL*), `vtx_f7582312670c7160` (`chr5:58.85–61.03 Mb`, `t_held = −3.99`), and `vtx_b5ccee30661857d7` (`chr7:11.86–12.69 Mb`, `t_held = −3.63`, *TMEM106B/THSD7A*).

## Module S2b: Frequency-invariant cis-coupling retention under selective sweeps

Across `913 / 919` `local_combination`s meeting the Early (`< 0 CE`, `890` `held_cc`) and Late (`>= 0 CE`, `908` `held_cc`) West Eurasian joint-carrier floor, the pre-registered class-wide sweep-retention test is **NOT MET**:

| Group (`n` target / matched) | `ΔJ_AB` `held_cc` obs / null (`p`) | `ΔJ_AB` adj. Early+span obs / null (`p`) | `ΔJ_AB` `fit_cc` obs / null (`p`) | `Δmean_dll` obs / null (`p`) | `dll_time_t` obs / null (`p`) |
|---|---:|---:|---:|---:|---:|
| **All eligible (`913`)** | `+0.1941` (`J_E = +0.631 -> J_L = +0.826`, `p = 0.001`) | — | — | `+0.00140` (`p = 0.001`) | — |
| **Rising `t_cat >= +2.0` (`27` / `27`)** | `+0.1188` / `+0.2884` (`0.894`) | `−0.0950` / `+0.0913` (`0.938`) | `+0.0638` / `+0.0281` (`0.377`) | `+0.00274` / `+0.00163` (`0.203`) | `+0.115` / `+0.179` (`0.627`) |
| **Falling `t_cat <= −2.0` (`141` / `138`)** | `+0.1690` / `+0.1992` (`0.719`) | `−0.0004` / `+0.0126` (`0.599`) | `+0.0337` / `+0.0073` (`0.282`) | `+0.00045` / `+0.00164` (`0.995`) | `+0.177` / `+0.215` (`0.662`) |
| **Sweep-overlapping (`61` / `57`)** | `+0.1858` / `+0.2212` (`0.663`) | `−0.0541` / `+0.0281` (`0.861`) | `+0.1649` / `+0.0120` (`0.031`) | `+0.00161` / `+0.00135` (`0.369`) | `+0.313` / `+0.234` (`0.319`) |

Continuous regression of `ΔJ_AB` on `t_cat` controlling for `J_Early`, `span_cm`, `log(cM/Mb)`, and `log(tv_density)` is likewise null (`β = +0.0193`, `t = +1.29`, `p = 0.196`; `dll_time_t` slope `t = +0.81`, `p = 0.419`).

Two concrete findings explain why `ΔJ_AB` fails as a class-wide discriminator while behaving sensibly at top individual sweeps:

1. **Background `J_AB` increases across the `0 CE` boundary (`+0.194`, `p = 0.001`).** Unlike fixed-horizon recombination decay measured forward from a matched early founder set (`BIOGRAPHIES.md` / `HYPERGRAPH.md`), `atlas-catalog` `local_combination`s were ascertained on a `catalog` cohort in which `52%` (`2,909 / 5,601`) of West Eurasians post-date `0 CE`. Many combinations represent post-Steppe Bronze/Iron Age or Medieval haplotypes that had not yet assembled—or were rarer and mixed with earlier Mesolithic/Neolithic backgrounds—before `0 CE`, raising late `J_AB` across neutral combinations as well.
2. **All five replicated rising `local_combination`s (`t_cat >= +2.0` and `t_held >= +2.0` with consistent `fit_cc` direction) show positive `ΔJ_AB` on both splits, while the remaining `~21` weak `t_cat` nominations regress to noise:**
   - `vtx_c972152192574eec` (`LCT/MCM6`, `1.50 cM`): `t_cat = +5.88`, `t_held = +3.90`, `J_E = +0.29 -> J_L = +1.11` (`ΔJ_held = +0.82`, `ΔJ_fit = +1.40`),
   - `vtx_3b6cd42457b4ec42` (`5q31/SLC22A4/IRF1`, `1.00 cM`): `t_cat = +9.95`, `t_held = +4.95`, `J_E = +1.57 -> J_L = +1.72` (`ΔJ_held = +0.14`, `ΔJ_fit = +0.19`),
   - `vtx_3940a3d768122f4b` (`chr1:35.37–37.00 Mb`, *AGO1/3/4–CSF3R* [exploratory RefSeq]): `t_cat = +2.38`, `t_held = +2.91`, `ΔJ_held = +0.38`, `ΔJ_fit = +0.69`,
   - `vtx_2eb8341d9cfb8a92` (`chr9:119.19–119.78 Mb`, *ASTN2/PAPPA/TRIM32* [exploratory]): `t_cat = +2.70`, `t_held = +2.19`, `ΔJ_held = +0.43`, `ΔJ_fit = +0.98`,
   - `vtx_ecf7658d50ff0522` (`chr2:197.83–199.32 Mb`, *HSPD1/HSPE1/BOLL* [exploratory], opposing falling `vtx_b32d6b62e5fb79fc`): `t_cat = +2.80`, `t_held = +2.10`, `ΔJ_held = +0.45`, `ΔJ_fit = +0.92`.
   Canonical benchmark combinations overlapping *BNC2* (`ΔJ_held = +0.37`, `ΔJ_fit = +0.32`), *MAPT/17q21.31* (`+0.79` / `+0.52`), *SH2B3/OAS1* (`+1.34` / `+0.21`), *SLC24A5* (`+1.52` / `+0.44`), and *EDAR* (`+0.62` / `+0.73`) also tighten coupling after `0 CE`, while falling combinations do not lose `J_AB` relative to neutral (`+0.169` vs. `+0.199`) even as their raw `Δmean_dll` drops (`+0.00045` vs. `+0.00164`, `z = −2.25`).

## Module S3: Genome-wide disjoint cis-hitchhiking and `Z = 2` homozygote phase-pinning

Generalizing the *EPAS1–TMEM247* disjoint two-copy design across all eligible `m >= 4`, `span >= 50 kb` rare clusters (`>= 20 kb` gap between disjoint Left and Right halves) and all `919` `local_combination` endpoint pairs (`Part 0` vs. `Part −1`, `1–2.5 cM` apart) yields the strongest, broadest genome-wide replication in this audit:

| Layer | Eligible | Replicated cis (`held > 0`, `fit > 0`, `z_J >= 2.5`) | Total `ΔLL_cis` `held_cc` / `fit_cc` (`p`) | Pre-reg posterior-weighted pinning (`mass_z2 >= 2.0`) | Strict hard `P(Z_L=2) >= 0.80` (`n_z2 >= 3`) | Exploratory low-mass pinning (`mass_z2 >= 0.25`) | `Z_L = 2` span `>= 2,000` yr |
|---|---:|---:|---:|---|---|---|---:|
| **`rare_pair` disjoint halves** | `286` | **`159 / 286` (`55.6%`)** | `+3,489.0` / `+1,217.7` (`0.001` / `0.001`) | `0` eligible (global `pi²` ceiling) | `0` eligible (`2^m` Bayes-factor ceiling) | **`183 / 204` (`89.7%`)**; `Δ_1vs0 = +0.149`, `Δ_2vs1 = +0.115` (`p = 0.001`) | `0` (hard `P >= 0.80`) |
| **`local_combination` endpoints** | `919` | **`410 / 919` (`44.6%`)** | `+5,044.7` / `+1,806.7` (`0.001` / `0.001`) | **`590 / 757` (`77.9%`)**; `Δ_1vs0 = +0.047`, `Δ_2vs1 = +0.059` (`p = 0.001`) | **`82 / 134` (`61.2%`)**; `Δ_1vs0 = +0.085`, `Δ_2vs1 = +0.077` (`p = 0.001`) | `672 / 899` (`74.8%`); `Δ_2vs1 = +0.062` (`p = 0.001`) | **`46` loci** |

### Why rare sub-blocks need posterior weighting while `local_combination`s support hard `Z = 2` calling

On a `4–6`-marker rare sub-block whose global reference frequency is `pi ~ 0.01`, the global Hardy–Weinberg homozygote prior is `pi² ~ 10⁻⁴`, so even observing all Left-block minor alleles on pseudohaploid calls (`2^m` likelihood ratio) cannot cross a hard `P(Z_L = 2) >= 0.80` gate under global priors (`0 / 286` rare clusters reach `mass_z2 >= 2.0`). On the exploratory low-mass threshold (`mass_z2 >= 0.25`, `mass_z1 >= 10`, `mass_z0 >= 20`), `183 / 204` (`89.7%`) rare clusters show strictly monotonic dosage scaling (`wmean_z2 > wmean_z1 > wmean_z0`, both `Δ_1vs0 = +0.149` and `Δ_2vs1 = +0.115` at `p = 0.001` across `22` chromosomes). By contrast, `short_ld` endpoint windows inside `local_combination`s aggregate `~200` transversions each, enabling strict `P(Z_L = 2) >= 0.80` homozygote calls on `134` powered combinations (`82 / 134 = 61.2%` monotonic, `Δ_2vs1 = +0.077`, `p = 0.001`), with `46` loci pinning cis-linked Right-block alleles across `>= 2,000` years on `held_cc` alone.

### Selected replicated disjoint cis-hitchhiking and multi-millennium `Z = 2` phase-pinned loci

| Vertex / Cluster | Locus (`GRCh37`, exploratory RefSeq in italics) | Layer & gap / span | `ΔLL_cis` `held` / `fit` (`z_J`) | `held_cc` `Z = 2 / 1 / 0` Right `E[Z_R]` resid. | Held-out `Z = 2` count & span |
|---|---|---|---:|---|---:|
| `vtx_3b6cd42457b4ec42` | **5q31 / *SLC22A4–IRF1*** (`chr5:129.02–132.13 Mb`) | `LC` (`1.00 cM`) | `+32.11` / `+7.07` (`8.14`) | Hard: `+0.374 > +0.091 > −0.091` (monotonic) | `20` hom., `7,523` yr |
| `vtx_5887d75966545b82` | ***ASIP / GDF5*** (`chr20:32.16–34.96 Mb`) | `LC` (`1.00 cM`) | `+10.58` / `+4.66` (`4.70`) | Hard: `+0.084 > +0.062 > −0.051` (monotonic) | `14` hom., `10,975` yr |
| `vtx_632075ba8b5e23d7` | ***EPAS1 / TMEM247*** (`chr2:46.5 Mb`) | `LC` (`1.00 cM`) | `+8.59` / `+0.88` (`4.20`) | Weighted: `+0.135 > +0.023 > −0.006` | `2` hom., `2,669` yr |
| `vtx_7a8bd0fc6acc89a1` | *CSMD1* (`chr8:4.47–4.70 Mb`) | `LC` (`1.00 cM`) | `+73.55` / `+18.40` (`13.50`) | Hard: `+0.500 > +0.352 > −0.121` (monotonic) | `23` hom., `7,118` yr |
| `vtx_e3f43e63bd985444` | *KCTD16 / HMHB1 / YIPF5* (`chr5:143.15–144.94 Mb`) | `LC` (`1.00 cM`) | `+52.22` / `+25.96` (`9.77`) | Hard: `+0.553 > +0.319 > −0.057` (monotonic) | `4` hom., `8,173` yr |
| `vtx_d082c73a77640414` | *SGCZ / TUSC3* (`chr8:14.97–15.68 Mb`) | `LC` (`1.00 cM`) | `+23.32` / `+8.93` (`6.59`) | Hard: `+0.490 > +0.045 > −0.049` (monotonic) | `16` hom., `7,963` yr |
| `vtx_7a343344092fbb8d` | *PDGFB / CACNA1I / CBX7* (`chr22:39.54–40.07 Mb`) | `LC` (`1.00 cM`) | `+3.08` / `+1.13` (`2.56`) | Hard: `+0.433 > +0.096 > −0.036` (monotonic) | `12` hom., `7,634` yr |
| `rcl_8e72de4066a9e2c3` | ***GPHN*** (`chr14:66.65–67.87 Mb`) | `rare_pair` (`12` SNPs) | `+54.28` / `+26.20` (`8.70`) | Weighted: `+0.891 > +0.483 > −0.010` | `0` hard (`pi²` cap) |
| `rcl_0d81820a724502f1` | ***SLC2A9*** (`chr4:9.8–10.1 Mb`) | `rare_pair` (`10` SNPs) | `+24.67` / `+11.01` (`5.49`) | Weighted: `+0.465 > +0.345 > −0.005` | `0` hard |
| `rcl_cdc6304067ed8d6f` | ***ABCC11***–chr16 centromere (`chr16:34.32–48.11 Mb`) | `rare_pair` (`16` SNPs, peri) | `+22.77` / `+2.86` (`8.74`) | Weighted: `+0.861 > +0.649 > −0.005` | `0` hard (structural) |
| `rcl_6c878f731a36ec03` | ***DARC / ACKR1*** (`chr1:159.17 Mb`) | `rare_pair` (`5` SNPs) | `+16.34` / `+4.75` (`4.43`) | Weighted: `+0.213 > +0.101 > −0.005` | `0` hard |
| `rcl_04bb92735149b16a` | ***LCT / MCM6*** (`chr2:136.55 Mb`) | `rare_pair` (`5` SNPs) | `+11.62` / `+7.86` (`5.18`) | Weighted: `+0.418 > +0.200 > −0.009` | `0` hard |
| `rcl_25978aeb469536e4` | ***EPAS1 / TMEM247*** (`chr2:46.55–46.87 Mb`) | `rare_pair` (`20` SNPs) | `+10.69` / `+7.05` (`5.63`) | Weighted: `+0.555 / +0.573 > −0.009` | `0` hard (`max_k=1` split) |
| `rcl_2ed07244c310bf4c` | ***MUC19 / LRRK2*** (`chr12:40.59–40.97 Mb`) | `rare_pair` (`6` SNPs, peri) | `+8.30` / `+3.54` (`2.69`) | Weighted: `+0.080 > +0.052 > −0.004` | `0` hard |

Notice two instructive caveats in S3: (1) *EDAR* (`vtx_885b944c272f9007`, `40` held-out `Z_L = 2` homozygotes across `8,474` yr) is **not** monotonic (`ΔLL_cis = −0.12`) because `PC10` absorbs almost the entire East Asian vs. West Eurasian allele-frequency cline at *EDAR*; (2) top unannotated hits include structural/pericentromeric bridges such as `vtx_934392262ceda542` (`chr11:45.98–57.16 Mb` spanning the chr11 centromere, `ΔLL_cis = +130.49`) and `rcl_9ab0ffd5d30b4050` (`chr1:146.60–146.68 Mb`, `1q21.1` *CHD1L/FMO5/PRKAB2* segmental duplication, `ΔLL_cis = +103.07`).

### Interpreting genome-wide cis hitchhiking and phase-pinning

Genome-wide monotonic phase-pinning across hundreds of loci does not imply a single uniform selective pressure. Instead, three nested mechanisms drive multi-millennium cis persistence in `atlas-catalog`, ordered from broadest baseline to sharpest locus-specific driver:

1. **Physical linkage and recombination barriers (universal baseline):** Along any chromosome tract where crossing-over is infrequent—or where a haplotype is young relative to the local recombination rate—carrying two copies of one block doubles expected flanking dose relative to carrying one copy under purely neutral transmission. Structural features (inversions, segmental duplications such as `1q21.1`, and pericentromeric spans such as `chr11` and `chr16`) suppress recombination physically and preserve multi-megabase cis phase across millennia without adaptive pressure.
2. **Founder bottlenecks and admixture waves (broad demographic engine):** Rapid population expansions, regional bottlenecks, and secondary admixture pulses copy ancestral chromosome ribbons into many descendants before meiosis fragments them. Because `atlas-catalog` ascertains recurring multi-marker combinations, neutral founder ribbons naturally populate the catalog alongside selected blocks and retain local phase even after broad continental axes (`LOCO PC1..PC10`) are removed.
3. **Environmental and biological selection (sharp locus-specific driver):** Where strong positive selection sweeps an adaptive allele upward faster than neutral drift, or balancing selection maintains deeply diverged haplotypes across regions, hitchhiking preserves long intact blocks even in normal- or high-recombination zones. Among loci standing out above local `cM/Mb` and matched controls in Modules S1, S3, and S4, the recurring ecological pressures align with three classic axes of human adaptation: pathogen and barrier immunity (*5q31/SLC22A4–IRF1*, *DARC/ACKR1*, *FLG/HRNR*, *SIGLEC12/6*, *TLR5*, *OAS1/3*), diet and metabolism (*LCT/MCM6*, *SLC2A9*, *CYP3A4/5*, *MUC19*), and climate, altitude, or ultraviolet radiation (*EPAS1/TMEM247*, *ASIP/GDF5*, *BNC2*, *SLC24A5*, *HERC2/OCA2*, *MC1R*).

In practice, disjoint cis prediction and homozygote phase-pinning track **unbroken physical transmission** of a chromosome segment across held-out families. Separating neutral founder or structural persistence from selection at any individual locus requires combining that physical intactness with additional evidence: survival inside normal-to-high recombination (`cM/Mb`) outside structural or pericentromeric spans, held-out regional temporal shift beyond `LOCO PC1..PC10`, or mutually exclusive `K = 2` geographic divergence anchored to a functional locus.

## Module S4: Confound decomposition and `K = 2` divergent-locus audit

### Confound OLS across `3,131` rare clusters and `919` `local_combination`s

| Response (`n`) | `R²` (`adj R²`) | `log(tv_per_100kb)` `β_std` (`t`) | `log(cM/Mb)` `β_std` (`t`) | `pericentromeric` `β_std` (`t`) | `mean_ref_MAF` `β_std` (`t`) |
|---|---:|---:|---:|---:|---:|
| Rare `log(1 + n_pairs)` (`3,131`) | **`0.0286`** (`0.0273`) | `+0.109` (`+5.30`) | `−0.182` (`−8.72`) | `+0.036` (`+2.01`) | `+0.034` (`+1.95`) |
| Rare `log(n_markers)` (`3,131`) | **`0.0314`** (`0.0301`) | `+0.111` (`+5.38`) | `−0.199` (`−9.55`) | `+0.028` (`+1.54`) | `+0.010` (`+0.59`) |
| Rare `log(1 + span_bp)` (`3,131`) | **`0.1207`** (`0.1195`) | `−0.073` (`−3.73`) | `−0.232` (`−11.70`) | `−0.002` (`−0.11`) | `+0.202` (`+12.02`) |
| `local_combination` `min_z` (`919`) | **`0.0188`** (`0.0145`) | `+0.222` (`+3.86`) | `−0.148` (`−2.50`) | `+0.048` (`+1.36`) | `−0.013` (`−0.39`) |
| `local_combination` `|t_held|` (`919`) | **`0.0055`** (`0.0011`) | `+0.078` (`+1.34`) | `−0.104` (`−1.75`) | `+0.026` (`+0.73`) | `+0.026` (`+0.79`) |

Local transversion density and recombination rate significantly shape cluster size (`t = +5.30` and `−8.72`), yet account for under `3.2%` of variance in cluster pair/marker counts and under `1.9%` of `local_combination` coupling strength. Confound residualization therefore preserves genuine high-recombination outliers while penalizing recombination deserts and pericentromeric spans:

### Top 15 confound-residualized rare clusters (`3,131` clusters; exploratory UCSC `hg19` RefSeq annotations)

| Resid. rank (raw) | Cluster ID | `GRCh37` coordinates | `m` / pairs / `K` | `tv/100kb` / `cM/Mb` / peri | `z_resid` | Pre-reg locus / *exploratory RefSeq genes* |
|---:|---|---|---:|---:|---:|---|
| **#1 (`#1`)** | `rcl_25978aeb469536e4` | `chr2:46.55–46.87 Mb` | `20` / `98` / `2` | `41.4` / `1.81` / `0` | **`+6.68`** | **EPAS1 / TMEM247** (archaic altitude sweep) |
| **#2 (`#3`)** | `rcl_0a08e0e42fb9d09a` | `chr14:97.99–98.09 Mb` | `13` / `78` / `1` | `20.0` / `2.58` / `0` | **`+6.47`** | *LINC02291 / LINC02325* (`ΔLL_cis = +94.5`, hotspot) |
| **#3 (`#2`)** | `rcl_cdc6304067ed8d6f` | `chr16:34.32–48.11 Mb` | `16` / `92` / `1` | `0.7` / `0.02` / `1` | **`+5.97`** | **ABCC11** flank (spans chr16 centromere — structural caution) |
| **#4 (`#5`)** | `rcl_a4beba35abeb24a3` | `chr3:17.31–17.89 Mb` | `11` / `49` / `1` | `5.7` / `0.58` / `0` | **`+5.45`** | *TBC1D5* (`ΔLL_cis = +75.8`) |
| **#5 (`#4`)** | `rcl_2003ee0b8e26a427` | `chr7:55.53–55.63 Mb` | `11` / `51` / `1` | `27.0` / `1.09` / `1` | **`+5.21`** | *VOPP1* (pericentromeric `7p11.2`) |
| **#6 (`#8`)** | `rcl_ac0f90380e20e9ca` | `chr20:55.86–56.00 Mb` | `12` / `40` / `2` | `25.3` / `2.87` / `0` | **`+5.21`** | *BMP7 / SPO11 / RBM38 / RAE1* (`2.87 cM/Mb` hotspot) |
| **#7 (`#7`)** | `rcl_c864b1c9539aa5fb` | `chr2:137.17–137.30 Mb` | `11` / `40` / `1` | `23.6` / `1.09` / `0` | **`+4.96`** | Intergenic `~540 kb` downstream of **LCT/MCM6** (*CXCR4–THSD7B* flank) |
| **#8 (`#6`)** | `rcl_8e72de4066a9e2c3` | `chr14:66.65–67.87 Mb` | `12` / `48` / `1` | `6.3` / `0.08` / `0` | **`+4.88`** | **GPHN** (deep yin-yang balancing locus) |
| **#9 (`#9`)** | `rcl_74f979978edb0080` | `chr5:15.36–15.48 Mb` | `11` / `38` / `1` | `14.5` / `0.60` / `0` | **`+4.86`** | *FBXL7* |
| **#10 (`#13`)** | `rcl_efa2d7523af81cc7` | `chr20:41.51–41.58 Mb` | `9` / `31` / `1` | `16.0` / `2.13` / `0` | **`+4.81`** | *PTPRT* (published archaic/selection candidate, rises `+3` ranks) |
| **#11 (`#12`)** | `rcl_e53f691cc8c2e70d` | `chr18:58.34–58.56 Mb` | `10` / `33` / `1` | `11.4` / `0.82` / `0` | **`+4.70`** | Intergenic `18q21.33` (`ΔLL_cis = +48.7`) |
| **#12 (`#11`)** | `rcl_405fb861190ae652` | `chr3:55.83–56.39 Mb` | `15` / `33` / `2` | `15.6` / `0.92` / `0` | **`+4.64`** | *ERC2* (`K = 2` divergent-exclusive `Oceania/Africa`) |
| **#13 (`#18`)** | `rcl_d187b1b0a140e92c` | `chr19:6.01–6.20 Mb` | `10` / `25` / `2` | `14.5` / `2.31` / `0` | **`+4.45`** | *RFX2 / ACSBG2 / MLLT1* (`2.31 cM/Mb`, rises `+5` ranks) |
| **#14 (`#10`)** | `rcl_9ab0ffd5d30b4050` | `chr1:146.60–146.68 Mb` | `9` / `35` / `1` | `19.0` / `0.65` / `1` | **`+4.37`** | *CHD1L / FMO5 / PRKAB2* (`1q21.1` segmental duplication — drops `4` ranks) |
| **#15 (`#15`)** | `rcl_921cec1348c9b69b` | `chr15:100.51–100.59 Mb` | `14` / `28` / `2` | `48.0` / `2.19` / `0` | **`+4.37`** | *ADAMTS17* (published height/selection candidate) |

Among other named benchmark clusters, *SIGLEC12/6* (`3.00 cM/Mb`) rises from raw `#50` to residualized `#35` (`z = +3.51`), *SLC2A9* sits at `#24` (`z = +3.83`), *TLR5* (Tier B) rises from `#100` to `#95` (`z = +2.61`), and pericentromeric *MUC19/LRRK2* drops from `#224` to `#340` (`z = +1.35`).

### Audit of all `73` bridged `K = 2` rare clusters

Evaluating all `73` `K = 2` clusters on strictly held-out `held_cc` (`2,530`) and `fit_cc` (`587`) representatives separates mutually exclusive regional haplotypes from redundant splits:

- **`held_cc` classification (`73` total):** `23 / 73` (`31.5%`) `divergent_exclusive` (`28 / 73` peak in distinct macro-regions), `24 / 73` (`32.9%`) `neutral_coexisting`, `16 / 73` (`21.9%`) `nested_or_cooccurring` (`r_pc10 > +0.15`, redundant/nested splits), and `10 / 73` (`13.7%`) `sparse_unpowered` (`min(n_h1, n_h2) < 3`).
- **`fit_cc` strict replication (`587` total):** `16` `divergent_exclusive`, `5` `neutral_coexisting`, `5` `nested_or_cooccurring`, `47` `sparse_unpowered` (reduced sample size).
- **Notable `divergent_exclusive` clusters (`held_cc` + `fit_cc` replication noted):**
  - **Replicated on both `held_cc` and `fit_cc` (`9` loci):** **EPAS1/TMEM247** (`rcl_25978aeb469536e4`, `WE/EE`, `20` SNPs), **MUC19/LRRK2** (`rcl_2ed07244c310bf4c`, `AM/AF`, `6` SNPs), *ERC2* (`rcl_405fb861190ae652`, `OC/AF`, `15` SNPs), `chr2:21.54–21.95 Mb` (`rcl_0e967a488883ed91`, `r_pc10 = −0.021`, `ch_ratio = 0.62`, `12` SNPs), *FNBP1/TOR1A/USP20* (`rcl_4d150efa046e9a1d`, `r_pc10 = −0.013`, `ch_ratio = 0.53`, `11` SNPs), `chr1:238.11–238.47 Mb` (`rcl_f21ef2803bcb8449`, `AF/EE`, `11` SNPs), `chr12:30.30–30.66 Mb` (`rcl_9ea13e5bd1bb3962`, `AM/EE`, `ch_ratio = 0.64`, `9` SNPs), `chr14:40.39–40.54 Mb` (`rcl_1bd043430b55e785`, `AF/EE`, `7` SNPs), and `chr2:39.85–40.00 Mb` (`rcl_b128a92c98000f1b`, `EE/OC`, `8` SNPs).
  - **Notable `held_cc`-exclusive loci (`fit_cc` sparse or neutral):** **CYP3A4/5** (`rcl_f6453c553b76a441`, `WE/AF`), *FLG/FLG2/HRNR* Epidermal Differentiation Complex (`rcl_bbcb9a6d14640500`, `chr1:152.16–152.86 Mb`, `r_pc10 = −0.015` [exploratory RefSeq]), *LY75/CD302/PLA2R1* (`rcl_bc5de3b2e1ae29f9`, `chr2:160.18–160.90 Mb`, `EE/OC` [exploratory]), and *COMMD3-BMI1/MLLT10* (`rcl_c0320066f77f841e`, `chr10:21.66–22.75 Mb`, `r_pc10 = −0.003` [exploratory]).

## Limits and reproduction

1. **Original `atlas-catalog` ascertainment remains in view:** Underlying vertices (`short_ld`, `rare_pair`, `local_combination`) were originally discovered on `catalog` across all eras (with `52%` of West Eurasian catalog individuals post-dating `0 CE`). Connected-component split isolation prevents family leakage and post-selection overfitting in Modules S1–S4, yet catalog era ascertainment shapes baseline `ΔJ_AB` in S2b and requires matched neutral controls rather than raw before/after sweeps.
2. **Overlap nominates physical loci rather than biological mechanisms:** Coincidence between a blind pattern cluster and a gene interval—especially exploratory RefSeq annotations in S4—marks a physical region and cannot separate selection from archaic introgression, structural inversions, segmental duplications (such as `1q21.1` and `chr16` centromere spans), or regional bottlenecks without dedicated population-genetic modeling.
3. **Exact reproduction:** Run with pinned inputs (`COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`, `PANEL` digest `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`, Discovery `ffe1594e551a1f5f306ce1114f6decdd2987febe`):

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
PYTHONPATH=.:/path/to/genetic-network-discovery \
python3 -B -W error -m audits.sweeps \
  --store work/archives/atlas-catalog/store \
  --panel-dir "$PANEL" \
  --release-dir "$RELEASE" \
  --workers 6 \
  --verify-chroms 21,22 \
  --out work/sweeps-replay.json
```
