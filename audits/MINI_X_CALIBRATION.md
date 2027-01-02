# Empirical Calibration of Autosomal Branched Families Against Human X Chromosomes and Autosomal Controls

Autosomal lineage families in our catalog behave like intermittently recombining X-chromosome haplotypes rather than non-recombining Y-chromosome trees. Even inside their tightest core spans, none of the studied autosomal families remain free of historical crossovers, and our lowest-recombination autosomal coldspots match real anciently replicated X-chromosome branched families across linkage, crossover, and haplotype structure. Typical non-coldspot autosomal families sit right alongside ordinary X-chromosome segments: more cohesive than typical autosomal background, yet unmistakably reshaped by rare, episodic crossovers over deep time. Describing autosomal lineage families as strict non-recombining trees therefore overstates their stability, whereas calibrating them against real X-chromosome behavior grounds the split between clonal lineages and intermittently recombining persistent haplotypes.

---

## 1. Scope, design, and phasing-error calibration (Module M1)

This audit implements [MINI_X_CALIBRATION_DESIGN.md](MINI_X_CALIBRATION_DESIGN.md) (frozen SHA-256 `e418954affa1610cbb95c4b080bbf01e51a534ca6c0582d3109cffdbc00ae265`) with zero access to the held-out Akbari reserve (`reserve_spent = 0`, all `1,637` reserve groups untouched). Living haplotypes come from the `1,399` trio-screened clean `1000` Genomes Phase 3 donors (`688` hemizygous males and `711` females; `2,798` autosomal copies and `2,110` X-chromosome copies). Every cross-chromosome comparison matches exact superpopulation counts at `N = 688` (`AFR = 134`, `AMR = 39`, `EAS = 178`, `EUR = 144`, `SAS = 193`), aligning autosomal and female X cohorts to the `688` physically hemizygous males who carry zero statistical phasing error across non-PAR `chrX` (`3.0–154.0 Mb`, `47,600` SNPs verified `100%` hemizygous in males).

Before comparing autosomal haplotypes to `chrX`, Module M1 bounds how much Phase 3 statistical phasing error can inflate four-gamete violations (`f_4gam`, requiring `>= 2` copies of all four binary gametes `00`, `01`, `10`, `11` across marker pairs with `MAF >= 0.02`) or depress pairwise $|D'|$ across matched non-PAR `chrX` windows.

| Module M1 `chrX` phasing parity check (`female − male`) | Windows | Median $\Delta f_{4\text{gam}}$ `[IQR]` | Mean $\Delta f_{4\text{gam}}$ | Median $\Delta |D'|$ `[IQR]` | Mean $\Delta |D'|$ |
|---|---:|---:|---:|---:|---:|
| Density-matched `chrX` (`N = 688` superpop-matched copies) | `71` | `+0.0046` `[-0.0038, +0.0123]` | `+0.0039` | `-0.0012` `[-0.0081, +0.0065]` | `-0.0011` |
| Uniform non-PAR `chrX` span sensitivity (`N = 688` copies) | `71` | `+0.0026` `[-0.0127, +0.0170]` | `-0.0037` | `-0.0029` `[-0.0127, +0.0164]` | `+0.0029` |
| Strict `1`-copy-per-donor parity (`N = 652` clean males vs. females) | `71` | `+0.0009` `[-0.0079, +0.0098]` | `+0.0021` | `+0.0027` `[-0.0045, +0.0096]` | `+0.0022` |
| `EUR`-only (`144` male vs. `144` female copies) | `70` | `-0.0102` `[-0.0349, +0.0232]` | `-0.0150` | `+0.0009` `[-0.0152, +0.0283]` | `+0.0081` |

Across all four parity checks, statistically phased female `chrX` chromosomes agree with physically hemizygous male `chrX` chromosomes to within `< 0.005` on median `f_4gam` and `< 0.003` on median $|D'|$. Statistical phasing error therefore cannot account for the `0.65–0.75` four-gamete violation rates observed across our autosomal families.

---

## 2. Ascertainment-matched real `chrX` branched families (Module M3)

To compare branched autosomal families against real human `chrX` under matched ascertainment, Module M3 ran a fresh hemizygous two-branch discovery and out-of-sample replication screen across `2,618` unrelated non-reserve ancient Akbari `test` males (`2,618` distinct family components: `Role 0 = 882`, `Role 1 = 882`, `Role 2 = 854`; `partial`-UDG `tv_only_guard == 0` subset `759 / 757 / 741`), using `17,695` aligned non-PAR non-palindromic `chrX` transversions (`32,629` total aligned non-palindromic SNPs).

* **Out-of-sample replication and null control:** Searching strictly inside `Roles 0+1` males (`2,959` eligible transversions with `MAF in [0.03, 0.25]` and `>= 60%` call rate; `222` positive-LD components) nominated `66` disjoint two-branch `chrX` loci. Of those, **`52/66` (`78.8%`) replicated out-of-sample** in held-out `Role 2` hemizygous males (one-sided Fisher mutual exclusion `Holm <= 0.05` and `>= 3` strict A-only and `>= 3` strict B-only males; `0/52` near the `chrX` centromere). Across **`5` independent within-role marker-shuffled negative controls** (carrying missingness with calls), the pipeline produced **`0` components, `0` nominations, and `0` replications** (`null_max = 0`).
* **Held-out `±100 kb` densification:** Across the `52` replicated `chrX` loci, screening `Roles 0+1` `partial`-UDG males (`|z0|, |z1| >= 3.0`, same sign) and evaluating in held-out `Role 2` `partial`-UDG males (`Holm <= 0.05`) added **`823` replicated branch markers** (median `13` added markers per locus; median `10.5` interior markers `[IQR 7.0–16.3]`, `17.0` full-span markers `[12.0–26.3]`; median defining span `152.5 kb` `[65.9–287.3 kb]`).
* **Living `1000G` hemizygous anatomy and GRCh37 `e71` EPO `chrX` rooting (`mini_x_chrx_branches.tsv`):**
  * **Topology:** Scoring all `52` replicated `chrX` families independently on `2,110` living clean X chromosomes (and `688` living hemizygous males) with `homo_sapiens_ancestor_X.fa` yields **`40/52` (`76.9%`) `bifurcating_sisters`** (`39/52` in males alone) and **`12/52` (`23.1%`) `nested`** (`7` `nested_A_from_B`, `5` `nested_B_from_A`). While the nested share exceeds autosomal Tier A (`1/30`, Fisher `p = 0.026`), `10` of the `12` nested `chrX` calls sit at exactly `1` private derived marker on the shorter arm (reflecting `chrX`'s lower `1240K` marker density, median `10.5` vs. `33.0` interior branch markers), and bifurcation still predominates `3.3:1`.
  * **Recurring intermediates and *cis* `AB` haplotypes:** Living `chrX` families carry conserved `mosaic_or_third_lineage` clusters at `35/52` (`67.3%`) loci (`114` clusters), `single_crossover_recombinant` clusters at `34/52` (`65.4%`) loci (`73` clusters), and `ancestral_trunk_precursor` haplotypes at `10/52` (`19.2%`) loci (`22` clusters)—closely matching autosomal Tier A (`22/30` mosaic/third, `19/30` recombinant/clipped, `3/30` ancestral trunk). Direct *cis* `C+A+B` combinations appear on hemizygous male chromosomes at **`25/52` (`48.1%`)** loci in living `1000G` males (`32/52` across `2,110` clean X copies) and already at **`21/52` (`40.4%`)** loci in ancient hemizygous Akbari males, where diploid compound heterozygosity is physically impossible.
  * **Holocene persistence:** Stratified flanking-decay permutation tests across ancient `partial`-UDG males (`77` testable arms) yield **`0/77` Holm-passing decay signals**, matching the `0/41` result on autosomal Tier A (`30`).
  * **Tightest `chrX` loci:** Even on real `chrX`, only `2/52` loci satisfy strict interior clonal criteria (`br_int_f4 <= 0.05`, `recomb_frac_int <= 0.02`, `ab_frac == 0`): `chrx_16_30386706` (`9` interior markers, `br_int_f4 = 0.0`, `recomb_frac_full = 0.040`) and `chrx_10_22537672` (`2` interior markers, `recomb_frac_full = 0.143`). One `403.5 kb` coldspot (`chrx_27_75739091`, `50` interior markers, `0.052 cM/Mb` sex-averaged) reaches `win_f4 = 0.080`, `win_|D'| = 0.977`, `br_int_f4 = 0.060`, `br_int_|D'| = 0.990`, and `recomb_frac_full = 0.0033`—tighter than every Stage D autosomal locus, yet still bifurcating (`18` vs. `32` private derived sites) with nonzero historical recombination.

---

## 3. Four-way recombination spectrum: interior vs. full span (Module M2)

To prevent marker-ascertainment bias, Module M2 scores every locus on two distinct layers at exact `N = 688` superpopulation matching:

1. **Unascertained physical window (`[start_bp, end_bp]`):** all contiguous non-palindromic `1240K` SNPs with `MAF >= 0.02` inside the locus boundaries, compared directly against `1:1` matched background controls.
2. **Branch-differentiating markers (interior vs. full `±100 kb` span):** separating `side == "inside"` plus aligned defining markers from the full `±100 kb` densified interval, directly comparing Stage D autosomes against the `52` ascertainment-matched `chrX` branched families.

Because `chrX` genetic maps in `chX1240/chrX.hdf5` report female-only rates (mean `1.19 cM/Mb`, `200 kb` window median `0.84 cM/Mb`) while `chrX` recombines only in females (`2/3` of transmissions), the table below reports **sex-averaged effective `cM/Mb`** (`2/3 × female cM/Mb` on `chrX`, sex-averaged map on autosomes).

| Calibrated cohort (`N = 688` matched) | `n` | Effective `cM/Mb` median `[IQR]` | Unascertained `win_f4` `[IQR]` | Unascertained `win_|D'|` `[IQR]` | `win_r2` median | `n_haps_80%` median | `EUR` `win_f4` median | Branch int `f_4gam` `[IQR]` | Branch int `|D'|` `[IQR]` | `recomb_frac` int → full | Living `ab_frac` median `[p75]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Ideal clonal `mini-Y` limit | — | `0.000` | `0.000` | `1.000` | — | `~2–3` | `0.000` | `0.000` | `1.000` | `0.000 → 0.000` | `0.000` |
| **Real `chrX` branched (`M3`)** | `52` | `0.348` `[0.210–0.644]` | **`0.643`** `[0.536–0.753]` | **`0.756`** `[0.668–0.817]` | `0.205` | `10.0` | `0.257` | **`0.667`** `[0.566–0.794]` | **`0.740`** `[0.630–0.840]` | **`0.107 → 0.255`** | `0.000` `[0.027]` |
| **Stage D coldspots** | `14` | `0.167` `[0.134–0.204]` | **`0.646`** `[0.486–0.752]` | **`0.758`** `[0.621–0.842]` | `0.156` | `20.5` | `0.505` | **`0.652`** `[0.559–0.785]` | **`0.726`** `[0.685–0.793]` | **`0.071 → 0.167`** | `0.000` `[0.002]` |
| **Stage D non-coldspots** | `57` | `0.539` `[0.362–0.794]` | **`0.725`** `[0.625–0.809]` | **`0.680`** `[0.555–0.730]` | `0.141` | `53.0` | `0.586` | **`0.750`** `[0.613–0.836]` | **`0.694`** `[0.581–0.749]` | **`0.158 → 0.206`** | `0.000` `[0.008]` |
| Stage D all (`Tier A 30`) | `71` (`30`) | `0.445` (`0.550`) | `0.704` (`0.719`) | `0.687` (`0.704`) | `0.142` (`0.150`) | `47.0` (`50.0`) | `0.582` (`0.600`) | `0.742` (`0.750`) | `0.702` (`0.688`) | `0.139 → 0.196` (`0.170 → 0.210`) | `0.000` `[0.007]` |
| **Uniform non-PAR `chrX` (sensitivity)** | `71` | `0.524` `[0.239–1.014]` | **`0.698`** `[0.454–0.857]` | **`0.676`** `[0.445–0.848]` | `0.153` | `20.0` | `0.374` | — | — | — | — |
| **Autosomal background (`auto_bg_71`)** | `71` | `0.979` `[0.535–1.762]` | **`0.784`** `[0.684–0.841]` | **`0.529`** `[0.429–0.662]` | `0.090` | `207.0` | `0.748` | — | — | — | — |
| Density-matched `chrX` (`chrx_matched_71`)* | `71` | `1.421` `[0.943–2.643]` | `0.863` `[0.746–0.912]` | `0.449` `[0.363–0.595]` | `0.085` | `267.0` | `0.637` | — | — | — | — |

*\*Diagnostic note on `chrx_matched_71`:* Pre-registered `1:1` matching on both physical span and exact marker count forced sparser `1240K` `chrX` (median `236` polymorphic SNPs/Mb on `chrX_branched`) to match Stage D autosomal SNP density (median `383` polymorphic SNPs/Mb). That density constraint pushed `35/71` (`49.3%`) of `chrx_matched_71` windows into high-recombination sub-telomeric zones (`< 30 Mb` or `> 130 Mb`, median female rate `2.79 cM/Mb`, effective `1.42 cM/Mb` overall vs. `0.56 cM/Mb` non-PAR `chrX` median). Adding the deterministic `chrx_span_uniform_71` sensitivity control (uniform non-PAR `chrX` matching physical span `W_bp` without forcing autosomal SNP density) removes that bias and recovers the unbiased `chrX` baseline (`0.524 cM/Mb` effective, `win_f4 = 0.698`, `win_|D'| = 0.676`).

### Key statistical comparisons

1. **Autosomal coldspots (`14`) align quantitatively with real `chrX` branched families (`52`):** Comparing `stage_d_coldspots_14` against `chrx_branched` shows near-identical distributions on unascertained `win_f4` (`0.646` vs. `0.643`, Mann-Whitney `p = 0.83`), `win_|D'|` (`0.758` vs. `0.756`, `p = 0.87`), branch-interior `f_4gam` (`0.652` vs. `0.667`, `p = 0.77`), branch-interior `|D'|` (`0.726` vs. `0.740`, `p = 0.88`), `recomb_frac_int` (`0.071` vs. `0.107`, `p = 0.45`), `recomb_frac_full` (`0.167` vs. `0.255`, `p = 0.11`), and `ab_frac` (`0.000` vs. `0.000`, `p = 0.17`).
2. **Autosomal non-coldspots (`57`) align with uniform non-PAR `chrX` background (`71`) and stay below autosomal background (`auto_bg_71`):** `stage_d_noncoldspots_57` matches `chrx_span_uniform_71` on effective recombination (`0.539` vs. `0.524 cM/Mb`), `win_f4` (`0.725` vs. `0.698`, Mann-Whitney `p = 0.44`), and `win_|D'|` (`0.680` vs. `0.676`). Across all `71` paired loci, Stage D windows sit significantly below same-chromosome `auto_bg_71` on `win_f4` (median paired shift `-0.043`, `48/71` lower, Wilcoxon `p = 0.0030`) and significantly above `auto_bg_71` on `win_|D'|` (median paired shift `+0.093`, Wilcoxon `p = 5.0 × 10^-6`).
3. **Stripping `±100 kb` flanks reduces four-gamete recombination sharply but leaves pervasive interior recombination:** Removing flanking markers lowers `br_f4` strongly on both Stage D autosomes (`0.800 → 0.742`, paired Wilcoxon `p = 9.6 × 10^-8`) and `chrX` branched families (`0.791 → 0.667`, paired Wilcoxon `p = 2.9 × 10^-7`), and reduces interior median `recomb_frac` (coldspots `0.167 → 0.071`, `chrX` branched `0.255 → 0.107`). Even inside their interior spans, however, `65/70` (`92.9%`) testable Stage D loci carry living single-crossover recombinants, `23/66` (`34.8%`) aligned loci carry living *cis* `C+A+B` copies, and `71/71` show `br_int_f4 >= 0.111` (`win_f4 >= 0.341`).
4. **Population-specific bottleneck contrast (`EUR` vs. global):** Within `EUR` alone, `chrX` branched families (`win_f4_eur = 0.257`) and uniform `chrX` (`0.374`) show lower four-gamete rates than autosomal coldspots (`0.505`) and non-coldspots (`0.586`), consistent with `chrX`'s smaller effective population size ($N_{e,X} \le \frac{3}{4} N_{e,\text{auto}}$) during out-of-Africa bottlenecks.

---

## 4. Empirical placement of all `71` Stage D loci (Module M4)

Placing all `71` Stage D autosomal loci onto the calibrated spectrum yields a clear empirical map:

| Empirical regime band (`N = 688`, unascertained `win_f4`) | Stage D all (`71`) | Coldspots (`14`) | Non-coldspots (`57`) | Tier A (`30`) |
|---|---:|---:|---:|---:|
| Clonal ideal (`win_f4 == 0.0`) | **`0`** | `0` | `0` | `0` |
| Below uniform `chrX` `p25` (`<= 0.454`) | **`5`** | `3` | `2` | `1` |
| Uniform `chrX` `p25` to median (`0.454–0.698`) | **`29`** | `6` | `23` | `13` |
| Uniform `chrX` median to `auto_bg` median (`0.698–0.784`) | **`16`** | `3` | `13` | `6` |
| Above `auto_bg` median (`> 0.784`) | **`21`** | `2` | `19` | `10` |
| **Strict interior clonal (`br_int_f4 <= 0.05`, `rec_int <= 0.02`, `ab == 0`)** | **`0 / 71`** | `0 / 14` | `0 / 57` | `0 / 30` |

Against the ascertainment-matched `chrx_branched` (`n = 52`) quartiles (`p25 = 0.536`, median `0.643`, `p75 = 0.753`), **`45/71` (`63.4%`)** Stage D loci—including **`10/14` (`71.4%`)** coldspots—fall within or below the upper quartile of real `chrX` branched families (`10` below `p25`, `15` in `p25–median`, `20` in `median–p75`, `26` above `p75`).

### Tightest autosomal loci vs. broad-window local islands

Only four of `71` Stage D loci reach `br_int_f4 <= 0.40` and `recomb_frac_int <= 0.05`, illustrating both the upper edge of autosomal cohesion and why window-level and interior-level metrics should remain distinct:

| Locus | Coldspot / Tier A | `n_br_int` (`cM`) | `win_f4_688` (`cM/Mb`) | `br_int_f4_688` (`|D'|`) | `recomb_frac` int → full | `ab_frac` | Behavior |
|---|---|---:|---:|---:|---:|---:|---|
| `loc_39_c09_121129377` | `0` / `1` | `9` (`0.0016`) | `0.341` (`0.736`) | **`0.111`** (`0.975`) | `0.0022 → 0.1157` | — | Tightest autosomal interior (`quasi-clonal` boundary); `±100 kb` flanks recombine (`br_full_f4 = 0.714`). |
| `loc_30_c08_66980584` | `1` / `0` | `33` (`0.0131`) | `0.401` (`0.102`) | **`0.295`** (`0.946`) | `0.0102 → 0.0215` | `0.000` | Tight `128 kb` coldspot (`mini-X` tight end); low recombination across both interior and flanks. |
| `loc_60_c16_50038302` | `0` / `0` | `16` (`0.0162`) | `0.580` (`0.312`) | **`0.283`** (`0.912`) | `0.0021 → 0.1459` | `0.045` | Tight interior (`0.016 cM`), yet carries `18` living *cis* `AB` copies (`4.5%`). |
| `loc_03_c01_31062584` | `0` / `1` | `12` (`0.0186`) | `0.879` (`1.773`) | **`0.348`** (`0.918`) | `0.0048 → 0.0048` | `0.000` | Local `0.019 cM` cohesive branch island embedded inside a broadly recombining `139 kb` window. |

At the other end, `21/71` loci sit above `auto_bg_71` median `win_f4` (`> 0.784`, including long multi-block loci such as `loc_45_c11_83449770` at `win_f4 = 0.915` across `867 kb`, `loc_28_c07_11893555` at `win_f4 = 0.884`, and `loc_35_c09_6202701` at `win_f4 = 0.886`): their overall windows recombine like typical autosomes, while specific branch configurations survive on shorter internal segments.

---

## 5. Implications for formal definitions (`mini-Y` vs. `mini-X` vs. recombining)

This calibration supplies four concrete empirical constraints for drafting formal and plain-language definitions (deferred for author review before creating `DEFINITIONS.md` or revising `README.md`):

1. **Reserve `mini-Y` (clonal autosomal haplotype) for an extreme, empirically rare regime:** Across all `71` Stage D autosomal families, **`0/71`** meet strict clonal criteria (`br_int_f4 <= 0.05`, `recomb_frac_int <= 0.02`, `ab_frac == 0`) and only **`1/71`** (`loc_39_c09_121129377`) meets a relaxed quasi-clonal interior bound (`br_int_f4 <= 0.15`), while still recombining in its `±100 kb` flanks. Earlier study identifiers (`MINI_Y_FAMILIES`, `MINI_Y_SURVEY`, `MINI_Y_DIPLOID`) remain frozen historical archive names rather than literal biological classifications.
2. **Anchor `mini-X` (intermittently recombining persistent haplotype) to real human `chrX` behavior:** Real human `chrX` branched families (`52` anciently replicated loci) and uniform non-PAR `chrX` windows (`71`) span effective recombination `~0.1–0.75 cM/Mb`, unascertained `win_f4 ~ 0.45–0.78`, branch-interior `f_4gam ~ 0.55–0.80`, interior crossover fractions `~0.03–0.35`, sustained intact branch persistence over millennia (`0/77` Holocene flanking collapse), and predominantly bifurcating sister topologies (`77%` on `chrX`, `97%` on autosomal Tier A) alongside recurring crossover and mosaic intermediates. That empirical envelope covers roughly two-thirds to three-quarters of our Stage D catalog (`45/71` within/below `chrX` branched `p75`; `50/71` at or below `auto_bg` median), including `10/14` coldspots.
3. **Separate local branch-island cohesion from broad-window recombination:** Loci above autosomal background `win_f4 > 0.784` (`21/71`) should not be conflated with `mini-X` coldspots; where branch alleles still cohere across a compact sub-block (e.g., `loc_03_c01_31062584`), the regime applies strictly to the cohesive sub-interval rather than the whole span.
4. **Keep multi-chromosome co-occurrence strictly separate:** Multi-chromosome ensembles (`S0`–`S5` persistence scale in [PERSISTENCE_SCALE.md](PERSISTENCE_SCALE.md)) are unlinked across chromosomes and reflect shared population or community history rather than physical single-copy linkage.

---

## 6. Verification and reproducibility

* **Compact ledger & tables:** [mini_x_calibration.json](mini_x_calibration.json), [mini_x_autosomal_loci.tsv](mini_x_autosomal_loci.tsv) (`71` rows), [mini_x_chrx_branches.tsv](mini_x_chrx_branches.tsv) (`52` rows), [mini_x_matched_windows.tsv](mini_x_matched_windows.tsv) (`71` rows).
* **Compressed archive (outside Git):** `work/archives/mini-x-calibration/mini_x_calibration_detail.json.gz` (`145,646` bytes, SHA-256 `075ead579585695b1eb2e0b132aae1e3613c82f5bdfc96c40caa73de82098fac`).
* **Worker-count & repeat determinism (`OPENBLAS_NUM_THREADS=1`):** Verified byte-identical in-process on `chr21` (`879caeed...`), `chr22` (`88dc596f...`), and full `chrX` (`a5af7ded...`); runtime `62.6 s` with `8` workers under Python `3.11.18`, NumPy `2.4.6`, SciPy `1.17.1`, h5py `3.16.0`.
* **Verification commands:**
  * `python3 -BS -W error audits/verify_mini_x_calibration.py --archive work/archives/mini-x-calibration`
  * `python3 -B -W error -m unittest tests/test_regime_calibration.py tests/test_architecture.py`
