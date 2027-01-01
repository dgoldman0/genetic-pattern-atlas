# Gene Context, Capture-Panel Diagnostics, and Ancient Trajectories of Archaic-Guided Companion Haplotypes

Most replicating archaic-derived haplotypes recovered outside the original rarity ceiling sit inside protein-coding genes, hold up when every flagged burial is excluded, and occur in regions with ordinary capture density rather than array-design spikes. Re-measuring local array density without counting a cluster's own markers or splitting it across arbitrary window edges separates genuine capture hotspots from ordinary genomic neighborhoods. Under those controls, the majority of novel and catalog-overlapping archaic tracts come from typical background coverage rather than targeted enrichment panels. Across ancient populations, the completely novel haplotypes trace distinct continental footprints—including East Eurasian and American-enriched Neanderthal and Denisovan tracts alongside predominantly West Eurasian segments—that persist from the terminal Pleistocene and Early Holocene into historical periods. Packaging both catalog annotations and these separate companion tracts into an external sidecar file lets readers inspect archaic context alongside the frozen human catalog without altering its core storage format or study boundaries.

[Main archaic audit](ARCHAIC.md) · [Trajectory ledger](archaic_trajectories.json) · [External supplement](archaic_supplement.json) · [Runner](archaic_trajectories.py) · [Standalone verifier](verify_archaic_trajectories.py)

---

## Scope, pinned inputs, and verification

This follow-up dossier examines all **`73` replicating Tier 1+2 archaic-guided companion haplotypes** reported in [ARCHAIC.md](ARCHAIC.md), spotlighting the **`15` completely novel haplotypes** with zero overlap against `atlas-catalog` (`rare_pair`, `local_combination`, or `mini_y_47`). It addresses three questions left open after the primary audit:

1. **Non-circular capture-panel diagnostics:** [ARCHAIC.md](ARCHAIC.md) noted that all `11 / 11` clusters falling below the genome-wide `p90` threshold (`<= 2` archaic-derived transversions per fixed `500 kb` bin) straddled fixed `500 kb` grid boundaries, making the uncentered fixed-bin test unsuitable for distinguishing ordinary capture coverage from archaic-admixture bait spikes. Here we evaluate total `1240K` transversion density in cluster-centered `500 kb` windows and archaic-derived transversion density *excluding the cluster's own markers* in centered `500 kb` and flanking `1 Mb` (`±500 kb`) windows.
2. **Clean-review sensitivity:** Every haplotype is re-scored on held-out non-SSA burials restricted strictly to `review == "none"` (`720`–`2,432` callable individuals across all `73` loci; `803`–`2,039` across the `15` novel loci) to test whether provisional or flagged archive burials drive replication.
3. **Gene context, ancient trajectories, and read-only supplement export:** Each interval is annotated against curated GRCh37 RefSeq transcripts (`ncbiRefSeq.txt.gz`, `SHA-256` `25d7be98...`; `NM_` protein-coding and `NR_` non-coding RNA), profiled across macro-regions and non-SSA chronological epochs, and exported into the generic manifest-pinned sidecar [archaic_supplement.json](archaic_supplement.json) (`supplement_schema: 1`, `store_manifest` `91f503e7...`).

All calculations ran strictly read-only against `archaic.json` (`SHA-256` `a85b71dd...`), `atlas-catalog` (`91f503e7...`), `genetic-networks` release `5b5f6c49...`, and UCSC hg19 `ncbiRefSeq.txt.gz` (`25d7be98...`). Every pin, count, and supplement schema invariant reconciles offline without NumPy via `python3 -BS -W error audits/verify_archaic_trajectories.py` (`archaic_trajectories.json` `SHA-256` `94fd8e57...`, `archaic_supplement.json` `SHA-256` `1c547f75...`).

---

## Aggregate summary across all `73` replicating haplotypes

| Diagnostic dimension | All `73` replicating | `15` completely novel | `58` catalog-overlapping | Genome-wide `1240K` baseline / criterion |
|---|---:|---:|---:|---|
| **Clean-review replication (`review == "none"`)** | **`70 / 73`** (`95.9%`) | **`13 / 15`** (`86.7%`) | `57 / 58` (`98.3%`) | $r_{\text{PC10,nonSSA}} \ge 0.30$, $p \le 0.001$, $r_{\text{fit}} > 0$ |
| **Protein-coding gene overlap (`NM_*`)** | **`51 / 73`** (`69.9%`) | **`11 / 15`** (`73.3%`) | `40 / 58` (`69.0%`) | Curated GRCh37 `ncbiRefSeq` coding spans |
| **Non-coding RNA only (`NR_*`, no `NM_*`)** | `9 / 73` (`12.3%`) | `2 / 15` (`13.3%`) | `7 / 58` (`12.1%`) | Curated GRCh37 `ncbiRefSeq` non-coding spans |
| **Fixed `500 kb` bin `<= p90` (`<= 2` arch TVs)** | `11 / 73` (`11/11` straddle) | `4 / 15` (`4/4` straddle) | `7 / 58` (`7/7` straddle) | Grid-boundary artifact; do not use alone |
| **Centered `500 kb` arch TVs `<= 2` (incl. self)** | `2 / 73` (both span `> 500 kb`) | `0 / 15` | `2 / 58` | Mechanical ceiling for `m >= 3` inside `500 kb` |
| **Centered `500 kb` total `1240K` TVs `<= p90`** | **`53 / 73`** (`72.6%`) | **`10 / 15`** (`66.7%`) | `43 / 58` (`74.1%`) | Genome-wide `p50 = 54`, `p90 = 87`, `p99 = 143.6` |
| **Centered `500 kb` *extra* arch TVs (`excl. self`) `== 0`** | **`50 / 73`** (`68.5%`) | **`10 / 15`** (`66.7%`) | `40 / 58` (`69.0%`) | Zero additional archaic TVs inside centered `500 kb` |
| **Flanking `1 Mb` (`±500 kb`) arch TVs (`excl. self`) `<= p90`** | **`63 / 73`** (`86.3%`) | **`13 / 15`** (`86.7%`) | `50 / 58` (`86.2%`) | Genome-wide `1 Mb` arch TV `p50 = 0`, `p90 = 3` |
| **Both normal total `1240K` AND normal flanking `1 Mb`** | **`49 / 73`** (`67.1%`) | **`10 / 15`** (`66.7%`) | `39 / 58` (`67.2%`) | Joint non-circular background coverage check |
| **Extreme total `1240K` TV hotspot (`> p99 = 143.6`)** | `6 / 73` (`8.2%`) | `1 / 15` (`6.7%`) | `5 / 58` (`8.6%`) | Explicit capture-spike flag (*MCPH1* in novel `15`) |

Three operational conclusions follow from these checks:

1. **Non-circular density metrics separate ordinary background loci from genuine capture spikes.** Because every discovered cluster contains at least `3` archaic-derived transversions, centering a `500 kb` window on any cluster narrower than `500 kb` forces its raw archaic-TV count to `>= 3 > p90 = 2`. The only `2 / 73` loci with `centered_500kb_arch_tv <= 2` (`chr19:37.38–37.91 Mb` *ZNF383–875* at `532.0 kb` and `chr6:49.89–50.40 Mb` *DEFB110–114* at `514.8 kb`) clear `<= 2` solely because their physical spans exceed `500 kb`. Once total `1240K` transversion coverage and excluding-self archaic flanks are measured instead, **`53 / 73` (`72.6%`)** overall and **`10 / 15`** novel haplotypes sit at or below the genome-wide `p90` total capture density (`<= 87` TVs per `500 kb`). On the same non-circular scales, **`50 / 73` (`68.5%`)** contain zero extra archaic-derived transversions inside the centered `500 kb` window, and **`63 / 73` (`86.3%`)** sit at or below the `p90` (`<= 3`) flanking `1 Mb` archaic density. At the same time, the diagnostic flags genuine capture spikes transparently: `6 / 73` exceed `p99` (`143.6`) total `1240K` TVs (`chr8` *CSMD1* `348`, novel `chr8` *MCPH1* `214`, `chr16:80.09 Mb` `189`, `chr2` *EPAS1/TMEM247* `187`, `chr16` *CDH13* `187`, and `chr4:10.16 Mb` `161`), and novel `chr12` *TMEM132D* (`108` total TVs, `5` extra centered archaic TVs, `10` flanking `1 Mb` archaic TVs) sits directly inside an archaic-admixture bait block.
2. **Removing every flagged or provisional burial leaves `70 / 73` (`95.9%`) intact.** Restricting held-out replication strictly to `review == "none"` drops only `3 / 73` clusters just below the `0.30` correlation threshold, and all three remain strongly positive ($p < 10^{-8}$): existing `chr9:112.60–112.70 Mb` (*PALM2AKAP2*, `r = +0.2995`, `fit = +0.3377`), novel `chr5:147.33–147.64 Mb` (*MARCOL, SPINK5, SPINK6, SPINK14*, `r = +0.2939`, `fit = +0.3396`), and novel `chr12:130.17–130.22 Mb` (*TMEM132D*, `r = +0.2821`, `fit = +0.1850`). Replication is therefore not driven by low-quality or provisional burials.
3. **Catalog-overlapping hits recover classic loci and Upper Paleolithic carriers.** Among the `58` catalog-overlapping companion tracts, `3` overlap Tier A archaic loci (*EPAS1/TMEM247*, *SIPA1L2*, *IFIH1*) and `1` overlaps a Tier A balancing locus (*GPHN*). Under the stricter per-locus callability floor used here for unbiased regional denominators (`n_obs >= ceil(m / 2)` markers observed, posterior `>= 0.80`, `>= 2` derived alleles), Upper Paleolithic `review == "none"` carriers persist on `chr8:33.81–34.19 Mb` (`RNI085`, Germany, `-43,925`), on five tracts in `Muierii2` (Romania, `-32,465`, including *ARHGAP42*, *FPR2/3*, *ATF3*, and *ASPN–OMD*), and on five tracts in `USR1` (Upward Sun River, Alaska, `-9,475`), including novel `chr4:130.68–131.03 Mb`.

---

## Gene, bait-density, and ancient trajectory dossier for the `15` novel haplotypes

To prevent sparse-coverage bias in regional and epoch carrier rates, denominators below count only held-out individuals with at least `ceil(m / 2)` markers called at the locus. Macro-regions follow `pattern_atlas.research.cohorts.MACRO_REGIONS`, where `Africa` includes both North Africa and Sub-Saharan Africa (while `p_SSA < 0.01` site filtering and `epoch_trajectories_nonssa` exclude Sub-Saharan Africa). For `chr4:130.68–131.03 Mb` (`m = 5`), Ranis `RNI081` (`-43,925`, Germany) carried `2 / 2` called derived alleles in [ARCHAIC.md](ARCHAIC.md) but falls below the `>= 3`-called denominator threshold used here, making `USR1` (`-9,475`, Alaska, `review == "none"`) the earliest callable carrier in the trajectory table.

| Locus (`GRCh37`, `m`, span) | Genes (`NM_*` coding; else `NR_*` / nearest) | Lineage (`N/D/S`; `forced`) | Clean-review `r` (`fit`) | Bait: `c500_tot` / `excl` / `flk1m` | Held-out carrier rates (`EEur` / `Amer` / `Oce` / `WEur`) | Earliest clean callable carrier (`date`) |
|---|---|---|---|---|---|---|
| `chr13:110.11–110.11 Mb` (`3`, `1.4 kb`) | Intergenic (`MYO16`, `248.6 kb`) | `0/3/0` (**Den**) | `+0.571` (`+0.609`) | `75` / `1` / `2` | `22.7%` / `5.7%` / `7.4%` / `8.0%`* | `Kolyma1` (Russia, `-7825`) |
| `chr14:74.38–74.61 Mb` (`3`, `235.2 kb`) | **`ALDH6A1, BBOF1, COQ6, ENTPD5, FAM161B, LIN52, ZNF410`** | `2/0/1` (**Nean**) | `+0.572` (`+0.522`) | **`53` / `0` / `0`** | `18.9%` / **`33.8%`** / `0.0%` / `11.3%` | `MNN006` (Russia, `-8702`) |
| `chr10:13.78–13.82 Mb` (`3`, `39.0 kb`) | **`FRMD4A`** | `3/0/0` (**Nean**) | `+0.557` (`+0.451`) | `95` / `2` / `3` | `9.8%` / `4.4%` / `0.0%` / `0.8%` | `DA249` (Russia, `-5890`) |
| `chr3:62.36–62.46 Mb` (`3`, `98.2 kb`) | **`CADPS`** | `2/0/1` (**Nean**) | `+0.483` (`+0.535`) | `92` / `0` / `7` | `0.7%` / `0.0%` / `0.0%` / **`5.4%`** | `NEO555` (Russia, `-6506`) |
| `chr14:86.33–86.61 Mb` (`3`, `278.5 kb`) | `LINC02316/28` (`FLRT2`, `211.7 kb`) | `3/0/0` (**Nean**) | `+0.519` (`+0.394`) | **`47` / `0` / `1`** | `12.6%` / `10.0%` / `0.0%` / `0.9%` | `Kolyma1` (Russia, `-7825`) |
| `chr1:31.03–31.12 Mb` (`3`, `88.0 kb`) | Intergenic (`MATN1`, `68.1 kb`) | `0/2/1` (**Den**) | `+0.440` (`+0.408`) | `92` / `1` / `2` | **`9.1%`** / `1.3%` / `0.0%` / `1.0%` | `Kolyma1` (Russia, `-7825`) |
| `chr4:130.68–131.03 Mb` (`5`, `355.6 kb`) | `LINC02465/66` (`C4orf33`, `640.8 kb`) | `5/0/0` (—) | `+0.488` (`+0.510`) | `67` / `1` / `1` | `16.7%` / **`30.4%`** / `19.4%` / `4.6%` | `USR1` (USA, `-9475`)† |
| `chr11:99.00–99.23 Mb` (`3`, `229.7 kb`) | **`CNTN5`** | `3/0/0` (**Nean**) | `+0.435` (`+0.395`) | **`61` / `0` / `1`** | `19.1%` / **`36.0%`** / `20.8%` / `5.1%` | `I2138` (Russia, `-6829`) |
| `chr9:33.64–33.97 Mb` (`3`, `338.3 kb`) | **`PRSS3, UBAP2, UBE2R2`** (`PTENP1`) | `3/0/0` (**Nean**) | `+0.376` (`+0.353`) | **`27` / `0` / `0`** | `2.1%` / `0.0%` / `0.0%` / **`5.1%`** | `I1763` (Ukraine, `-8131`) |
| `chr11:2.68–2.76 Mb` (`3`, `80.4 kb`) | **`KCNQ1`** (`KCNQ1OT1`) | `0/0/3` (**N+D**) | `+0.411` (`+0.462`) | **`64` / `0` / `1`** | `6.6%` / `8.9%` / `0.0%` / `1.1%` | `NEO116` (Russia, `-6192`) |
| `chr4:169.16–169.34 Mb` (`4`, `184.4 kb`) | **`DDX60, DDX60L`** | `1/2/1` (—) | `+0.357` (`+0.402`) | **`53` / `0` / `2`** | `7.6%` / **`19.6%`** / `2.1%` / `0.8%` | `Kolyma1` (Russia, `-7825`) |
| `chr8:6.49–6.53 Mb` (`3`, `38.6 kb`) | **`MCPH1`** (`MCPH1-AS1`) | `3/0/0` (**Nean**) | `+0.322` (`+0.384`) | `214`‡ / `0` / `1` | `9.5%` / `6.4%` / `0.0%` / `2.6%` | `Yumin` (China, `-6250`) |
| `chr22:20.75–20.93 Mb` (`4`, `184.4 kb`) | **`KLHL22, MED15, SCARF2, ZNF74`** | `4/0/0` (**Nean**) | `+0.368` (`+0.309`) | **`48` / `0` / `0`** | **`26.8%`** / `5.2%` / `21.4%` / `4.7%` | `I13098` (Russia, `-6284`) |
| `chr5:147.33–147.64 Mb` (`4`, `306.3 kb`) | **`MARCOL, SPINK5, SPINK6, SPINK14`** | `1/0/3` (—) | `+0.294`§ (`+0.340`) | **`74` / `0` / `0`** | `10.1%` / `3.4%` / `2.1%` / `2.2%` | `NE35` (China, `-7040`) |
| `chr12:130.17–130.22 Mb` (`4`, `56.2 kb`) | **`TMEM132D`** | `4/0/0` (—) | `+0.282`§ (`+0.185`) | `108` / `5` / `10`‡ | `6.3%` / **`27.8%`** / `3.1%` / `0.1%` | `DA248` (Russia, `-5696`) |

*\*`chr13:110.11 Mb` also shows `1 / 15` (`6.7%`) in the `Africa` macro-region (North African non-SSA burial; site-level `p_SSA < 0.01`). †Under the `>= 3`-called denominator rule, `USR1` (`-9,475`) is earliest callable; Ranis `RNI081` (`-43,925`) carried `2 / 2` observed derived sites in [ARCHAIC.md](ARCHAIC.md). ‡Explicit capture-panel spikes (`MCPH1` `> p99` total `1240K` TVs; `TMEM132D` `10 > p90` flanking archaic TVs). §Narrowly below `0.30` under `review == "none"`, though still positive ($p < 10^{-8}$).*

### Biological and spatio-temporal highlights among the `15` novel tracts

- **Background-density genic Neanderthal haplotypes across Eurasia and the Americas:** Eight novel tracts satisfy all three non-circular background coverage checks simultaneously (`c500_tot <= 87`, `c500_arch_excl == 0`, `flk1m_excl <= 3`). Standout genic examples include the `235.2 kb` `chr14` **`ALDH6A1–COQ6–ENTPD5–ZNF410`** block (`c500_tot = 53`, `0` extra or flanking archaic TVs; `33.8%` Americas, `18.9%` East Eurasia, `11.3%` West Eurasia, already present by `-8,702` in Russian Mesolithic `MNN006`), the `184.4 kb` `chr22` **`KLHL22–MED15–SCARF2–ZNF74`** block (`48 / 0 / 0`; `26.8%` East Eurasia, `21.4%` Oceania vs. `4.7%` West Eurasia), the `229.7 kb` `chr11` **`CNTN5`** tract (`61 / 0 / 1`; `36.0%` Americas, `20.8%` Oceania, `19.1%` East Eurasia), and the `80.4 kb` `chr11` **`KCNQ1 / KCNQ1OT1`** imprinted cardiac/metabolic locus (`64 / 0 / 1`, `forced` in both Neanderthal and Denisovan; `8.9%` Americas, `6.6%` East Eurasia).
- **Denisovan-enriched and antiviral innate-immunity loci:** Three novel tracts carry Denisovan-specific or Denisovan-enriched signatures. The `184.4 kb` `chr4` **`DDX60 / DDX60L`** antiviral RNA-helicase haplotype (`53 / 0 / 2`, `2` Denisovan-only, `1` Neanderthal, `1` shared) reaches `19.6%` in the Americas (`44 / 225`) and `7.6%` in East Eurasia (`34 / 449`) against `0.8%` in West Eurasia (`15 / 1,857`), appearing first in `Kolyma1` (`-7,825`). Two intergenic `forced` Denisovan tracts—`chr13:110.11 Mb` (`3 / 3` Denisovan-only, `75 / 1 / 2`, `22.7%` East Eurasia and `8.0%` West Eurasia, `208` carriers) and `chr1:31.03–31.12 Mb` (`68.1 kb` from *MATN1*, `9.1%` East Eurasia)—also appear by `-7,825` in `Kolyma1` and persist into historical periods (`1791–1800 CE`).
- **West Eurasian-enriched tracts and temporal stability:** Two novel Neanderthal tracts concentrate in West Eurasia while staying rare or absent in the Americas and Oceania: `chr9:33.64–33.97 Mb` (*PRSS3, UBAP2, UBE2R2, PTENP1*, lowest total capture density in the set at `27 / 0 / 0`, `5.1%` West Eurasia, present in Ukrainian Mesolithic `I1763` at `-8,131`) and `chr3:62.36–62.46 Mb` (*CADPS*, `5.4%` West Eurasia, peaking at `9.0%` in `-8,000` to `-4,000 BCE` and declining to `1.6%` after `+500 CE`). Across the remaining novel tracts, non-SSA frequencies remain broadly stable from the Mesolithic/Neolithic (`-8,000` to `-4,000 BCE`) through Medieval/post-Medieval periods (`> +500 CE`), reflecting persistent common introgressed standing variation rather than recent single-period expansions.

---

## Read-only external supplement workflow (`supplement_schema: 1`)

Both `Module A1` catalog annotations (`231` records across `rare_cluster`, `local_combination` vertices, and `mini_y_core`) and all `73` `Module A2` companion haplotypes (`15` novel, enriched with the RefSeq gene, clean-review, and non-circular bait fields above) are packaged in [archaic_supplement.json](archaic_supplement.json) (`SHA-256` `1c547f75...`). Because `pattern_atlas.supplements` validates the exact `store_manifest` SHA-256 digest (`91f503e7...`) using only the Python standard library, frozen `schema: 1` stores remain unchanged while supporting live read-only inspection:

```sh
# Summarize supplement provenance, category counts, and manifest pin
python3 -BS -m pattern_atlas.cli supplement "$STORE" audits/archaic_supplement.json --census

# List all 15 novel companion haplotypes or filter by genomic interval
python3 -BS -m pattern_atlas.cli supplement "$STORE" audits/archaic_supplement.json --section companion --novel
python3 -BS -m pattern_atlas.cli supplement "$STORE" audits/archaic_supplement.json --section companion --chrom 4 --start-bp 169000000 --end-bp 169500000

# Attach matching annotations and overlapping companion patterns when inspecting a catalog vertex
python3 -BS -m pattern_atlas.cli inspect "$STORE" --vertex <vertex_id> --supplement audits/archaic_supplement.json
```

---

## Reproduction

Run the standalone standard-library verifier from the repository root (checks both [archaic_trajectories.json](archaic_trajectories.json) and [archaic_supplement.json](archaic_supplement.json) via `SupplementCatalog`):

```sh
python3 -BS -W error audits/verify_archaic_trajectories.py
```

To regenerate both JSON outputs on a Linux compute host using the pinned Discovery toolkit (`adaptive_kinship 0.6.0`, `genetic_kinship 0.2.7`, `genetic_network 0.10.0`), supply the pinned read-only input paths and UCSC hg19 `ncbiRefSeq.txt.gz` (`SHA-256` `25d7be987073d8ecadb042da87837bfc469e432ec044353a5f28c8e9fa893238`):

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
nice -n 15 python3 -B -W error -m audits.archaic_trajectories \
  --archaic-json audits/archaic.json --refseq-gz "$NCBI_REFSEQ_HG19_GZ" \
  --archaic-cache work/archaic_panel.npz --epo-cache work/epo_e71_grid.npz \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/archaic_trajectories.json --out-supplement work/archaic_supplement.json
```
