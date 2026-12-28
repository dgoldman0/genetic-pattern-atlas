# Probabilistic Pattern Recognition and Matched Rare-Marker Controls

Does probabilistic, copy-aware recognition over the frozen [working catalog](POPULATION.md) (`atlas-catalog`, manifest SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`) recover signal that hard conjunctions discard—and do the catalog's `8,425` selected rare transversions outperform equally sized collections of other `< 3%` MAF transversions matched on frequency and coverage?

Evaluating all four [pre-registered modules](RECOGNITION_DESIGN.md) strictly out-of-fit on the `1,853` held-out nuclear family units in `fit` separates three distinct empirical outcomes:

1. **Probabilistic recognition yields large gains over hard conjunctions across every task, and delivers strong unsupervised local allele prediction.** Connected `rare_pair` clusters (`3,131` local clusters: `3,058` fitted with one rare haplotype and `73` multi-marker clusters split into two) cut held-out masked rare-allele Brier error by `15.7%` versus reference frequency (`0.01439` vs. `0.01706`) and `11.9%` versus binary pair indicators (`0.01634`) across `8,450,649` masked calls, raising AUC from `0.6664` to `0.8149`—and cutting log-loss by `56.4%` (`1.4251` to `0.6215`) on the `131,703` masked calls where exactly one other rare allele was observed. On regional contrasts and cold heterozygous tract scans, copy-aware recognition recovered most of the conjunction deficit (`RP_Cluster_CopyAware` beat `RP_Binary_LLR` on `12/12` per-chromosome regional AUCs by `+0.0897`; `LC_HMM_2Copy` beat `LC_Binary` on `11/12` by `+0.1421` and `LC_Product` on `12/12` by `+0.1200`).
2. **In supervised regional attribution and cold `4 Mb` heterozygous tract rediscovery, the rare-marker gain comes from the `< 3%` MAF tier rather than from `rare_pair` marker selection.** Matched 1-to-1 on reference MAF and call rate (`max KS_maf = 0.0100`, `max KS_cov = 0.0113` across `5` draws), `AtlasRare` (`8,425` markers) matched `MatchedRandomRare` on regional separation (`8/12` wins, mean per-chromosome AUC `0.7216` vs. `0.7261`, failing the `>= 9/12` criterion) and trailed `MatchedRandomRare` on `4/6` pseudohaploid cold rediscovery contrasts. Opening all `65,451` reference-eligible `< 3%` transversions (`AllRare`) outperformed `AtlasRare` on `12/12` per-chromosome regional AUCs (`+0.0956`) and on `5/6` pseudohaploid plus diploid cold rediscovery contrasts (`p = 5.0 × 10⁻⁸` to `0.018`).
3. **For regional classification and cold `4 Mb` screening, probabilistic pattern models tie or trail matched copy-aware single SNPs on identical markers.** `RP_Cluster_CopyAware` tracked `RP_SingleSNP_CopyAware` closely across regional contrasts (`4/12` per-chromosome wins, `0.7144` vs. `0.7216`) and cold rediscovery (`1/6` significant gain on `Americas`, `p = 0.015`, tied on `5/6` and diploid). Removing the six-marker floor and modeling two copies narrowed the `short_ld` and `local_combination` deficits substantially (`ShortLD_2Copy` beat `ShortLD_1Copy` on `11/12` regional contrasts and cut diploid cold median rank from `217.0` to `128.0`, `p = 2.5 × 10⁻⁷`), yet both remained behind copy-aware single SNPs on the exact same markers (`0/12` per-chromosome wins for `ShortLD_2Copy` vs. `CommonTV_SingleSNP` and `LC_HMM_2Copy` vs. `LC_SingleSNP`).

The [numerical audit](recognition.json) (SHA-256 `4454f8dac0feb37b70c7244ba04e54ed545c78f91f350065372f080910c0c203`) records all inputs, denominators, per-contrast metrics, and paired tests.

## Module 1: Matched rare-marker selection control

Applying the exact `atlas-catalog` reference eligibility rule on `reference` (`2,069` individuals) reproduced all `65,451` `< 3%` MAF transversions (`8,425` in `AtlasRare`, `57,026` in `NonAtlasRare`). Because `rare_pair` discovery selects recurring co-occurring markers, `AtlasRare` sits higher in the `< 3%` MAF tail and has slightly higher reference call rate than the full `65,451`-marker pool (`mean MAF 0.01706` vs. `0.01016`; `mean ref call rate 0.4480` vs. `0.4296`). Stratifying `NonAtlasRare` within each chromosome by `20` global reference MAF quantiles and `10` reference call-rate quantiles matched all five `8,425`-marker random draws tightly on both `reference` and held-out `fit`:

| Marker set | Markers | Ref mean MAF | Ref mean call rate | Held-out `fit` call rate | Max KS vs. `AtlasRare` (MAF / cov) |
|---|---:|---:|---:|---:|---:|
| `AtlasRare` (`rare_pair` columns) | `8,425` | `0.017064` | `0.448013` | `0.541308` | `—` |
| `MatchedRandomRare` (`5` draws, range) | `8,425` | `0.016982–0.017001` | `0.446055–0.446361` | `0.534973–0.535490` | `0.00997 / 0.01128` |
| `AllRare` (all eligible `< 3%` TVs) | `65,451` | `0.010161` | `0.429641` | `—` | `—` |

Two structural properties explain why `AtlasRare` does not beat `MatchedRandomRare` in population-level single-SNP screening despite carrying strong within-cluster LD: the `8,425` `AtlasRare` columns are concentrated into `3,131` tight clusters (median span `0.0165 cM`), yielding fewer effectively independent loci per marker than `8,425` unclustered matched rare markers, while discarding `87.1%` (`57,026 / 65,451`) of the rare transversion tier leaves substantial independent regional signal unused.

## Module 2: Unsupervised masked allele prediction on held-out `fit` families

Across all `1,853` held-out `fit` family representatives (`0` regional labels used), leaving each observed marker out in turn and predicting its draw from the remaining markers in its cluster or window directly tests local pattern recognition in sparse genomes.

### Rare clusters (`3,131` clusters, `8,450,649` masked calls)

| Stratum (`n` masked calls, `mean_y`) | `RefFreq` Brier / LL | `BinaryPair` Brier / LL | `RareCluster_CopyAware` Brier / LL | AUC (`Ref` / `Bin` / `Cluster`) |
|---|---:|---:|---:|---:|
| All (`8,450,649`, `0.0174`) | `0.017059` / `0.086378` | `0.016338` / `0.081709` | **`0.014387` / `0.067184`** | `0.6144` / `0.6664` / **`0.8149`** |
| Isolated pairs `m = 2` (`4,131,749`, `0.0173`) | `0.016939` / `0.085756` | `0.016939` / `0.085756` | **`0.015035` / `0.072441`** | `0.6209` / `0.6209` / **`0.7622`** |
| Multi-marker `m >= 3` (`4,318,900`, `0.0175`) | `0.017174` / `0.086973` | `0.015762` / `0.077837` | **`0.013767` / `0.062155`** | `0.6081` / `0.7047` / **`0.8554`** |
| `0` other minor calls (`8,279,915`, `0.0104`) | `0.010303` / `0.058066` | `0.010277` / `0.057197` | **`0.010232` / `0.055846`** | `—` |
| `1` other minor call (`131,703`, `0.3433`) | `0.330606` / `1.397891` | `0.331375` / `1.425060` | **`0.217223` / `0.621543`** | `—` |
| `>= 2` other minor calls (`39,031`, `0.4071`) | `0.392370` / `1.666891` | `0.238875` / `0.748578` | **`0.211359` / `0.601781`** | `—` |

The stratified breakdown isolates the recognition mismatch directly: `77.1%` (`131,703 / 170,734`) of all carrier-cluster masked calls occur when exactly one other rare allele is observed, where the true minor-allele rate rises twenty-fold to `0.3433` while binary pair matching cannot fire. Preserving that single-allele partial evidence under the two-copy mixture cuts Brier error by `34.4%` and log-loss by `56.4%` in the one-minor stratum, and still improves over `BinaryPair` when two or more other minor alleles are observed (`Brier 0.2114` vs. `0.2389`, `-11.5%`).

### Short-LD windows (`3,660` windows, `79,927,999` masked calls)

| Stratum (`n` masked calls) | `RefFreq` Brier / LL | `ShortLD_1Copy` (`>=6`) | `ShortLD_1Copy_NoFloor` (`>=1`) | `ShortLD_2Copy` (`>=1`) |
|---|---:|---:|---:|---:|
| All (`79,927,999`) | `0.145395` / `0.451792` | `0.135580` / `0.425456` | `0.135295` / `0.424713` | **`0.135029` / `0.424028`** |
| Sparse `1–5` remaining (`5,562,858`) | `0.145272` / `0.451503` | `0.145272` / `0.451503` | `0.141151` / `0.440726` | **`0.140984` / `0.440204`** |
| Standard `>= 6` remaining (`74,189,385`) | `0.145406` / `0.451818` | `0.134831` / `0.423443` | `0.134831` / `0.423443` | **`0.134558` / `0.422747`** |

Dropping the hard six-marker abstention floor recovers `2.84%` Brier reduction across `5.56 million` sparse observations, and modeling two chromosome copies adds a further improvement at both sparse (`-2.95%` vs. `RefFreq`) and standard (`0.134558` vs. `0.134831`) coverage.

## Module 3: Pure ancient regional separation (`12` held-out contrasts)

Models were trained strictly on `catalog` and evaluated on held-out `fit` family representatives across `12` pre-registered `owning_panel` pairs (per-pair breakdowns appear in [recognition.json](recognition.json)). Mean per-chromosome AUC avoids genome-wide saturation on continental pairs:

| Layer & model | Mean GW AUC | Mean LOCO-res AUC | Mean per-chr AUC | Head-to-head per-chr wins (`k/12`) |
|---|---:|---:|---:|---|
| `AllRare_SingleSNP` (`65,451` TVs) | `0.9360` | `0.6002` | **`0.8172`** | `12/12` vs. `AtlasRare_SingleSNP` (`+0.0956`) |
| `MatchedRare_Mean` (`8,425` TVs, `5` draws) | `0.8959` | `0.5689` | `0.7261` | `4/12` vs. `AtlasRare_SingleSNP` (`+0.0046`) |
| `AtlasRare_SingleSNP` (`8,425` TVs) | `0.9028` | `0.5786` | `0.7216` | `8/12` vs. `MatchedRare_Mean` (`-0.0046`) |
| `RP_Cluster_CopyAware` (`3,131` clusters) | `0.8866` | `0.5800` | `0.7144` | `12/12` vs. `RP_Binary_LLR` (`+0.0897`); `4/12` vs. `AtlasRare` |
| `RP_Binary_LLR` (`7,578` pairs) | `0.8228` | `0.5191` | `0.6248` | — |
| `CommonTV_SingleSNP` (`3,660` windows) | `0.9190` | `0.6095` | **`0.8618`** | `12/12` vs. `ShortLD_2Copy` (`+0.0305`) |
| `ShortLD_2Copy` (`MIN_OBS = 1`) | `0.9103` | `0.6035` | `0.8314` | `11/12` vs. `ShortLD_1Copy` (`+0.0142`); `8/12` vs. `1Copy_NoFloor` |
| `ShortLD_1Copy_NoFloor` (`MIN_OBS = 1`) | `0.9138` | `0.6064` | `0.8309` | — |
| `ShortLD_1Copy` (`MIN_OBS = 6`) | `0.9003` | `0.5942` | `0.8172` | — |
| `LC_SingleSNP` (constituent markers) | `0.9133` | `0.5973` | **`0.8177`** | `12/12` vs. `LC_HMM_2Copy` (`+0.0500`) |
| `LC_HMM_2Copy` (`935` combinations) | `0.9082` | `0.5995` | `0.7677` | `11/12` vs. `LC_Binary` (`+0.1421`); `12/12` vs. `LC_Product`; `10/12` vs. `LC_Additive_2Copy` (`+0.0039`) |
| `LC_Additive_2Copy` | `0.9012` | `0.5918` | `0.7637` | — |
| `LC_Additive_1Copy` | `0.8881` | `0.5848` | `0.7563` | — |
| `LC_Product` | `0.7520` | `0.5249` | `0.6477` | — |
| `LC_Binary` | `0.8004` | `0.5203` | `0.6256` | — |

On the `local_combination` layer, `LC_HMM_2Copy` closed `74%` of the per-chromosome AUC gap between `LC_Binary` (`0.6256`) and `LC_SingleSNP` (`0.8177`), and edged past `LC_Additive_2Copy` on `10/12` contrasts (`+0.0039`), while `K <= 4` global templates still trailed `LC_SingleSNP` on `12/12` contrasts.

## Module 4: Cold genome-wide `4 Mb` heterozygous 1-copy tract rediscovery

Across `676` non-overlapping autosomal `4 Mb` bins (`653` containing `>= 1` rare cluster; `393` containing `>= 1` `local_combination`), each contrast evaluated `200` real-genotype heterozygous 1-copy trials (`1,200` pseudohaploid plus `200` diploid `EastAsia_in_NWEurope` trials). Table values report `median rank (Top-10 / 200)` across all `200` trials (lower rank is better; random expectation `338.5`):

| Contrast (`n = 200` each) | `CommonTV` Naive → Copy | `ShortLD` `1C` → `2C` | `RP` Bin → Single → Cluster | `MatchedRare` (`5`-draw) | `AllRare` | `Common +` RPSingle / RPCl / Match / AllRare |
|---|---|---|---|---|---|---|
| `EastAsia_in_NWEurope` | `65.5 (58)` → `50.5 (60)` | `125.5 (37)` → `118.5 (32)` | `323.8 (1)` → `282.5 (14)` → `285.0 (14)` | `290.4 (19.4)` | `153.0 (45)` | `40.5 (62)` / `40.5 (60)` / `42.2 (64.0)` / **`28.0 (73)`** |
| `Americas_in_NWEurope` | `43.5 (63)` → `27.0 (68)` | `70.0 (37)` → `77.0 (39)` | `345.5 (3)` → `322.5 (10)` → `326.5 (11)` | `284.1 (10.8)` | `233.5 (37)` | `25.5 (68)` / `26.0 (69)` / `24.0 (69.8)` / **`19.0 (75)`** |
| `OceaniaPacific_in_NWEurope` | `47.5 (62)` → `23.5 (76)` | `96.5 (40)` → `105.5 (41)` | `352.5 (14)` → `301.5 (22)` → `313.5 (20)` | `279.6 (20.2)` | `183.5 (47)` | `20.5 (82)` / `21.0 (81)` / `21.5 (80.0)` / **`14.0 (94)`** |
| `SiberiaFarEast_in_NWEurope` | `131.0 (38)` → `133.0 (41)` | `203.5 (18)` → `196.0 (18)` | `324.5 (8)` → `298.5 (14)` → `294.5 (15)` | `291.6 (15.4)` | `282.0 (26)` | `128.0 (40)` / `126.5 (41)` / `129.1 (41.6)` / **`118.5 (43)`** |
| `PonticVolgaSteppe_in_CENeolithic` | `157.5 (28)` → `131.0 (33)` | `188.0 (24)` → `176.0 (20)` | `333.8 (5)` → `348.2 (6)` → `362.5 (7)` | `324.2 (8.2)` | `323.5 (12)` | `123.5 (35)` / `122.5 (34)` / `127.5 (33.4)` / **`122.0 (36)`** |
| `EastAsiaPlains_in_EastAsiaTibetSW` | `289.0 (2)` → `306.0 (2)` | `319.0 (0)` → `312.5 (2)` | `329.0 (4)` → `329.8 (4)` → `342.5 (4)` | `355.9 (3.6)` | `361.5 (6)` | `297.5 (4)` / `293.5 (2)` / `294.7 (2.2)` / `299.5 (4)` |
| `DIPLOID EastAsia_in_NWEurope` | `48.5 (52)` → `22.5 (75)` | `217.0 (24)` → `128.0 (27)` | `329.8 (12)` → `277.0 (19)` → `283.5 (13)` | `310.4 (23.0)` | `133.0 (52)` | `20.0 (80)` / `22.5 (77)` / `21.6 (80.4)` / **`16.0 (89)`** |

On trials whose target bin contained `>= 1` `local_combination` (`108–121` trials per contrast), `LC_HMM_2Copy` improved consistently over `LC_Binary` on `6/6` pseudohaploid contrasts and diploid (e.g., `Americas`: median `58` vs. `156`, `p = 7.5 × 10⁻⁶`; `EastAsia`: `91` vs. `344`, `p = 5.6 × 10⁻⁴`; `PonticVolgaSteppe`: `99` vs. `313`, `p = 8.2 × 10⁻⁴`; diploid `EastAsia`: `117` vs. `344`, `p = 0.011`), tracked `LC_Additive_2Copy` closely (`p = 0.20–0.82`), and trailed `LC_SingleSNP_CopyAware` on all seven runs (`p = 3.2 × 10⁻⁶` to `0.38`).

Key paired Wilcoxon results across the `4` cross-continental pseudohaploid contrasts plus diploid `EastAsia`:
- **Copy-aware heterozygous single-SNP math alone** cut `CommonTV` median rank sharply (`43.5 → 27.0`, `65.5 → 50.5`, `47.5 → 23.5`, diploid `48.5 → 22.5`).
- **Adding rare markers to `CommonTV`** improved rank reliably (`CommonTV_Plus_RPCluster` vs. `CommonTV_CopyAware`: `p = 8.7 × 10⁻⁶` to `0.018` across `4/6` pseudohaploid + diploid `p = 0.0023`), while `CommonTV_Plus_RPCluster` and `CommonTV_Plus_RPSingle` stayed within `0–1` median rank of `CommonTV_Plus_MatchedRare_Mean` (`p = 0.11–0.98`).
- **Opening all `65,451` rare transversions (`CommonTV_Plus_AllRare`)** outperformed `CommonTV_Plus_RPCluster` on all `4` cross-continental contrasts (`p = 2.5 × 10⁻⁶` to `0.008`) and diploid (`p = 1.7 × 10⁻⁴`).

### Why within-class column/window shuffling scores higher in population classification AUC

In Modules 3 and 4, independently permuting markers within each cluster (`RP_Cluster_Shuffled`) or windows within each combination (`LC_HMM_Shuffled`) across test individuals inside each cohort yielded higher AUC and lower mean cold ranks than unshuffled test genomes (Module 3 mean `gw_auc`: `0.9390` vs. `0.8866` for `RP_Cluster`, `0.9645` vs. `0.9082` for `LC_HMM`; Module 4 diploid `EastAsia`: mean rank `275.4` vs. `307.2`, `p = 7.7 × 10⁻⁴`). This reflects a variance-reduction artifact of breaking positive LD inside a test cohort: real linked rare alleles cluster in a subset of carriers (high between-individual score variance, with sub-additive cluster log-likelihoods once one rare allele has fired), whereas shuffling those alleles across individuals distributes cohort-specific minor alleles evenly across the cohort, lowering within-class variance and raising population-level AUC. By contrast, unsupervised masked allele prediction (Module 2) has no such variance artifact, because breaking within-cluster LD directly degrades allele prediction from `AUC 0.8149` back to `0.6144`.

## Interpretation and boundaries

Taken together, the four modules draw a clean boundary between two uses of the local pattern graph:

- **Unsupervised local allele prediction and partial-evidence pattern scoring:** Replacing hard binary conjunctions and six-marker abstention floors with two-copy probabilistic recognition (`pattern_atlas.models.recognition`) extracts substantial real information already stored in `atlas-catalog` (`-15.7%` rare Brier, `-56.4%` log-loss on one-minor partial hits, `-2.95%` sparse `short_ld` Brier, `+0.09` to `+0.14` regional AUC recovery over `RP_Binary` and `LC_Binary`).
- **Supervised regional classification and cold `4 Mb` diaspora/introgression screening:** Even with copy-aware probabilistic recognition, `atlas-catalog`'s `8,425` clustered rare markers do not outperform `8,425` MAF- and coverage-matched unclustered rare markers, and `K <= 4` global `short_ld` templates plus `local_combination` chains remain behind copy-aware single-SNP likelihoods over the full common plus `< 3%` rare transversion grid (`CommonTV_CopyAware + AllRare_CopyAware`). Improving supervised regional screening further requires either scoring the full `< 3%` rare tier directly or moving to richer local haplotype representations beyond `K <= 4` global templates.

## Verification and reproduction

Two independent runs on the pinned Linux compute environment (Python `3.13.18`, NumPy `2.5.5`, Discovery `0.4.1`/`0.8.5`/`0.2.5`, `OPENBLAS_NUM_THREADS=1`) with `--workers 4` (`489.0 s`) and `--workers 3` (`614.1 s`) produced byte-identical JSON reports (`cmp` exit `0`, `169,154` bytes, SHA-256 `4454f8dac0feb37b70c7244ba04e54ed545c78f91f350065372f080910c0c203`).

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
nice -n 15 python3 -B -W error -m audits.recognition \
  --store work/archives/atlas-catalog/store \
  --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/recognition-primary.json --workers 4
nice -n 15 python3 -B -W error -m audits.recognition \
  --store work/archives/atlas-catalog/store \
  --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/recognition-repeat.json --workers 3
cmp work/recognition-primary.json work/recognition-repeat.json
cmp audits/recognition.json work/recognition-primary.json
```
