# Combined Pattern Densification and Family Integration for Sparse Ancient Recognition

Pattern densification and copy-gated family integration act as genuinely complementary instruments for recognizing branched autosomal families in sparse ancient genomes, and combining them yields higher branch accuracy than either approach alone when individual coverage drops low. Even when every original defining marker of a family is missing, densified transversions and damage-calibrated transitions recover branch identity reliably from directly measured individual DNA alone, with most of the gain supplied by the added transitions. Adding verified first-degree relatives through an exact Mendelian mixture improves recognition strongly at very sparse coverage while unrelated regional comparators degrade accuracy, whereas adding relatives when an individual already has dense direct observations introduces noise and increases false positives. Flanking opposite-copy gating consistently outperforms ungated kin updates and naive family unions, reinforcing that measured individual calls, copy-gated kin-assisted posteriors, and component-deduplicated family profiles should remain distinct layers in the Atlas.

[Pre-registered design](INTEGRATED_RECOGNITION_DESIGN.md) · [Compact summary](integrated_recognition.json) · [Slice & method table](integrated_recognition_summary.tsv) · [Per-locus table](integrated_recognition_loci.tsv) · [Runner](integrated_recognition.py) · [Standalone verifier](verify_integrated_recognition.py)

---

## 1. Scope, leakage isolation, and controls (`0` reserve spent)

This benchmark executes [INTEGRATED_RECOGNITION_DESIGN.md](INTEGRATED_RECOGNITION_DESIGN.md) (`SHA-256` `c73e9640...`) across all `partial`-UDG (`udg == "partial"`, `tv_only_guard == "0"`) non-reserve Akbari individuals in reconciled Stage C first-degree families ([AKBARI_KIN_PHASING.md](AKBARI_KIN_PHASING.md); `first_degree_pairs.tsv.gz` `c95208f0...`):

* **Strict component isolation (`0` reserve spent):** Marker-probability models `(p_a, p_b, p_n)` are fitted strictly on `1,323` `Role 0` `partial`-UDG test representatives, and scalar LD-calibration temperatures (`tau`) plus Experiment 3C `<= 5%` FPR decision thresholds are fitted strictly on `1,353` `Role 1` test representatives, both strictly disjoint from all `223` evaluated kin components (`887` evaluated individuals with verified `PO`/`FS` relatives, including `129` naturally `< 2x` captures, plus `30` `partial`-UDG multi-child parents). Unrelated negative-control comparators draw strictly from disjoint `Role 2` test representatives matched by region.
* **Loci tested and flanking copy-gating:** Thirty-three (`33`) Stage D densified loci met the pre-registered minimum carrier counts across both training (`>= 5` A, `>= 5` B, `>= 10` Neither) and calibration (`>= 3` A, `>= 3` B) splits. Flanking `±1.5 cM` transversion checks strictly outside each locus span (`flank_opposite_copy_check`) gated out `7,499 / 17,698` (`42.4%`) full-sibling pairs (`10,199` compatible) and `2,712 / 11,426` (`23.7%`) parent-offspring checks (`8,714` compatible).
* **Worker-count determinism:** All `4 / 4` synthetic and architecture tests in [test_integrated_recognition.py](../tests/test_integrated_recognition.py) and [test_architecture.py](../tests/test_architecture.py) passed before scoring. The `12`-worker run (`27.39 s`, `OPENBLAS_NUM_THREADS=1`) reproduced serial in-process scoring byte-for-byte on `chr21` (`e2f82c01...`) and `chr22` (`d272d550...`).

---

## 2. Experiment 3A/3B — Sparse branch recognition across `5` coverage slices (`223` kin components)

Ground-truth branch labels (`A`, `B`, `Neither`) are defined strictly from complete directly measured original defining markers. Each method is scored under component-equalized weighting (`1,000` component-clustered bootstraps) across `100%`, `25%`, `10%`, and `5%` downsampled focal marker retention—plus naturally low-coverage `< 2x` captures (`71` components)—comparing original defining markers (`orig`), `0%`-defining-marker densified markers (`dens_tv`, `dens_all`), and additive combined markers (`comb = orig + dens_all`) with and without copy-gated kin assistance:

| Coverage slice · Method | Comp-eq Brier | Comp-eq log-loss | `AUC(A vs B)` | Macro OvR AUC | Recall at `<= 5%` FPR | `P >= 0.80` opp-branch err | `P >= 0.80` non-carrier FPR |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`100%` (`0` defining masked)** · `dens_tv_measured` | `0.0890` | `0.1925` | `0.8997` | `0.8370` | `42.0%` | `0.000%` | `0.011%` |
| **`100%` (`0` defining masked)** · `dens_all_measured` | **`0.0762`** | **`0.1484`** | **`0.9600`** | **`0.9338`** | **`61.7%`** | **`0.000%`** | **`0.045%`** |
| `100%` (`0` defining masked) · `dens_all_kin_gated` | `0.0843` | `0.1601` | `0.9606` | `0.9334` | `60.6%` | `0.000%` | `0.798%` |
| `100%` · `family_union_max` (naive union) | `0.0931` | `0.1788` | `0.9578` | `0.9126` | `51.9%` | `0.000%` | `0.617%` |
| **Natural `< 2x` (`0` defining)** · `dens_all_measured` | **`0.0615`** | **`0.1227`** | **`0.9731`** | **`0.9413`** | **`68.2%`** | **`0.000%`** | **`0.231%`** |
| Natural `< 2x` (`0` defining) · `dens_all_kin_gated` | `0.0638` | `0.1259` | `0.9773` | `0.9325` | `68.2%` | `0.000%` | `0.577%` |
| **`25%` sparse** · `orig_measured` | `0.0811` | `0.1617` | `0.9143` | `0.9088` | `52.5%` | `0.000%` | `0.006%` |
| `25%` sparse · `comb_measured` (`orig + dens`) | `0.0844` | `0.1647` | `0.9539` | `0.9310` | `63.5%` | `0.000%` | `0.000%` |
| **`25%` sparse · `comb_kin_gated` (both)** | `0.0826` | **`0.1597`** | **`0.9599`** | **`0.9338`** | **`63.7%`** | `0.106%` | `0.328%` |
| **`10%` sparse** · `orig_measured` | `0.0909` | `0.1991` | `0.8234` | `0.8041` | `30.0%` | `0.000%` | `0.000%` |
| `10%` sparse · `orig_kin_gated` | `0.0913` | `0.1904` | `0.8933` | `0.8612` | `43.1%` | `0.106%` | `0.322%` |
| `10%` sparse · `dens_all_measured` (`0` defining) | `0.0936` | `0.2095` | `0.8401` | `0.7759` | `28.6%` | `0.000%` | `0.000%` |
| `10%` sparse · `dens_all_kin_gated` (`0` defining) | `0.0909` | `0.1972` | `0.9075` | `0.8444` | `41.7%` | `0.000%` | `0.175%` |
| `10%` sparse · `comb_measured` (`orig + dens`) | `0.0908` | `0.1957` | `0.8813` | `0.8399` | `37.5%` | `0.000%` | `0.000%` |
| **`10%` sparse · `comb_kin_gated` (both)** | **`0.0884`** | **`0.1838`** | **`0.9322`** | **`0.8851`** | **`48.7%`** | **`0.000%`** | **`0.209%`** |
| `10%` sparse · `dens_all_unrel_ctrl` (unrelated null) | `0.0985` | `0.2237` | `0.7710` | `0.7114` | `14.1%` | `0.000%` | `0.006%` |
| **`5%` ultra-sparse** · `orig_measured` | `0.0947` | `0.2152` | `0.7660` | `0.7408` | `19.9%` | `0.000%` | `0.000%` |
| `5%` ultra-sparse · `orig_kin_gated` | `0.0947` | `0.2042` | `0.8727` | `0.8242` | `37.2%` | `0.106%` | `0.277%` |
| `5%` ultra-sparse · `dens_all_measured` (`0` defining) | `0.0953` | `0.2188` | `0.7786` | `0.7245` | `16.7%` | `0.000%` | `0.000%` |
| `5%` ultra-sparse · `dens_all_kin_gated` (`0` defining) | `0.0927` | `0.2044` | `0.8872` | `0.8213` | `36.0%` | `0.000%` | `0.153%` |
| `5%` ultra-sparse · `comb_measured` (`orig + dens`) | `0.0943` | `0.2126` | `0.8078` | `0.7665` | `22.2%` | `0.000%` | `0.000%` |
| **`5%` ultra-sparse · `comb_kin_gated` (both)** | **`0.0912`** | **`0.1967`** | **`0.9045`** | **`0.8500`** | **`40.7%`** | **`0.000%`** | **`0.204%`** |
| `5%` ultra-sparse · `dens_all_unrel_ctrl` (unrelated null) | `0.1006` | `0.2330` | `0.7179` | `0.6714` | `10.4%` | `0.000%` | `0.017%` |

### Four operational rules supported by the component-clustered contrasts

1. **Densification rescues completely missing defining markers (`0` original markers visible), driven primarily by `partial`-UDG transitions:** At `100%` native coverage (`887` kin individuals) and on naturally low-coverage `< 2x` captures (`129` individuals), `dens_all_measured` achieves `AUC(A vs B) = 0.960–0.973` and `61.7%–68.2%` recall at `<= 5%` FPR with `0.000%` opposite-branch errors—gaining `+19.6` (`100%`) to `+36.4` (`< 2x`) percentage points of recall over `dens_tv_measured` (`42.0%` and `31.8%`).
2. **Densification and copy-gated kin assistance combine additively at sparse (`5%–10%`) coverage:** At `5%` marker retention, `comb_kin_gated` more than doubles `<= 5%` FPR recall over `orig_measured` (`40.7%` vs. `19.9%`; `AUC(A vs B)` `0.9045` vs. `0.7660`) and beats every individual ingredient in paired component-clustered bootstraps:
   * vs. `orig_measured`: Brier **`-3.68%`** (`p = 0.009`), log-loss **`-8.59%`** (`p = 0.001`, `148 / 223` comps);
   * vs. `comb_measured` (incremental kin gain): Brier **`-3.31%`** (`p = 0.017`), log-loss **`-7.47%`** (`p = 0.001`, `147 / 223`);
   * vs. `orig_kin_gated` (incremental densification gain): Brier **`-3.64%`** (`p = 0.001`, `148 / 223`), log-loss **`-3.67%`** (`p = 0.001`, `142 / 223`).
   Even with `0%` defining markers visible (`dens_all_kin_gated`), combining densification + copy-gated kin beats `dens_all_measured` (`-2.80%` Brier, `-6.60%` log-loss, `p = 0.001`), beats `dens_all_unrel_ctrl` (`-7.90%` Brier, `-12.28%` log-loss, `p = 0.001`, `171 / 223` comps), and beats `orig_measured` (`-2.16%` Brier, `p = 0.019`; `-5.05%` log-loss, `p = 0.001`). Unrelated comparators (`dens_all_unrel_ctrl`) worsen Brier by `+4.73%` to `+5.54%` (`p = 1.0`) at every sparse slice.
3. **Clear activation boundary — do not apply kin assistance when focal direct coverage is already dense:** At `100%` native and `< 2x` slices where the focal individual still carries `~30–40` directly observed densified markers, adding relatives *increases* Brier error (`+10.7%` to `+24.6%` at `100%`; `+3.8%` to `+30.6%` at `< 2x`) and elevates non-carrier FPR (`0.045% → 0.798%`), mirroring `KIN_REPAIR` Module C2a's saturation boundary on `deep31`. Kin assistance should activate selectively when focal marker count at the locus is sparse (`<= ~10` observed markers or missing defining markers).
4. **Copy-gating beats ungated kin and naive family union at every slice:** Flanking opposite-copy gating lowers Brier relative to ungated kin across all five slices (`100%`: `-4.23%`, `p = 0.001`; `< 2x`: `-7.85%`, `p = 0.007`; `25%`: `-1.51%`, `p = 0.043`; `10%`: `-0.97%`; `5%`: `-1.16%`, `p = 0.027`), halves non-carrier FPR at `5%–10%` (`0.32% → 0.15%`), and holds opposite-branch error at `0.000%`. Naive `family_union_max` produces the worst Brier score at every slice (`0.0931–0.1044`) and `3×–13×` higher non-carrier FPR (`0.54%–0.62%`).

---

## 3. Experiment 3C — Multi-chromosome parental recovery under sparse children (`8` parents, `6` components)

Across the `30` `partial`-UDG multi-child parents, `8` parents across `6` independent components carried complete original defining matches at `>= 2` of the `33` tested loci on distinct chromosomes. Scoring their children with Role-1-calibrated `<= 5%` FPR per-child thresholds against matched same-region unrelated $k$-groups (`Null 2`) quantifies both the recovery gain and the union FPR inflation boundary:

| Child coverage | Single child · `orig` (`>= 2` chroms) | Sibship union · `orig` (`>= 2`) | Single child · `dens` (`>= 2`) | **Sibship union · `dens` (`>= 2`)** | **Sibship union · `comb` (`>= 2`)** | Unrelated $k$-group · `dens` / `comb` (`>= 2`) | Mean carried chroms recovered (`union orig` / `dens` / `unrel`) | Union non-carrier FPR (`sib` vs. `unrel` `dens`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`100%`** | `52.1%` | `75.0%` | `50.0%` | `66.7%` | **`75.0%`** | `25.0%` / `25.0%` | `64.6%` / `56.9%` / `16.7%` | `20.5%` vs. `27.6%` |
| **`25%`** | `10.4%` | `25.0%` | `8.3%` | **`41.7%`** | **`41.7%`** | `25.0%` / `16.7%` | `36.1%` / `48.6%` / `20.8%` | `19.2%` vs. `20.3%` |
| **`10%`** | **`8.3%`** | `33.3%` | `33.3%` | **`50.0%`** | **`50.0%`** | **`0.0%`** / `8.3%` | `25.7%` / **`47.9%`** / `16.0%` | `21.9%` vs. `18.1%` |

Sample size is modest (`6` components), yet the `10%` sparse-child contrast aligns closely with Experiment 3A/3B: combining densification and sibship integration lifts `>= 2`-chromosome parental recovery from `8.3%` (single child, original markers) to `50.0%` (`33.3%` for either lens alone; `0.0%–8.3%` in unrelated $k$-groups) and raises the mean share of parental branch-bearing chromosomes recovered from `25.7%` to `47.9%` (`16.0%` unrelated). At the same time, taking an unweighted union across `K` children at a `5%` per-child FPR naturally raises per-locus family-union non-carrier FPR to `19%–22%` (matching the `18%–28%` unrelated $k$-group rate), showing why integrated family profiles must remain labeled as component-level observations with per-member provenance rather than uncalibrated individual carrier calls.

---

## 4. Verification and reproduction

Run the standalone standard-library verifier and unit tests from the repository root:

```sh
python3 -BS -W error audits/verify_integrated_recognition.py --archive work/archives/integrated-recognition
PYTHONPATH=.:tests:/media/projectspace/genetic-network-discovery python3 -B -W error -m unittest test_integrated_recognition test_architecture -v
```
