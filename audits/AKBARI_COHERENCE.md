# Autosomal Pattern-Coherence Forensics on the Akbari Captures

Across shared transversions, the newly integrated Akbari capture profiles show slightly higher local haplotype prediction lift and slightly lower high-confidence mismatch rates than clean held-out Atlas genomes. Spiked synthetic controls show that this autosomal screen reliably catches a few percent of random base error, while missing almost all individual cases of moderate or even quarter-fraction cross-individual contamination at the strict alert cutoff. Most of the few Akbari profiles that clear the strict alert threshold actually show elevated rather than degraded rare-cluster prediction lift, concentrating in early medieval southwestern genomes with North and West African maternal lineages whose ancestral haplotypes sit in the tails of a West Eurasian background regression. A passing coherence result therefore weighs against elevated transversion base error but supplies little evidence against individual contamination, so downstream studies still rely on read-level and sex-chromosome contamination checks alongside the small sensitivity list flagged here.

[Pre-registered design](AKBARI_COHERENCE_DESIGN.md) · [Compact summary](akbari_coherence.json) · [Flagged profiles](akbari_coherence_flags.tsv) · [Runner](akbari_coherence.py) · [Standalone verifier](verify_akbari_coherence.py)

---

## 1. Scope, frozen calibration, and determinism

All models and regressions were fitted strictly on the frozen 45-panel Atlas (`atlas-catalog` manifest `91f503e7...`, `8,273` `catalog` profiles for model fitting, `2,069` `reference` profiles for 10-component shared-TV PCA, and `2,566` clean `fit` profiles for covariate residualization) and projected read-only onto all `9,371` integrated Akbari profiles (`genetic-networks` `d20b8508...`, `people.tsv` `f6a1a682...`, mapped via [partition.tsv](../work/archives/akbari-branches/partition.tsv)). Zero parameters were fitted on Akbari and zero reserve hypotheses were spent.

Across all `22` autosomes, the shared `139,195`-transversion map covered **`1,227`** frozen `rare_pair` clusters (`3,152` shared markers), **`3,649`** frozen `short_ld` windows (`62,712` shared markers), and **`3,591`** windows eligible for the strictly three-distinct-template profile LLR (`m_shared >= 4`, `n_states >= 4`). All `6 / 6` planted-truth synthetic and architecture tests in [test_coherence.py](../tests/test_coherence.py) and [test_architecture.py](../tests/test_architecture.py) passed before empirical scoring. The 12-worker run (`58.46 s`, `OPENBLAS_NUM_THREADS=1`) matched serial in-process scoring byte-for-byte on `chr21` (`03425251...`) and `chr22` (`0f1581fe...`).

---

## 2. Empirical spike-in calibration and Atlas internal controls

Constructing `150` synthetic positive controls directly from clean Atlas `fit` draws on the exact same shared transversions establishes empirical detection sensitivity under real ancient sparsity:

| Cohort / synthetic control (`n`) | `rare_lift` median | `sld_lift` median | `sld_hi_err` median | `rare_excess` median Atlas Z (`AUC`) | `sld_hi_err` median Atlas Z (`AUC`) | `tri_pos` median Atlas Z (`AUC`) | `max_prim >= 4.0` (`k/n`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Clean Atlas `fit` (`2,566`) | `0.0174` | `0.0267` | `0.0559` | `0.00` (`—`) | `0.00` (`—`) | `0.00` (`—`) | `47 / 2,566` (`1.8%`) |
| Atlas `fit` `provisional_pass` (`183`) | — | — | — | `+0.23` | `+0.59` | `+0.62` | `10 / 183` (`5.5%`) |
| Spike-in `contam_10pct` (`50`) | `0.0107` | `0.0215` | `0.0561` | `+0.33` (`0.583`) | `+0.35` (`0.621`) | `+0.27` (`0.593`) | `1 / 50` (`2.0%`) |
| Spike-in `contam_25pct` (`50`) | `0.0107` | `0.0162` | `0.0592` | `+0.73` (`0.648`) | `+1.08` (`0.786`) | `+0.95` (`0.747`) | `3 / 50` (`6.0%`) |
| Spike-in `error_3pct` (`50`) | **`-0.0022`** | `0.0176` | **`0.0813`** | **`+8.18`** (`0.973`) | **`+7.41`** (`0.996`) | `+0.86` (`0.764`) | **`50 / 50` (`100%`)** |
| **All integrated Akbari (`9,371`)** | **`0.0170`** | **`0.0298`** | **`0.0546`** | **`+0.07`** | **`+0.06`** | `+1.32`* | — |

*\*Note on `tri_pos` cross-panel shift:* Akbari's positive median `atlas_z_tri = +1.32` tracks higher within-window call density on `Twist1.44M` (`1240k`: `-0.485`; `Twist1.44M`: `+1.604`; `<2x`: `+0.096`, `2–5x`: `+1.118`, `5–10x`: `+1.716`, `>=10x`: `+1.960`) because per-window positive-part profile LLR scales with the number of calls inside each window, whereas the cross-panel residualizer adjusted for total eligible windows (`log1p(tri_wins)`). Within-Akbari `(assay_group, region)` normalization removes this shift cleanly (`ak_z_tri` median `0.00`, only `3 / 9,371` profiles `>= 4.0`).

Two calibration boundaries follow directly: (1) elevated transversion base error (`3%`) separates with high sensitivity (`50 / 50` clearing `max_prim >= 4.0`, `AUC = 0.996`) and drives `rare_lift` negative (`-0.0022`), whereas (2) individual cross-individual contamination has low single-sample alert power on pseudohaploid transversions (`1 / 50` alerts at `10%`, `3 / 50` alerts at `25%`, even though cohort-level medians shift downward on `rare_lift` and `sld_lift` and `AUC` reaches `0.786` at `25%`). Consequently, **a passing autosomal coherence score cannot be read as evidence that an individual library is free of contamination**; it screens specifically for elevated transversion base-calling error and cohort-wide coherence degradation.

---

## 3. Akbari stratification and interpretation of the `40` alerts

Within Akbari, **`9,285 / 9,371` (`99.08%`)** profiles pass without anomaly, **`40 / 9,371` (`0.43%`)** trigger `qc_alert`, and **`46 / 9,371` (`0.49%`)** trigger `qc_watch`. Across `partition.tsv` roles, only **`9 / 4,909` (`0.18%`)** of test representatives, `13 / 2,023` reserve members, `4 / 1,480` untouched test-group kin, and `14 / 956` excluded captures trigger `qc_alert`.

| Stratum | `n` | `qc_alert` | `qc_watch` | `sld_lift` median | `rare_atlas_z` median | `hi_err_atlas_z` median | `tri_atlas_z` median |
|---|---:|---:|---:|---:|---:|---:|---:|
| Assay: `1240k` | `2,262` | `13` | `9` | `0.0277` | `+0.087` | `-0.129` | `-0.485` |
| Assay: `twist` (`Twist1.44M`) | `7,109` | `27` | `37` | `0.0303` | `+0.067` | `+0.109` | `+1.604` |
| UDG: `USER` | `235` | `3` | `1` | `0.0277` | `+0.088` | `-0.007` | `-0.296` |
| UDG: `USER,partial` | `1,063` | `5` | `4` | `0.0303` | `+0.089` | `+0.233` | `+1.623` |
| UDG: `partial` | `8,017` | `32` | `37` | `0.0298` | `+0.066` | `+0.039` | `+1.263` |
| `tv_only_guard = 1` (untreated library) | `56` | `0` | `4` | `0.0290` | `+0.190` | `+0.358` | `+1.362` |
| Region `SW` | `3,243` | **`31`** | **`26`** | `0.0303` | `+0.089` | `-0.008` | `+1.183` |
| Region `SE` / `E` / `N` / `C` | `6,128` | `9` | `20` | `0.0296` | `+0.066` | `+0.095` | `+1.380` |
| Era `1..1000 CE` | `3,658` | **`31`** | **`36`** | `0.0294` | `+0.129` | `+0.185` | `+1.528` |
| All other eras (`<= 0` or `> 1000 CE`) | `5,713` | `9` | `10` | `0.0301` | `+0.037` | `-0.039` | `+1.072` |

Inspecting the `40` `qc_alert` profiles directly separates genuine error/coherence degradation from divergent ancestral tails:

* **Most alerts reflect unmodeled North/West African ancestry rather than degraded DNA.** Thirty-one of the `40` alerts (`77.5%`) sit in region `SW` (`17 / 40` at `mean_ce = 750 CE`, alongside `16 / 46` `qc_watch` profiles), carrying high-coverage `Twist1.44M` genotypes (e.g., `I45390.TW` at `9.08x`, `I31828.TW` at `7.05x`) and North/West African maternal lineages (`U6a1a1`, `L2b2`, `U5b1b1e`, `H1`). Crucially, their median `rare_lift` is **`0.0270` (`+59%` *above* the Akbari median `0.0170`, reaching `0.0611` in `I31828.TW`)**—opposite the drop seen in error (`-0.0022`) or contamination (`0.0107`) spike-ins. Because the 45-panel Atlas contains only `47` `maghreb_canaries` profiles, North/West African rare haplotypes sit outside the linear West Eurasian `PC1..PC10` adjustment and simultaneously raise both coupled rare-cluster lift and raw residual surprise.
* **True degraded-coherence alerts are rare.** Across all `40` `qc_alert` profiles, only **`1`** profile—`akbari4:I12119.AG` (`role=test`, `1240k`, region `E`, `450 CE`, `4.02x`, `ak_z_rare = +4.23`)—combines a `qc_alert` with sharply depressed `rare_lift` (`0.0062`), and the highest Akbari `sld_hi_err` across all `9,371` profiles (`0.0721`) stays below the median of the `3%` base-error spike-in (`0.0813`). Untreated-library assays (`tv_only_guard = 1`, `56` profiles) show `0 / 56` transversion `qc_alert` calls (`4` `qc_watch`, including `3 / 4` `minus,partial` profiles); their transition deamination risk will be calibrated directly via Mendelian parent-offspring error rates in Stage C.

**Operational decision for Stages B–E:** Keep all `4,909` test representatives in primary analyses to avoid excising divergent North African/Southwestern genomes, while carrying the `9` `test`-role `qc_alert` profiles (and specifically `I12119.AG`) as an explicit sensitivity check.

---

## 4. Verification and reproduction

Run the standalone standard-library verifier from the repository root (`sample_qc.tsv.gz` is archived outside Git under `work/archives/akbari-coherence/`):

```sh
python3 -BS -W error audits/verify_akbari_coherence.py --archive work/archives/akbari-coherence
python3 -B -W error -m unittest tests/test_coherence.py tests/test_architecture.py -v
```
