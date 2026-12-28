# Can a reconstructed multi-contributor pattern find carriers that pairwise search and pooling miss?

Reconstructing a single coherent haplotype pattern from three or more ancient contributors (`k ≥ 3`) passed every pre-registered decision gate across all four regimes of the held-out clique testbed (`150` non-immediate-kin targets across `21` connected groups and `8` cohorts, `59` outside `carpathian_migration`, searched against `64–479` component-disjoint ancient cohort decoys with locus genotypes only). Relative to pairwise search (`max_pair`), the reconstructed-pattern HMM (`pattern_hmm`) raised `5%`-FWER recall from `47.3%` to `75.3%` on natural coverage, from `14.7%` to `50.0%` when contributors covered staggered `6 cM` slices (`complementary`), and more than doubled mean reciprocal rank (`MRR`, `0.224` to `0.473`) under `~15%` low-coverage ancient missingness (`sparse`). Against pairwise pooling without haplotype inference (`mean_pair` and `weighted_pair`), `pattern_hmm` added `+13.3` percentage points of `5%`-FWER recall on contaminated clusters (`mixed_copy`: `53.3%` vs. `40.0%`), `+5.3` points on `complementary` (`50.0%` vs. `44.7%`), `+0.034` to `+0.037` `MRR` on `sparse`, and cut real `8 cM` partial-match false nominations by more than half on natural coverage (`6.0%` vs. `15.3%`).

**Single-pattern reconstruction failed both gates on unsplit diploid stars around a withheld parent (`parent_withheld`, `143` children across `23` groups, `83` with zero prior direct contributor edges).** When a missing parent's regional neighbors split across both of the parent's two chromosome copies (`star_only`, `93` children with contributor edge density `< 0.5`), forcing one consensus pattern discards the minority copy, so `max_pair` outperformed `pattern_hmm` (`MRR` `0.549` vs. `0.454`, difference `−0.095`, 95% interval `−0.170` to `−0.029`). Two physical limits also remained across all methods: `14 cM` (`7/8`) partial matches still crossed the `5%` threshold in `41%–47%` of full-coverage searches, and `~15%` sparse coverage supported shortlist triage (`63.3%` top-5 among `421` median full-coverage decoys) rather than automated `5%`-FWER calling (`8.0%` recall).

## Testbeds and component-disjoint search pools

All `150` `clique_carriers` targets and `143` `parent_withheld` children were nominated strictly from `a836c695` metadata and `merged_45panel/panel.tsv` before any test-locus genotype was read ([DESIGN.md](DESIGN.md), commit `1228b9c`). Zero cases abstained across any track or regime ([coverage.tsv](evidence/coverage.tsv)).

For each of the `11` cohorts touched by either testbed, every connected component containing any testbed target or contributor was excluded from the cohort's outside pool. Three isolated degree-zero individuals per cohort were reserved as splice and intruder fixtures (`u_splice`, `u_half_contrib`, `u_out`), and the remaining outside components were split into equal site-stratified halves (`ref_pool` for reference frequencies and sparse masks, `search_pool` for out-of-sample decoys; [pools.tsv](evidence/pools.tsv)). No connected component crossed between `ref_pool`, `search_pool`, reserve donors and testbed families.

| Track (`16 cM`, `k ≥ 3`, `Registry`-screened) | Targets (`supported`) | Components | Cohorts | Outside Carpathian | Median eligible markers (`rare`) | Median search pool (`same-site` cases) |
|---|---:|---:|---:|---:|---:|---:|
| `clique_carriers` (held-out non-kin clique member) | 150 (`150`) | 21 | 8 | 59 | 867 (`189`) | 421 (`137`) |
| `parent_withheld` (unbiased child, parent hidden) | 143 (`143`) | 23 | 7 | 42 | 871 (`191`) | 421 (`140`) |
| `parent_withheld` (`unlinked` slice: `0` direct edges) | 83 (`83`) | 16 | 6 | 17 | 921 (`210`) | 421 (`82`) |

## Held-out clique carrier search (`clique_carriers`)

Every method scored the identical held-out target `T`, real spliced `8 cM` (`half`) and `14 cM` (`7/8`) partial controls, and full `search_pool` decoys using the frozen frequency model (`mode="integrated"`, `error = 0.005`, `drift = 0.015`, `minor_profiles ≥ 2`, `0.25×` block tempering). Leave-one-component-out `5%` thresholds (`tau_5%`) were computed strictly from no-carrier searches outside the target's connected component; realized empirical `no_carrier_fp` stayed within `4.0%–6.7%` for `pattern_hmm` and `same_site_fp` stayed at `0.7%–2.2%` (`1/137` to `3/137`; [metrics.tsv](evidence/metrics.tsv)).

| Regime (`n = 150`, `21` components) | Method | Top-1 (`k/150`) | Top-5 (`k/150`) | MRR | `rec@5%` (`k/150`) | `same_site` FP | `half` (`8 cM`) FP | `7/8` (`14 cM`) FP |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`observed`** (natural ancient coverage) | `max_pair` | 78.7% (`118`) | 93.3% (`140`) | 0.853 | 47.3% (`71`) | 1.5% (`2/137`) | 13.3% (`20`) | 35.3% (`53`) |
| | `mean_pair` | 90.7% (`136`) | 98.7% (`148`) | 0.939 | 72.0% (`108`) | 2.2% (`3/137`) | 15.3% (`23`) | 54.7% (`82`) |
| | `weighted_pair` | 90.7% (`136`) | 98.7% (`148`) | 0.939 | 71.3% (`107`) | 2.2% (`3/137`) | 15.3% (`23`) | 54.0% (`81`) |
| | `pattern_sum` | 91.3% (`137`) | 97.3% (`146`) | 0.943 | 75.3% (`113`) | 2.2% (`3/137`) | 15.3% (`23`) | 56.7% (`85`) |
| | **`pattern_hmm`** | **92.0% (`138`)** | 97.3% (`146`) | **0.943** | **75.3% (`113`)** | 2.2% (`3/137`) | **6.0% (`9`)** | **47.3% (`71`)** |
| **`complementary`** (staggered `6 cM` contributor slices) | `max_pair` | 44.0% (`66`) | 64.0% (`96`) | 0.540 | 14.7% (`22`) | 2.2% (`3/137`) | 10.0% (`15`) | 14.0% (`21`) |
| | `mean_pair` | 68.0% (`102`) | 83.3% (`125`) | 0.751 | 44.7% (`67`) | 1.5% (`2/137`) | 8.0% (`12`) | 40.7% (`61`) |
| | `weighted_pair` | 68.0% (`102`) | 84.0% (`126`) | 0.752 | 44.7% (`67`) | 1.5% (`2/137`) | 8.0% (`12`) | 38.7% (`58`) |
| | `pattern_sum` | 68.0% (`102`) | 84.0% (`126`) | 0.753 | 46.0% (`69`) | 1.5% (`2/137`) | 9.3% (`14`) | 39.3% (`59`) |
| | **`pattern_hmm`** | **69.3% (`104`)** | 83.3% (`125`) | **0.758** | **50.0% (`75`)** | **0.7% (`1/137`)** | **5.3% (`8`)** | 41.3% (`62`) |
| **`mixed_copy`** (`1` half-truncated + `1` unrelated intruder) | `max_pair` | 68.7% (`103`) | 90.0% (`135`) | 0.781 | 39.3% (`59`) | 1.5% (`2/137`) | 17.3% (`26`) | 34.7% (`52`) |
| | `mean_pair` | 66.0% (`99`) | 82.0% (`123`) | 0.726 | 40.0% (`60`) | 2.2% (`3/137`) | 14.0% (`21`) | 28.0% (`42`) |
| | `weighted_pair` | 71.3% (`107`) | 89.3% (`134`) | 0.785 | 40.0% (`60`) | 0.7% (`1/137`) | 13.3% (`20`) | 30.7% (`46`) |
| | `pattern_sum` | **80.7% (`121`)** | **92.0% (`138`)** | **0.854** | 49.3% (`74`) | 1.5% (`2/137`) | 16.7% (`25`) | 42.7% (`64`) |
| | **`pattern_hmm`** | 76.0% (`114`) | 89.3% (`134`) | 0.817 | **53.3% (`80`)** | 1.5% (`2/137`) | **8.7% (`13`)** | 42.7% (`64`) |
| **`sparse`** (`~15%` ancient masks vs. full-coverage decoys) | `max_pair` | 12.7% (`19`) | 26.7% (`40`) | 0.224 | 2.0% (`3`) | 1.5% (`2/137`) | 0.7% (`1`) | 2.0% (`3`) |
| | `mean_pair` | 29.3% (`44`) | 61.3% (`92`) | 0.436 | 8.0% (`12`) | 1.5% (`2/137`) | 1.3% (`2`) | 6.0% (`9`) |
| | `weighted_pair` | 29.3% (`44`) | 61.3% (`92`) | 0.438 | 8.0% (`12`) | 1.5% (`2/137`) | 1.3% (`2`) | 6.0% (`9`) |
| | `pattern_sum` | 32.7% (`49`) | 61.3% (`92`) | 0.468 | 6.0% (`9`) | 1.5% (`2/137`) | 1.3% (`2`) | 5.3% (`8`) |
| | **`pattern_hmm`** | **32.7% (`49`)** | **63.3% (`95`)** | **0.473** | **8.0% (`12`)** | 1.5% (`2/137`) | 1.3% (`2`) | 7.3% (`11`) |

Paired component-clustered 95% intervals ([comparisons.tsv](evidence/comparisons.tsv), [decisions.tsv](evidence/decisions.tsv)) show how each ingredient contributed across the four regimes:

* **Natural coverage (`observed`):** `pattern_hmm` cleared Gate 1 over `max_pair` on both `MRR` (`+0.090`, 95% CI `+0.031` to `+0.147`; outside Carpathian `+0.091`) and `rec@5%` (`+28.0` pts, CI `+13.0` to `+46.3`; outside `+16.9` pts). Against `mean_pair` and `weighted_pair`, `pattern_hmm` cleared Gate 2 through partial-match control: `8 cM` half-match false nominations dropped by `9.3` percentage points (`6.0%` vs. `15.3%`, CI `+1.8` to `+18.5` vs. `mean_pair`, `+1.7` to `+18.9` vs. `weighted_pair`; outside Carpathian `8.5%` vs. `18.6%`, `−10.2` pts), while matching or exceeding both pooling baselines on `MRR` (`+0.004`) and `rec@5%` (`+3.3` to `+4.0` pts). Outside `carpathian_migration`, `pattern_hmm` trailed `mean_pair` slightly on `rec@5%` (`35/59` vs. `38/59`, `−5.1` pts, CI `−14.3` to `+2.9`), driven mainly by `central_europe_steppe_ba` (`12/16` vs. `13/16`), while halving `half` false nominations (`5/59` vs. `11/59`).
* **Non-overlapping contributor slices (`complementary`):** When no contributor spanned more than `6 cM`, `max_pair` fell to `22/150` (`14.7%`) `rec@5%` (`0.540` `MRR`), while `pattern_hmm` recovered `75/150` (`50.0%`, `+35.3` pts over `max_pair`, CI `+26.5` to `+42.6`; outside Carpathian `30/59` vs. `10/59`). Against both `mean_pair` and `weighted_pair`, `pattern_hmm` cleared Gate 2 via `+5.3` percentage points of `rec@5%` (`75/150` vs. `67/150`, CI `+2.3` to `+7.7` vs. `mean_pair`, `+2.4` to `+7.6` vs. `weighted_pair`; outside Carpathian `30/59` vs. `28/59`, `+3.4` pts; `26` rank wins vs. `7–8` losses) while lowering `half` false nominations (`8/150` vs. `12/150`).
* **Contaminated contributor sets (`mixed_copy`):** Adding one half-truncated contributor and one unrelated same-cohort intruder produced the largest pattern-specific gain over pairwise pooling. `pattern_hmm` cleared both gates with `+14.0` pts `rec@5%` over `max_pair` (CI `+8.4` to `+22.5`) and **`+13.3` pts `rec@5%` over both `mean_pair` (`CI +2.6 to +19.6`) and `weighted_pair` (`CI +4.3 to +22.0`)**, rising to `80/150` (`53.3%`) from `60/150` (`40.0%`) overall and `30/59` (`50.8%`) from `23/59` (`39.0%`) against `weighted_pair` outside `carpathian_migration`. Even without HMM scoring, `pattern_sum` reached `80.7%` top-1 (`121/150`, `MRR` `0.854`, `+0.069` over `weighted_pair`, CI `+0.024` to `+0.115`), isolating the value of reconstructing a joint haploid posterior `W(x_m, p_m)` before the HMM trades `0.037` `MRR` to raise `rec@5%` (`74` to `80`) and cut `half_fp` nearly in half (`25/150` to `13/150`).
* **Low-coverage ancient DNA (`sparse`):** Thinning contributors and `T` to `~15%` coverage (`153` median observed markers) against full-coverage decoys caused `max_pair` to collapse (`19/150` top-1, `0.224` `MRR`, `3/150` `rec@5%`). `pattern_hmm` cleared Gate 1 (`+0.249` `MRR`, CI `+0.197` to `+0.298`; `+6.0` pts `rec@5%`) and cleared Gate 2 over both `mean_pair` (`+0.037` `MRR`, CI `+0.016` to `+0.059`, `59` wins vs. `28` losses) and `weighted_pair` (`+0.034` `MRR`, CI `+0.015` to `+0.057`, `59` wins vs. `30` losses; outside Carpathian `+0.028` to `+0.031`). At this sparsity, however, `5%`-FWER recall remained `12/150` (`8.0%`) across all multi-contributor methods, confining sparse `16 cM` search to shortlist ranking (`63.3%` top-5).

## Where single-pattern search failed: unsplit diploid stars (`parent_withheld`)

In `parent_withheld` (`143` children across `23` components and `7` cohorts, parent `P` removed from contributors and pools), both Gate 1 and Gate 2 failed ([decisions.tsv](evidence/decisions.tsv)).

| `parent_withheld` slice | Targets (`comps`) | `max_pair` top-1 / MRR / `rec@5%` | `mean_pair` top-1 / MRR / `rec@5%` | `weighted_pair` top-1 / MRR / `rec@5%` | `pattern_hmm` top-1 / MRR / `rec@5%` (`half` FP) |
|---|---:|---|---|---|---|
| **All children** | 143 (`23`) | 45.5% (`65`) / 0.543 / 25.9% (`37`) | 41.3% (`59`) / 0.492 / 23.8% (`34`) | 41.3% (`59`) / 0.489 / 24.5% (`35`) | 39.9% (`57`) / 0.475 / 23.1% (`33`, `3.5%`) |
| `unlinked` (`0` prior edges to child) | 83 (`16`) | 33.7% (`28`) / 0.430 / 20.5% (`17`) | 28.9% (`24`) / 0.392 / 16.9% (`14`) | 28.9% (`24`) / 0.383 / 19.3% (`16`) | 27.7% (`23`) / 0.373 / 16.9% (`14`, `3.6%`) |
| `linked` (`≥ 1` prior edge) | 60 (`16`) | 61.7% (`37`) / 0.700 / 33.3% (`20`) | 58.3% (`35`) / 0.630 / 33.3% (`20`) | 58.3% (`35`) / 0.636 / 31.7% (`19`) | 56.7% (`34`) / 0.616 / 31.7% (`19`, `3.3%`) |
| **`clique_core`** (contrib density `≥ 0.5`) | 50 (`13`) | 46.0% (`23`) / 0.533 / 22.0% (`11`) | 46.0% (`23`) / 0.530 / 34.0% (`17`) | 46.0% (`23`) / 0.526 / 34.0% (`17`) | 46.0% (`23`) / 0.514 / 24.0% (`12`, `0.0%`) |
| **`star_only`** (contrib density `< 0.5`) | 93 (`15`) | **45.2% (`42`) / 0.549 / 28.0% (`26`)** | 38.7% (`36`) / 0.471 / 18.3% (`17`) | 38.7% (`36`) / 0.469 / 19.4% (`18`) | 36.6% (`34`) / 0.454 / 22.6% (`21`, `5.4%`) |

The pre-registered `clique_core` vs. `star_only` split isolates the mechanism. Across `parent_withheld`, median edge density among the withheld parent's contributors was `0.33` (only `9/143` formed full cliques), because a diploid parent carries two distinct chromosome copies (`X` and `Y`) and unrelated regional neighbors attach to either copy. On `clique_core` (`50` children where contributors mostly share one copy), all methods tied on top-1 (`23/50`, `46.0%` — near the `50%` Mendelian transmission ceiling for a single parental copy), multi-contributor pooling beat `max_pair` on `rec@5%` (`17/50` vs. `11/50`), and `pattern_hmm` recorded `0/50` `half` false nominations. On `star_only` (`93` children where contributors split across both copies of the parent), **`max_pair` beat every single-consensus method (`MRR` `0.549` vs. `0.454` for `pattern_hmm`, CI `−0.170` to `−0.029`, and `0.471` for `mean_pair`)**, because `max_pair` retains a direct pairwise path to whichever single contributor sat on the child's inherited copy (`X` or `Y`), whereas any single-pattern reconstruction discards the minority copy. Note also that `max_pair` showed elevated leave-one-component-out `no_carrier_fp` on `star_only` (`15/93`, `16.1%`, reflecting heterogeneous contributor-set sizes `k = 3..10`), compared with `7/93` (`7.5%`) for `pattern_hmm`.

Within the `83` `unlinked` children who had zero prior regional edges to any contributor at the locus, `pattern_hmm` still ranked `23/83` (`27.7%`) first and `39/83` (`47.0%`) in the top five among `421` median cohort decoys (`14/83` above the `5%` threshold, `1/82` same-site false nominations), showing that unlinked carriers exist in the cohort while underscoring that unsplit diploid stars require multi-pattern representation rather than a single consensus haplotype.

## Known-inheritance simulation controls

The matched synthetic control check (`150` loci × `4` regimes using each locus's exact reference frequencies, `F = 0.015` drift, `0.5%` error and historical missingness masks; [controls.tsv](evidence/controls.tsv)) passed all pre-registered safeguards (`no_carrier_fp` `5.3%–6.7%` across all regimes):

* `pattern_hmm` exceeded `max_pair` in `MRR` on every regime (`observed` `0.975` vs. `0.917`; `complementary` `0.836` vs. `0.742`; `mixed_copy` `0.887` vs. `0.874`; `sparse` `0.582` vs. `0.337`).
* On `mixed_copy` (where the intruder carries opposite copy `Y`), `max_pair` nominated the opposite-copy negative control `51/150` times (`34.0%` `opp_fp`), whereas `pattern_hmm` held `opp_fp` to `1/150` (`0.7%`) while beating `mean_pair` (`71.3%` vs. `51.3%` `rec@5%`) and `weighted_pair` (`71.3%` vs. `59.3%`).
* On `sparse`, `pattern_hmm` beat both pooling baselines (`69/150` `46.0%` top-1 and `0.582` `MRR` vs. `65/150` `43.3%` and `0.569`/`0.567`).

## What this means for Genetic Pattern Atlas

This study separates where a reconstructed-pattern Atlas adds capability beyond pairwise search and pairwise pooling from where a single-pattern model breaks down:

1. **Coherent multi-contributor clusters (`k ≥ 3`):** Reconstructing a joint haploid posterior `W(x_m, p_m)` with a continuous-interval HMM outperforms both pairwise Discovery (`max_pair`) and pairwise pooling (`mean_pair`, `weighted_pair`) across natural, non-overlapping-block, contaminated and sparse ancient-DNA regimes while maintaining `0.7%–2.2%` same-site false nominations and cutting `8 cM` partial-match false alarms roughly in half.
2. **Unsplit diploid neighborhoods (`parent_withheld` / `star_only`):** Collapsing a parent's two-copy neighborhood into one consensus pattern loses to `max_pair` whenever the target inherits the minority copy. Supporting arbitrary unsplit stars in an Atlas graph requires splitting residual low-weight contributors into competing patterns (`X` and `Y` at the same locus), matching the bipartite multi-pattern design in [DESIGN.md](../DESIGN.md) rather than a single-consensus summary.
3. **Persistent physical limits:** Neither single-pattern nor pairwise scoring reliably separates `14 cM` (`7/8`) partial matches from `16 cM` full matches (`41%–47%` false nominations at `5%` FWER), and `~15%` ancient coverage remains a ranking and shortlist-triage regime (`63.3%` top-5) rather than a standalone calling regime (`8.0%` recall at `5%` FWER).

[Design and decision rules](DESIGN.md) · [Reproduction and archive retrieval](REPRODUCE.md) · [Genetic Pattern Atlas](../README.md)
