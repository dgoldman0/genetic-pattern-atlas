# Expanding parental reconstruction across 45 panels and rarer markers

The [parental reconstruction pilot](../reconstruction/README.md) tested whether two contributors sharing a 24-centimorgan (cM) interval with a parent could predict a child's recorded allele where the parent had a gap. All three historical comparisons remained unresolved: only 49 of 83 children met the 20-marker coverage floor, and the fixed error inversion `(f − 0.02) / 0.96` produced invalid frequencies on 1,404 of 2,069 excluded variable-marker observations.

This follow-up asks two pre-registered questions using [Discovery 0.8.4](https://github.com/dgoldman0/genetic-network-discovery/tree/e01ce82b08ea845d57103420a6a15d8e45112898) and [Genetic Kinship 0.2.4](https://github.com/dgoldman0/genetic-network-discovery/blob/e01ce82b08ea845d57103420a6a15d8e45112898/genetic_kinship/RECONSTRUCTION.md), while preserving the original pilot and its decision unchanged:

1. **Strict continuity (Track 1, triangles):** Restoring canonical multi-panel cohort membership on the 45-panel registry (`a836c695`) and integrating variable markers carried by at least two reference profiles, does joint reconstruction reduce prediction error relative to a single contributor, equal pooling and cohort frequencies?
2. **Expanded reach (Track 2, nested V-triples):** Dropping the requirement that the two contributors match each other directly — admitting opposite-copy pairs where each contributor overlaps the parent over at least 24 cM — how well does joint reconstruction perform across the broader multi-cohort roster and in the connected groups never inspected during the pilot?

The 49 pilot-supported children were inspected previously and cannot serve as fresh confirmation on their own. Separating the pilot-disjoint connected groups as an uninspected holdout isolates newly evaluated families from earlier observations. Even a positive prediction outcome leaves historical copy identity, continuous phase and segment endpoints open.

## Inputs, identity screening and unrestricted cohort membership

Read all external inputs strictly read-only and verify every byte size and SHA-256 digest in [inputs.tsv](inputs.tsv). Use the 45-panel canonical registry at release `a836c695d7c894c16a7893174d265b37286dad636b4b9d9513a86b7bc6a9509c` (commit `70c55cbeae21a28edb5b0ffb96b4620944fdbb24`) together with the Study 71 45-panel packed genotype matrix (`merged_45panel`, 14,471 primary profiles on the AADR v66.p1 GRCh37 2M compatibility map).

Apply `genetic_network.identity.Registry` before selecting families or building reference pools:

* Require exact agreement on canonical person, master identifier, assay and cross-panel memberships (`identities.tsv`).
* Exclude all 76 endpoints of the 39 held pairs globally across panels and drop all 3 retired duplicate assays appearing in the roster.
* Retain unrestricted canonical `source_networks` membership, matching `canonical-registry-v1` and Discovery's cohort selector. A person whose `source_networks` lists cohort `C` belongs to `C` without forcing single-panel exclusivity; `Registry.screen` guarantees each eligible individual enters a reference pool at most once. This restores the `slavic_period` cohort (492 profiles omitted from the pilot because `owning_panel` was blank in the earlier roster) and includes dual-membership profiles where canonical membership applies.
* Exclude every master identifier belonging to any connected component touched by any preliminary candidate child from all reference pools, using both close-family links (`parent_child`, `full_sibling`) and standard-map (`grch37_1240k_std`) regional-candidate pairs.

## Tracks, holdout partition and coverage rules

Consider standard-map (`grch37_1240k_std`) regional candidate intervals (`context/merged/regional_intervals.jsonl`) and directed parent–child and full-sibling records (`context/merged/relationships.tsv`) among Registry-eligible primary profiles in `merged_45panel`. Require all four roles (child, parent, contributor A, contributor B) to share at least one canonical cohort in `source_networks`; when multiple cohorts are shared, choose the one with the larger Registry-eligible pool (breaking ties lexically). Exclude contributor A or B if linked as parent, child or full sibling of the child or of another known parent, and require the parent to be the child's only parent inside the triple.

| Track | Contributor geometry (`≥ 24 cM` overlap) | Conflict rule | Purpose |
|---|---|---|---|
| `triangles` (Track 1, primary continuity) | All three pairs (`P–A`, `P–B`, `A–B`) share a common `≥ 24 cM` interval | Choose each child's widest interval (tie-break: chromosome, start, sorted IDs with parent first); drop any child used as a donor in any preliminary choice without reselecting (`100` cases). | Strict geometric continuity with the pilot (`49` original supported children retained intact alongside `slavic_period` and `siberia_far_east`). |
| `vtriples` (Track 2, primary expanded) | Parent–contributor pairs (`P–A`, `P–B`) share a `≥ 24 cM` interval on the parent; no `A–B` edge required | Keep all `100` Track 1 cases fixed first; process remaining candidates in deterministic widest-interval order, choosing each child's widest option whose donors avoid all already-selected children and skipping any child already used as a donor (`123` cases across `11` cohorts). | Exact superset of Track 1 admitting opposite-copy contributors without discarding pilot cases or wiping out mutual-reuse groups. |
| `unseen` (uninspected holdout slice) | Subset of Track 2 in connected components disjoint from all 18 pilot connected components | Inherited verbatim from Track 2 (`30` candidates; `17` supported across `11` unseen groups at `minor_profiles ≥ 2`, all outside `carpathian_migration`). | Evaluates families with zero graph overlap with the previously inspected pilot. |
| `vtriples_free` (secondary sensitivity) | Same V-triple geometry as Track 2 | Independent pilot-style widest-first selection and no-reuse drop (`110` cases; allows children to switch from a narrower triangle to a wider V-only triple). | Sensitivity check measuring V-only pairs directly without Track 1 nesting. |

Use autosomal transversions on the GRCh37 map, excluding chromosome 6 at 25–35 Mb and chromosome 8 at 7–13 Mb inclusive. Center each 24 cM window on the chosen interval midpoint, divided into 24 left-closed, right-open blocks of 1 cM with blocks 8–15 hidden in the child. Require at least `10` observed reference profiles per marker and at least `20` eligible child observations in each of the left flank, center and right flank (`minimum=20`). Failing any part abstains for all methods on that target view.

## Frozen frequency model and calibration provenance

Before scoring any historical child, `FrequencyModel` settings were calibrated strictly on separate data:

1. **Reference-only calibration (outside pools only, zero family profiles read):** Across 20,000 random autosomal transversions in the 11 screened outside pools (`42.3M` leave-one-out draws and `467M` unlinked within-site ordered pairs excluding all 7,587 linked and pedigree pairs in `a836c695`), observed uniform-reference disagreement was `0.084%`, lowering `error = reference_error` from `0.02` to `0.005` reduced rare-marker log-loss by `6.3%` (`0.08370` to `0.07844`), and Balding–Nichols `drift = 0.015` minimized log-loss across common and rare bands simultaneously while matching empirical same-site minor-allele co-occurrence across `1–5%` (`4.92%` vs. `4.87%`), `< 1%` repeated (`2.05%` vs. `1.94%`) and singletons (`1.83%` vs. `1.81%`).
2. **Phased 1000 Genomes real-LD simulations:** Across `120` odd-chromosome tuning windows (`EUR`, `EAS`) and `100` even-chromosome held-out windows (`SAS`, `EUR`) using subpopulation founders against superpopulation references and missingness masks from `3,434` screened outside ancient profiles under both `0.3%` and `1.5%` true observation error, `mode="integrated"` with `FrequencyModel(error=0.005, reference_error=0.005, drift=0.015, log_cap=2.0)` outperformed both `mode="pilot"` and `mode="extend"` on common and rare targets, achieved tight rare-target calibration (`97.34%` stated vs. `97.54%` observed), and kept unrelated (`none`) excess error well below `1%`.

Freeze the following settings for all primary evaluations:

* **Model:** `mode="integrated"`, `FrequencyModel(error=0.005, reference_error=0.005, drift=0.015, log_cap=2.0)`, default Jeffreys `Beta(1/2, 1/2)` prior.
* **Eligible marker mask (`eligible`):** `ref.common | (counts.minor_profiles >= 2)` — retains all common markers (`0.05 ≤ (k + 0.5)/(n + 1) ≤ 0.95`) plus rarer variable markers carried by at least two distinct reference profiles, excluding uniform references and singletons.

## Target views and comparisons

To prevent rare markers (which have much smaller baseline Brier variance `p(1 − p)`) from masking common-marker behavior, evaluate three separated target views from the same frozen donor fits:

| View | Fit & flank evidence | Scored central targets | Baseline comparisons |
|---|---|---|---|
| `eligible` (primary) | `eligible` (`common` + `≥ 2` carriers) | `eligible` (`minimum=20` per part) | `joint` vs. `single`, `pool`, `population`, `direct`, `no_flanks` |
| `common` (matched common targets) | `eligible` vs. `pilot` (`common` only) | `ref.common` (`minimum=20` per part) | `joint` vs. `single`, `pool`, `population`, `direct`, `no_flanks`, plus **`integrated` vs. `pilot`** on identical target indices |
| `rare` (rare-only subset) | `eligible` vs. `projected` (`fit_mask=ref.common`) | `eligible & ~ref.common` inside `eligible`-supported children | `joint` vs. `single`, `pool`, `population`, `direct`, `no_flanks`, plus **`expanded` vs. `projected`** (measuring what rare fit/flank evidence adds to rare target prediction) |

## Decision rules and error budget

Score each recorded child draw by Brier score (mean squared probability error, giving a heterozygote the average over both draws), averaging within each supported child and then equally across supported children. Compute paired 95% percentile intervals by resampling entire connected groups `4,000` times with replacement using NumPy's default generator and seed `90401`, preserving child weighting. Also report mean log-loss alongside Brier score and reliability bins bounded by 50%, 60%, 70%, 80%, 90% and 100% (half credit on ties).

In phased 1000 Genomes simulations with 100% true 24 cM sharing, the unmodeled other parent caps child-draw Brier reduction against `pool` at `~0.54%` averaged across scenarios (`~0.91%` on `triangle` and `opposite`, `~0.22%` on `star`), whereas true-transmission reductions reach `9.9%–14.3%`. Setting a `1%` threshold against `pool` on child draws exceeds that physical ceiling. Pre-register the following physically reachable criteria before scoring:

* **Adequacy floor (primary full-track tests):** At least `60` supported children across at least `12` connected groups, including at least `10` supported children outside `carpathian_migration`. Any full-track test below this floor is `unresolved`.
* **Primary historical criteria** (evaluated independently for Track 1 `triangles` and Track 2 `vtriples` on `eligible` targets, and for Track 2 on `common` targets):
  * `joint` vs. `single`: relative Brier reduction `≥ 0.5%`, `low > 0` (95% group-bootstrap lower bound), and positive reduction outside `carpathian_migration`.
  * `joint` vs. `pool`: positive relative reduction with `low > 0`, and positive reduction outside `carpathian_migration`.
  * `joint` vs. `population`: relative Brier reduction `≥ 1.0%`, `low > 0`, and positive reduction outside `carpathian_migration`.
* **Model-upgrade criterion (`integrated` vs. `pilot` on matched `common` targets):** Evaluated on Track 2 (`70` supported children, `22` groups, `23` outside): positive relative reduction with `low > 0` and positive reduction outside `carpathian_migration`. (Track 1 has `56` common-supported children and is recorded as `unresolved` under the 60-child floor.)
* **Uninspected holdout (`unseen` slice of Track 2):** Reported separately with its 95% group-bootstrap interval (`17` supported children in `11` unseen groups) as an independent directional check rather than a 60-child adequacy test.

## Known-inheritance controls and stopping rule

Run four independent simulated draws per `eligible`-supported child across the same six inheritance scenarios as the pilot (`star`, `triangle`, `opposite`, `partial`, `switch`, `none`) using seed sequence `[90402, track_index, case_index, scenario_index, replicate_index]`. For each marker, draw a local frequency `p` from `Beta(M μ, M(1 − μ))` with `M = (1 − 0.015) / 0.015` around the integrated reference posterior mean `μ` (clipped cleanly at `0` and `1`), sample independent founder alleles `Bern(p)` (including an independent local draw for the child's other parent), impose the scenario's copying path and recombination switches, apply `0.5%` symmetric observation error, and retain the exact historical missingness mask.

Require positive true-transmission Brier reduction over `population` in `star`, `triangle` and `opposite` separately, and at most `1.0%` relative excess child-draw Brier error over `population` in `none` on each primary track.

Run the fixed schedule once and repeat with a different worker count (`6` and `4`). Require byte-identical retained files across both runs. Stop after this comparison; label any subsequent exploration separately.
