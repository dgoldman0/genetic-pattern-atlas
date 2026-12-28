# Does expanding panels, geometry and rarer markers make joint reconstruction beat pooling?

Restoring canonical multi-panel membership across the 45-panel registry (`a836c695`), integrating rarer variable markers (`minor_profiles ≥ 2`) with calibrated frequency uncertainty and drift, and admitting parent-centered V-triples resolved the sample-size bottleneck that left the [parental reconstruction pilot](../reconstruction/README.md) inconclusive. Across 72 supported children in strict triangles (Track 1) and 87 supported children across 10 cohorts in nested V-triples (Track 2), **joint reconstruction beat a single contributor and cohort frequencies, but fell short against equal pooling of two separate single-contributor models.**

Adding a second contributor helped, and using the child's flanks to orient the transmitted parental copy helped (`+0.77%` over omitting flanks, `58/87` children improved). Fitting both contributors together in the 16-state model added only `0.29%` to `0.33%` over averaging two independently fitted single-contributor predictions (`pool`), with 95% group-bootstrap intervals crossing zero on every track and essentially zero difference (`+0.03%`, `7/17` improved) in the 17 previously uninspected children.

## Coverage across 45 panels and ten cohorts

Using [Discovery 0.8.4](https://github.com/dgoldman0/genetic-network-discovery/tree/e01ce82b08ea845d57103420a6a15d8e45112898) canonical `source_networks` restored `slavic_period` (492 profiles omitted from the earlier Study 63 roster because `owning_panel` was blank) and aligned `merged_45panel` (`14,471` profiles: `14,392` kept, `76` held excluded globally, `3` dropped duplicates). All reference pools excluded every connected component touched by any preliminary candidate child.

| Track (`≥ 24 cM`, `Registry`-screened) | Candidates | Supported (`≥ 2` carriers) | Connected groups | Outside Carpathian | Scored central obs (`rare` subset) | Common-only supported |
|---|---:|---:|---:|---:|---:|---:|
| **Track 1: Strict triangles** (`A–B` required) | 100 | 72 | 18 | 17 | 5,264 (`1,583`) | 56 (`16` grps) |
| **Track 2: Nested V-triples** (exact superset of Track 1) | 123 | 87 | 24 | 26 | 6,199 (`1,829`) | 70 (`22` grps) |
| **Unseen holdout** (Track 2 pilot-disjoint groups) | 30 | 17 | 11 | 17 | 882 (`154`) | 15 (`11` grps) |
| **Secondary: Free V-triples** (non-nested sensitivity) | 110 | 79 | 22 | 24 | 5,165 (`1,538`) | 65 (`17` grps) |

Both primary tracks cleared the pre-registered adequacy floors (`≥ 60` children, `≥ 12` groups, `≥ 10` outside `carpathian_migration`) on eligible (`common` + `≥ 2`-carrier rare) markers without using any singleton or uniform sites. Track 2 also cleared all three floors on common markers alone (`70` children, `22` groups, `23` outside) across ten cohorts (`carpathian_migration`, `slavic_period`, `central_europe_steppe_ba`, `central_europe_neolithic_ca`, `oceania_isea`, `pontic_volga_steppe_ba`, `roman_iberia`, `siberia_far_east`, `south_caucasus`, `xiongnu_mongolia`). Full cohort counts appear in [coverage.tsv](evidence/coverage.tsv).

## Historical prediction accuracy

All primary evaluations used the frozen [Genetic Kinship 0.2.4](https://github.com/dgoldman0/genetic-network-discovery/blob/e01ce82b08ea845d57103420a6a15d8e45112898/genetic_kinship/RECONSTRUCTION.md) settings calibrated on separate outside-reference holdouts and phased 1000 Genomes simulations ([DESIGN.md](DESIGN.md)): `mode="integrated"`, `FrequencyModel(error=0.005, reference_error=0.005, drift=0.015, log_cap=2.0)`, Jeffreys prior, and `minor_profiles ≥ 2`. Positive reductions below favor the joint model (`joint` Brier score lower than the comparison).

| Track & target view | Comparison | Supported (`grps`) | `joint` Brier | Reduction | 95% group interval | Outside Carpathian | Improved / worse | Decision |
|---|---|---:|---:|---:|---:|---:|---:|---|
| Track 1 (`triangles`, `eligible`) | `single` | 72 (18) | 0.11222 | +0.70% | −0.09% to +1.45% | +0.13% | 40 / 32 | `short` |
| Track 1 (`triangles`, `eligible`) | `pool` | 72 (18) | 0.11222 | +0.33% | −0.16% to +0.81% | +0.00% | 38 / 34 | `short` |
| Track 1 (`triangles`, `eligible`) | `population` | 72 (18) | 0.11222 | +3.77% | +2.04% to +6.76% | +3.35% | 48 / 24 | `pass` |
| Track 2 (`vtriples`, `eligible`) | `single` | 87 (24) | 0.11208 | +0.73% | +0.03% to +1.52% | +0.55% | 48 / 39 | `pass` |
| Track 2 (`vtriples`, `eligible`) | `pool` | 87 (24) | 0.11208 | +0.29% | −0.08% to +0.74% | +0.14% | 44 / 43 | `short` |
| Track 2 (`vtriples`, `eligible`) | `population` | 87 (24) | 0.11208 | +3.23% | +1.65% to +5.86% | +2.52% | 56 / 31 | `pass` |
| Track 2 (`vtriples`, `common`) | `single` | 70 (22) | 0.15126 | +0.60% | −0.24% to +1.13% | +0.21% | 36 / 34 | `short` |
| Track 2 (`vtriples`, `common`) | `pool` | 70 (22) | 0.15126 | +0.33% | −0.10% to +0.80% | +0.27% | 34 / 36 | `short` |
| Track 2 (`vtriples`, `common`) | `population` | 70 (22) | 0.15126 | +3.00% | +1.27% to +5.74% | +2.55% | 43 / 27 | `pass` |
| Unseen holdout (`vtriples`, `eligible`) | `single` | 17 (11) | 0.12948 | +1.39% | −0.74% to +2.62% | — | 10 / 7 | `holdout` |
| Unseen holdout (`vtriples`, `eligible`) | `pool` | 17 (11) | 0.12948 | +0.03% | −0.62% to +0.94% | — | 7 / 10 | `holdout` |
| Unseen holdout (`vtriples`, `eligible`) | `population` | 17 (11) | 0.12948 | +1.32% | −1.97% to +3.41% | — | 9 / 8 | `holdout` |

Full Brier and log-loss comparisons across all tracks, views and baselines appear in [comparisons.tsv](evidence/comparisons.tsv) and [decisions.tsv](evidence/decisions.tsv). Three further checks clarify what drove these numbers:

* **Two contributors and flanks matter; joint three-person coupling adds little over pooling.** On Track 2 (`87` children), `joint` reduced error by `1.31%` against simple attenuated allele averaging (`direct`, `95% CI +0.69% to +2.52%`, `53/87` improved) and by `0.77%` against omitting the child's flanks (`no_flanks`, `95% CI +0.43% to +1.41%`, `58/87` improved). In the non-nested V-triple sensitivity (`vtriples_free`, `79` children, `24` V-only), the advantage over a single contributor grew to `1.35%` (`95% CI +0.56% to +2.21%`, outside Carpathian `+1.82%`), while the gain over `pool` stayed unresolved at `+0.50%` (`95% CI −0.17% to +1.17%`, `41/79` improved). Because `pool` already combines both contributors and lets each one use the child's flanks independently, the remaining joint-coupling advantage was too small to separate from zero across connected groups.
* **Integrating rare markers expanded coverage without improving common targets.** On matched common targets ([upgrade.tsv](evidence/upgrade.tsv)), `integrated` differed from `mode="pilot"` by `+0.09%` on Track 2 (`70` children, `4,101` obs, `95% CI −0.15% to +0.39%`, `35/35` split; `short`) and `+0.16%` on Track 1 (`56` children, `3,425` obs, `28/28` split; `unresolved`). On the `15` unseen common-supported children, `integrated` scored `0.19%` worse than `pilot` (`6/9` split). Similarly, adding rare markers to donor fitting and flanks (`expanded` vs. `projected` with `fit_mask=ref.common`) changed Brier by `+0.06%` (`95% CI −0.01% to +0.15%`).
* **Rare targets were well calibrated, with no joint gain over pooling.** On the `1,829` rare-only targets in Track 2 (`minor_profiles ≥ 2`, excluding common markers), `joint` reduced Brier by `1.82%` over `population` (`+3.03%` log-loss) and `1.52%` over `single`, but trailed `pool` by `−0.28%` (`95% CI −0.92% to +1.04%`). Reliability remained tight ([confidence.tsv](evidence/confidence.tsv)): in the `≥ 90%` bin on Track 2, `1,786` rare predictions averaged `98.17%` stated confidence and `98.94%` observed agreement, while `1,022` common predictions averaged `93.26%` stated and `93.25%` observed.

## Known-inheritance simulation controls

All eight pre-registered control safeguards passed on both primary tracks ([simulated.tsv](evidence/simulated.tsv), `288` trials per scenario on Track 1 and `348` on Track 2 using local Balding–Nichols drift `F = 0.015` and `0.5%` observation error on the exact historical missingness masks).

| Track 2 (`vtriples`, `348` trials/scenario) | True-transmission reduction vs. `population` | Child-draw reduction vs. `population` | Child-draw reduction vs. `pool` | Mean true-state mass |
|---|---:|---:|---:|---:|
| `star` (one copy common to all three) | +11.06% | +2.34% | +0.18% | 33.6% |
| `triangle` (different copy for each pair) | +13.38% | +3.06% | +0.83% | 37.8% |
| `opposite` (opposite parental copies, no `A–B`) | +14.34% | +3.61% | +0.88% | 49.7% |
| `partial` (second contributor stops at block 15) | +8.68% | +2.18% | +0.23% | 21.9% |
| `switch` (opposite copies, transmission switch) | +8.97% | +2.71% | +0.68% | 48.7% |
| `none` (neither contributor shares a copy) | −0.70% | −0.22% | −0.12% | 50.2% |

The model preferred `star` over `triangle` in `274/348` simulated stars and `triangle` over `star` in `281/348` simulated triangles, and placed `49.7%` posterior mass on `opposite` in simulated opposite-copy V-triples (`13.4%–14.3%` transmission gains). Even under known 24 cM inheritance with `0.5%` error, however, child-draw reductions against `pool` stayed below `0.9%` (`0.18%` on `star`, `0.83%` on `triangle`, `0.88%` on `opposite`), consistent with the small `~0.3%` margin observed in real historical families where sharing mixtures, LD and unmodeled noise further attenuate the gap.

## What this means for Genetic Pattern Atlas

This follow-up answers the question left open by the pilot. Restoring `slavic_period`, moving to 45 panels, admitting V-triples and integrating `≥ 2`-carrier rare markers addresses the pilot's coverage shortage and supports genuine, calibrated historical signal from two-contributor parental predictions with flank orientation over cohort frequencies (`+3.2%–3.8%`), simple allele averaging (`+1.3%`) and single contributors (`+0.73%–1.35%`). It weighs against a reliable historical advantage for joint three-person copy modeling over pooling two independent single-contributor models (`+0.29%–0.33%`, intervals crossing zero, `+0.03%` in unseen groups). At 1240K ancient-DNA coverage on unphased single draws, two-contributor pooling captures almost all of the predictive value available from missing-parent gaps.

[Design and decision rules](DESIGN.md) · [Reproduction and archive retrieval](REPRODUCE.md) · [Genetic Pattern Atlas](../README.md)
