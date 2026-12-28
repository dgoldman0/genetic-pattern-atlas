# What can a central match tell us about either side?

**The central copy assignment helped predict neighboring observations in historical children.** Mean squared prediction error fell by 1.19% when the model kept its estimate of which copy the child carried. Yet the same model recognized sharing in fewer than 1% of the simulated stretches where the copy really continued. Small improvements across many markers can coexist with very few stretches that individually clear a search cutoff.

## Predicting the hidden sides

The [two-copy search](../copies/README.md) allowed each contributor to match either copy of a missing parent's chromosome. For each of 143 children, we kept the possible assignments and their weights from the central 16 centimorgans (cM). We hid the child's observations over the next 8 cM on each side. The other people's observations there supplied local allele estimates.

The closest comparison kept the same possible groups of contributors and reset the child's choice between the two copies to equal odds. Both predictions allowed for the possibility that sharing had ended. This isolates how much the central match told us about **which group to follow** on each side.

| Hidden observations | Allele draws | Children improved / worse | Relative error reduction against reset | 95% interval |
|---|---:|---:|---:|---:|
| Left | 26,017 | 94 / 49 | 1.01% | 0.47% to 1.40% |
| Right | 27,931 | 111 / 32 | 1.33% | 0.84% to 1.73% |
| Both sides pooled per child | 53,948 | 114 / 29 | 1.19% | 0.69% to 1.56% |

Across the two sides the mean squared error was 0.123167 using the central copy weights, 0.124653 after reset and 0.127948 for the background prediction. Relative to background, the reduction was 3.74% (2.84% to 4.51%). Each child received equal weight. The [intervals](evidence/predictions.tsv) resample 23 connected groups.

Among the 42 children outside the largest cohort, the reduction against reset was 1.10%. Among 83 children with no recorded contributor link it was 0.82%. The two subsets overlap. The original regional reports used for selection could cover some of the adjacent markers. Each child was held out of the local prediction, and the results apply to these selected families.

## How often could we identify an extension?

A separate test used the child's observed alleles on each side to compare the same copy, the other copy and background. We evaluated an entire 8 cM side at once. A score below the cutoff leaves the extent unknown.

In simulations we knew which phased donor supplied each stretch. Two contributors shared one copy and two shared the other. Each person supplied sparse observations under a public historical coverage mask. For each condition, 105 of 2,112 sides lacked sufficient overlap, leaving 2,007 with enough data. We kept all sides in the denominator.

| Simulated side | Sharing detected | Same copy indicated | Other copy indicated | Copy unresolved among detections |
|---|---:|---:|---:|---:|
| Original copy continues | 17 | 15 | 0 | 2 |
| Target switches to the other copy | 15 | 0 | 12 | 3 |
| Target shares neither copy | 0 | 0 | 0 | 0 |
| Only the nearer 4 cM continue | 1 | 0 | 0 | 1 |
| Same group shares a replacement stretch | 14 | 12 | 0 | 2 |

The [design](DESIGN.md) required at least 25% detection in each full sharing condition. The observed rates were 0.80% for continuation and 0.71% for a switch. The [chromosome-resampled intervals](evidence/simulation.tsv) were 0.38% to 1.23% and 0.28% to 1.18% respectively. Both detection and copy resolution fell short.

The replacement control changed the underlying donor for everyone who shared the original copy, preserving the group's membership. The model indicated continuation 12 times, close to the 15 times it did so when the donor actually continued. The replacement rate met the 5% ceiling, but calls were rare in both conditions. We have no basis for using such a call to establish uninterrupted descent.

## Reading the historical calls

All 286 historical sides met the overlap floor. Thirty met the sharing cutoff, including 10 on the left and 20 on the right. The model favored the same copy on 20 sides in 17 children and the other copy on three sides. Seven remained ambiguous. These counts describe how the scoring rule behaved. True phase and extent are unknown in these families.

Among the 41 children above the original central cutoff, 16 also had support for the same copy on at least one side. Requiring that support would drop 25 of the 41. With the child removed, nine searches exceeded the central cutoff and none retained an outside candidate under the extra requirement. Replacing only the child's side with the reserved donor yielded no same-copy calls in 285 supported comparisons. One comparison lacked coverage. The [counts](evidence/coverage.tsv) and low simulated sensitivity show why a missing extension should remain open.

[Decisions](evidence/decisions.tsv) · [Reproduction and archive](REPRODUCE.md) · [Atlas design](../DESIGN.md)
