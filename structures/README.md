# When two extensions together predict a distant pattern

In the first simulated test case, a pattern on chromosome 4 had two common left extensions and two common right extensions. Each extension occurred with a second pattern on chromosome 12 exactly half the time. Yet knowing **which left and right extensions occurred together** changed the chance of seeing that second pattern from 20% to 80%.

The search discovered the two locations among 2,644 comparisons and recovered the relationship in a second sample. When we reversed the association while preserving every pair count among the planted patterns, the search recovered the reversal too.

Across the full test, **joint discovery passed with phased DNA and with one observed allele at every marker. It failed with historical gaps in coverage.** The search knew the kind of relationship to seek. It had to find the six local sequences, their positions, their occurrences and which combinations predicted the distant pattern. No family connection or candidate person entered the question.

## What the search found

The [design](DESIGN.md) gave each of 22 chromosomes seven adjacent intervals. Each held eight centimorgans of genetic map distance. The search learned recurring sequences from the first six centimorgans of each interval. It considered every supported core X with two alternatives on the left, A and B, and two on the right, C and D. Each of the four combinations became a pattern whose occurrences could be compared with any pattern Y on a different chromosome.

In the first evaluation case the inferred core began at 130 centimorgans on chromosome 4. Its neighboring intervals began at 122 and 138 centimorgans. The search found Y at 62 centimorgans on chromosome 12. The table gives the fraction of each combination carrying Y in each matched simulation. Each cell has ten observations in each of two samples.

| Combination | First association | Reversed association | Balanced control |
|---|---:|---:|---:|
| A–X–C | **8/10** | 2/10 | 5/10 |
| A–X–D | 2/10 | **8/10** | 5/10 |
| B–X–C | 2/10 | **8/10** | 5/10 |
| B–X–D | **8/10** | 2/10 | 5/10 |

The first two columns describe the recovered phased patterns in both samples. The control column gives the planted counts. The search abstained in that world. Pooling either left or right alternatives gives 10 of 20 for each extension in all three columns. Even the intersections with decoys agree across the three worlds for all 132 planted local patterns. The equality applies to planted occurrences. Missing data and reconstruction errors can disturb it in the estimated patterns.

**The strongest initial lead was wrong.** In both simulations with an association, a candidate on chromosomes 6 and 8 ranked first. The distant pattern occurred in 80% of one group of combinations and 15% of the other. In a second panel of 48 simulated diploids the rates were 40% and 55%, reversing the difference. Chromosomes 4 and 12 came second initially. Their 60-point difference recurred in the same direction, winning the comparison in each simulation. The [inspection command](REPRODUCE.md#inspect-one-search) displays the cell frequencies and scores for both candidates.

## How often did it work?

Each of 128 evaluation replicates contained both directions of the association, two controls without a systematic association and a separate check of chromosome copies. The search retained 12 candidates, checked them in a second panel with separate background donors and reported at most one. A full recovery required the right locations and direction, better allele predictions than background for all six sequences, and accurate recognition of their occurrences in the second panel. All 256 searches with a planted relationship count, including abstentions.

| Observation regime | First direction | Reversed | Both in the same replicate | Wrong reports on signal worlds | Abstentions on signal worlds |
|---|---:|---:|---:|---:|---:|
| Both chromosome copies visible | 125/128 | 124/128 | 124/128 | 0/249 | 7/256 |
| One allele sampled per marker | 106/128 | 106/128 | 98/128 | 0/212 | 44/256 |
| Same draws with historical gaps | 26/128 | 38/128 | 13/128 | 9/73 | 183/256 |

The comparison used the same learned patterns and replication test. It ranked candidates by the stronger association of Y with either flank considered separately. **It never shortlisted the planted locations in a signal world.** It made zero, two and six wrong reports respectively. This is a deliberately difficult test for that strategy. Pairwise occurrence tables of the true local patterns contain no information about which of the three matched worlds generated them.

The joint search gained 97.3, 82.8 and 25.0 percentage points of full recovery respectively, with no paired losses. The [paired 95% intervals](evidence/comparison.tsv) were 94.1–99.6, 77.0–88.3 and 19.5–30.9 points. These measure simulation variability conditional on the panels. Each resampled unit kept the two directions and both methods together.

| Joint search | False reports with balanced cells | False reports after shuffling Y | Full recovery | [Decision](evidence/decisions.tsv) |
|---|---:|---:|---:|---|
| Both copies visible | 0/128 | 0/128 | 249/256 (97.3%) | Passed |
| One allele per marker | 3/128 | 3/128 | 212/256 (82.8%) | Passed for co-occurrence |
| Historical gaps | 6/128 | 6/128 | 64/256 (25.0%) | Failed recovery and precision |

Both controls repeated the entire search. All regimes stayed within the observed limit of 5% reports on each control. The two controls share most of their data. The sparse regime fell below 50% recovery in each direction and exceeded the 5% limit on wrong reports in signal worlds, with 12.3% wrong. The [cutoffs](evidence/calibration.tsv) came from 96 separate calibration replicates. The evaluation error fractions alone cannot establish upper bounds on future error rates.

## Where sparse discovery lost the relationship

Historical assay masks left 45.7% of the discovery markers visible on average across all observation slots. The [search stages](evidence/outcomes.tsv) distinguish the ability to form a candidate at the right coordinates from the ability to identify the right sequences there.

| Searches out of 256 | Both copies visible | One allele per marker | Historical gaps |
|---|---:|---:|---:|
| Could compare patterns at the target coordinates | 250 | 250 | 239 |
| Kept those coordinates among the first 12 | 249 | 220 | 98 |
| Kept a candidate satisfying sequence, membership and direction checks | 249 | 220 | 93 |
| Reported the correct association | 249 | 212 | 64 |

The largest loss occurred before replication. In 141 sparse searches the right locations could compete but fell outside the shortlist. In a separate review of the nine wrong reports, five named other locations. Four found the right locations and direction but failed the test of which observations carried the sequences. The [archive recount](audit.py) checks this breakdown. Widening the shortlist would also admit more chance associations and would require fresh calibration.

A different question concerns the local patterns themselves. We held back the last two centimorgans of every interval. Assignments from the first six helped predict the held-back observations in the second panel. Across all intervals of the first signal world, mean squared prediction error fell by 21.50%, 9.37% and 7.73% respectively against population frequencies alone. [Similar reductions occurred in the controls](evidence/diagnostics.tsv). Local prediction can therefore improve even when the distant relationship is absent.

## What the relationship means

Swapping the right interval between chromosome copies removed the planted continuous stretch while leaving every unordered genotype unchanged. The phased search reported no association at those coordinates in 128 controls. Both single-draw searches produced identical results before and after the swap. They can find co-occurrence in the same samples. Establishing that the extensions travel on one physical copy requires additional evidence.

These simulations used phased public chromosomes for their sequences and real assay coverage for the gaps. The repeated sequences, assignments and cross-chromosome associations were imposed. Strong recurrence, fixed interval boundaries and the specified form of the relationship make this a test of one discovery method. The result leaves open whether such structures occur in historical data, whether overlapping fragments can recover an unsampled longer pattern, and how to discover forms of association outside this search.

[Design and thresholds](DESIGN.md) · [Reproduction and inspection](REPRODUCE.md) · [Atlas evidence](../README.md)
