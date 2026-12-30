# Can we distinguish two patterns that share a core in the same period?

The [first simulation](CONCORDANCE_STRESS.md) often recovered the single group on one side of a split or merger. It almost never recovered both groups on the other side. Two overlapping four-part groups have eleven distinct internal pairs. The existing search requires each of those pairs to pass twice, first in discovery families and then in separate families. Which requirement costs us the most information? Can a joint comparison recover both groups at an acceptable cost in false reports?

## Decision before scoring

The primary outcome is **exact membership of both groups in the period next to the event**, with no extra groups in that period. Compare the frozen search with the same search supplemented by the joint test below. Each seed supplies two paired results, the first period after branching and the last period before fusion. Average those two differences within seed, then average across seeds. The primary regime uses the original ancient observation gaps, mean dates, disjoint marker blocks and current ancestry and technical adjustment. Count all abstentions and incorrect answers as failures. Use no observations from other periods to nominate or verify a group.

Use 128 calibration seeds with the first bank of loci and 256 fresh evaluation seeds cycling equally through the other four banks. Use a separate random seed namespace from [concordance stress](CONCORDANCE_STRESS_DESIGN.md). Keep the same calibration and evaluation banks as that study. We are testing new draws at familiar loci. The unit of uncertainty is a paired seed conditional on those inputs. Bootstrap whole seeds 9,999 times with random seed 238765 for a two-sided 95% percentile interval. This is the only confirmatory contrast. Report a useful gain if it is at least 10 percentage points and its lower endpoint exceeds zero, subject to the error checks below.

For each negative control count a false report if the joint test proposes any overlap in any of the five periods. Require at most 5% of evaluation histories in **each** control. Also require at most 5% of branching histories and 5% of fusion histories with any wrong joint proposal, including proposals in the single-group periods. Report the errors of the original and supplemented networks separately. A good result on the simpler controls with failure on the graded six-part challenge supports only a restricted comparison. That outcome withholds a general recommendation. Report Wilson intervals for individual rates. The error limits are observed simulation rates. They give no genome-wide error guarantee.

Freeze the design before calibration. Use only the specified cutoff calculation. Freeze code and the calibration result before inspecting evaluation. Run the fixed grid once, then reproduce the ledgers with a different worker count. Halt on failed pins, structural checks or mismatched replays. Record corrections separately. Keep the earlier studies unchanged.

## Measurement and histories

Use the [existing simulator](concordance_stress.py) and its pinned public inputs, ancestry projection, coverage, two-copy likelihood, 0.5% marker error, site bias, replacement and dating model. Reuse its 8,273 discovery families and 1,853 held-out families, with opposite contiguous blocks of twelve markers in each role. Background estimation uses 2,069 separate people. Randomly assign twelve loci on six chromosomes to history positions. Keep the assignment, background, site and date draws, allele draws and error masks paired across cases. Search all twelve loci in each period without the assignments, event times or identities of active families.

Repeat the original branching and fusion histories. A six-part pattern with three preferred pairs divides after the second period into two groups sharing a pair. Reverse this change for fusion. When both groups exist, each family draws from one with equal probability. A family shares one draw across its active group with probability 0.48 and within preferred pairs with a further probability 0.36. Otherwise the constituents occur independently. Each has probability 0.25. Test true carriers and dates, single draws at all markers with true dates, sparse draws with true dates, the primary regime, and preferential loss of sites. Also test 80% versus 20% membership and equal associations without preferred pairs (one common draw with probability 0.84) in the primary regime for both directions. These sensitivity analyses are descriptive.

Run the identical search in all periods of each control under the primary regime.

| Control | Generating rule |
|---|---|
| Population replacement | Original demography alone with ancestry-dependent constituent frequencies. |
| One quartet | One stable four-part group with six or more distractors. |
| Quartet and a pair | The quartet plus an independent pair with probability 0.42 of a shared draw. |
| Separate pairs | Three independent pairs with shared-draw probabilities 0.84, 0.42 and 0.42. |
| Disjoint quartets | Two independent strong four-part groups with no common members. |
| One whole | A stable six-part group with the original coupling. |
| Diffuse whole | One six-part group with common and paired probabilities 0.24 and 0.18. |
| Succession | Only the first quartet in the first two periods, only the second in the last three. Mean dates may mix them. |

In a separate **graded six-part challenge**, a single group always includes the core and independently includes each additional pair with probability one half per family. Apply the original coupling to the included parts. Both additional pairs can participate together. This matches the balanced overlap's expected correlation within each pair and from the core to each additional part. The correlation between parts unique to different groups rises from zero to 0.12. Test the same 5% limit on this alternative. Also explain the ambiguity of two nonoverlapping subperiods inside an unresolved time interval. No association test on unordered families can establish contemporaneity on a finer time scale.

## Joint search

Replicate the original [network rule](../pattern_atlas/models/association_graph.py) unchanged. Record which of the eleven planted links pass in each role, separating the core, the two private pairs and the eight links from the core to their members. Compare failure of minimum support with failure of the discovery or replication score. Also count how often all eleven pass but an additional edge or group spoils exact recovery.

Use the same Fisher correlation scores on each pair's observed families. Require 80 joint observations and eight effective positive deviations per member. Store scores to six decimal places for the joint search. For every possible core pair and two unordered disjoint private pairs among the remaining ten loci, require all fifteen comparisons in the six-part union to be measurable in discovery. There are 41,580 candidates. Let C, A and B be the scores inside the core and the two private pairs. Let L and R be half the sum of the four scores from the core to each private pair. Let X be half the sum of the four scores across the two private pairs.

Nominate only the unique discovery maximum of `3.5 C + 1.75 (A + B) + 2 (L + R)`. The weights follow the balanced generator's expected correlations of 0.84, 0.42 and 0.24. This deliberately gives the alternative a structural assumption about the two groups. It has to identify all six members, their roles and whether the evidence warrants a proposal. Do not try a runner-up after examining held-out families.

Require all fifteen comparisons in the held-out families. Define separation as `S = (L + R − 2 X) / sqrt(6)`. Require positive C, A, B, L, R and S in those families. For each of these six quantities combine discovery and replication as `(2 discovery + replication) / sqrt(5)`, approximating the ratio of sample size square roots. The score is the minimum of these six combined quantities after dividing the core term by two. This requires evidence for both attachments and for their separation. Correlations share observations, so the score is calibrated empirically.

In calibration, for each of the eight ordinary controls take each seed's highest eligible score across all five periods, with zero for no positive score. Use the largest of 2 and the second-highest value across seeds for each control. Require a score strictly above that one common cutoff, rounding scores to six decimals before the comparison. Reserve the graded alternative and all positive histories for evaluation.

Add the two proposed groups to the original set, preserving all other proposals and counting identical memberships once. Apply the unchanged transition rule and validate the resulting networks in the Atlas history graph. Report correct events with both endpoints and the right date, extra events, full histories, nomination errors, rejected candidates and wrong memberships separately. A group in a single period cannot by itself establish the direction of an event or physical transmission. All new results concern simulated associations in a restricted search.
