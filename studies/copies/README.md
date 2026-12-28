# Finding a child through either of a parent's copies

**Allowing a second copy improved ranking over a single consensus.** The advantage over the best individual comparison remained uncertain in the 93 searches where contributors had relatively few recorded links to one another. Removing the target left too many searches with an outside nomination for the two-copy method to meet the specified limit.

## What changed when we allowed a split?

Suppose four people each have a reported match to a parent. Three may share the same stretch with the parent and the fourth may share the other copy. A child who inherits that other copy could resemble just the fourth person. Forcing a single consensus would give the child's strongest match little influence.

We hid the parent and searched for the child among other people in the same cohort. For each 16-centimorgan (cM) stretch, the [new model](DESIGN.md) considered every division of the contributors between two copies. It allowed the child to inherit either copy and carried each possibility through the whole stretch. The comparison with one copy kept the same calculation and assigned every contributor to a single pattern.

The primary subset comes from the [earlier study](../carriers/README.md). Fewer than half the possible pairs among contributors had a recorded match there. The 93 children came from 15 connected groups. Results from these cases were already known when we designed this follow-up. All five earlier methods reproduced their archived scores and ranks across both historical samples.

| Method | First | First five | Mean reciprocal rank | Target above cutoff | Outside nomination with target removed |
|---|---:|---:|---:|---:|---:|
| Best individual comparison | 42 | 62 | 0.549 | 26 | 15 |
| Earlier consensus with continuity check | 34 | 50 | 0.454 | 21 | 7 |
| Matched one-copy model | 35 | 52 | 0.469 | 21 | 6 |
| Two copies | 49 | 68 | 0.614 | 29 | 8 |

A first place contributes 1 to mean reciprocal rank, a second place ½ and a third ⅓. Compared with the matched one-copy model, allowing a split improved 36 ranks, worsened 13 and tied 44. The mean gain was 0.145 (95% interval 0.049 to 0.183). Against the earlier consensus the gain was 0.159 (0.081 to 0.206).

Against the best individual comparison, 34 ranks improved and 18 worsened. The gain of 0.065 had a [group-resampled interval](evidence/comparisons.tsv) from −0.030 to 0.109. Among the 32 children outside the largest cohort the difference was −0.005. The study required both a positive lower bound and an improvement outside the largest cohort.

At cutoffs estimated from searches in other groups, the two-copy model gained seven targets and lost four relative to the strongest individual comparison. It nominated an outside person in 8 of 93 searches with the target removed (8.6%, limit 8%). None of the 90 searches with an outside person from the same site nominated such a person. The actual sharing status of outside people is unknown. Replacing the last 8 cM of the child's record with a different person's record still produced 9 nominations. Replacing only the last 2 cM produced 21. A successful search leaves the extent of sharing open.

## How far does the result carry?

Across all 143 children, two copies ranked 73 first, against 65 for the best individual comparison and 57 for the earlier consensus. The gain over individual search was 0.050 (0.001 to 0.087). This larger set includes the primary 93 children. Among the 83 with no recorded link to any contributor, 32 ranked first against 28 and 23 respectively. The gain over individual search there was 0.061 (−0.060 to 0.134). In the separate 150 searches with all pairwise links recorded, the earlier consensus retained a small advantage, ranking 138 first against 136 for two copies. No search lacked coverage. The [full counts](evidence/metrics.tsv) include the pooling comparisons and all control searches.

In 143 **simulations** one contributor carried the less represented copy. When the child inherited it, the matched one-copy model ranked 7 children first, the earlier consensus 3, the two-copy model 59 and the best individual comparison 63. When the child inherited the more common copy these counts were 109, 113, 118 and 99 respectively. The two-copy model also nominated 34 of 143 simulated children who switched copies halfway through the window. The simulations demonstrate how a single consensus can lose a real signal. They cannot tell which historical children inherited a particular copy.

[Decisions](evidence/decisions.tsv) · [Reproduction and archive](REPRODUCE.md) · [Atlas design](../DESIGN.md)
