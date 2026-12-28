# Can separate stretches of DNA distinguish two family connections?

**Keeping track of which people support each stretch helped distinguish one connection from two.** When four simulated matches were divided equally between two groups, the search usually ranked that arrangement above four matches with just one group. Yet it found enough evidence to nominate both groups in only **6 of 512 searches**. A simpler method that kept the groups and used the strongest individual comparison at each stretch distinguished the arrangements about as well.

Imagine that two families each have evidence on four different chromosomes. At any one stretch, a previous screen identified two to four people who might match the same relative. Hide that relative's DNA. The [two-copy model](../copies/README.md) uses those people's observations to reconstruct possible patterns on the relative's two copies. At the next chromosome we start the copy assignments afresh. The family connection is what might recur.

We compared two ways to use the resulting eight scores. One adds the evidence across all eight stretches. The other keeps four scores per family and allows a single match to arise incidentally. For a person to rank highly as a possible link to both groups, the weaker of their two family scores must also be high. Each stretch spans eight centimorgans, a unit of genetic map distance.

## Four matches in two arrangements

We used public phased chromosomes to simulate three versions of the same person. In one version, the person shares two stretches with each group. In the others, the person shares all four stretches with the first group or all four with the second. The person keeps the same background DNA, observation gaps and sampling errors across versions. We know which copies were inserted.

Each of 512 simulated searches supplied two comparisons. How often did the version with two matches apiece score higher than its rival?

| Evidence retained | Correct choices | Reversals | Ties | Unsupported | Credit |
|---|---:|---:|---:|---:|---:|
| All eight scores added together | 478 | 450 | 0 | 96 | 51.4% |
| Half the stretches exchanged between groups | 473 | 453 | 6 | 92 | 51.0% |
| Strongest individual comparison per stretch, grouped | 696 | 209 | 23 | 96 | 73.8% |
| Two-copy scores added within each group | 707 | 209 | 12 | 96 | 74.3% |
| Two-copy scores with an allowance for incidental matches | 706 | 210 | 12 | 96 | 74.2% |

[Credit](evidence/discrimination.tsv) gives half a point for a tie or insufficient observations. The last method gained [22.9 percentage points](evidence/contrasts.tsv) over adding everything together (paired 95% interval 19.7 to 26.1 points). Against grouped individual comparisons it gained only 0.4 points (−2.2 to 2.9). The experiment supports retaining the grouping. It supplies little reason to prefer the more elaborate calculation within a group.

**Finding a person and explaining the match can favor different methods.** Against 20 outside candidates, adding all eight scores ranked the person with two matches apiece first in 246 of 512 searches. Requiring support on both routes ranked that person first in 170. At the [training cutoffs](evidence/cutoffs.tsv), the sum picked up 139 people with two matches apiece, but also 128 and 131 people with all four matches in just one group. The sum alone gave little indication of how the matches were distributed.

The two-route rule nominated both groups in [6 of 512 searches](evidence/simulation.tsv) with two matches apiece (1.2%, against a 25% requirement). It nominated one group in 80 and neither in 426. Across these outcomes, 48 people lacked sufficient observations to evaluate both groups. Even with all eight matches present, only 78 of 512 cleared the cutoff on both routes. No simulated background, single-group or isolated-match control cleared it on both. On removing the target, an outside candidate cleared the cutoff on at least one route in 39 of 512 searches (7.6%). Requiring both routes protected against mistakes at a considerable cost in missed connections.

## Which child belongs with which family?

We chose two children from the same named burial site, each with a different recorded parent. Using the parents' candidate intervals with other people, we selected four chromosomes for each parent. We held out both parents' DNA and both children's observations from the reconstruction. Then we compared the recorded assignment with the one obtained by exchanging the children.

The two-copy search chose the recorded assignment in [all 70 pairs](evidence/assignment.tsv). Exchanging half the stretches between families reduced that to 35. Counting the children's recorded contacts with contributors on other chromosomes gave 46 correct assignments, one reversal and 23 ties. The strongest individual comparison at each stretch, the highest local two-copy score for each child and family, and the simple sum within each family also got all 70 right. This task left little room to measure an advantage from combining stretches.

There were seven connected groups, with 53 pairs in the Carpathian migration cohort. Only one pair had no regional links from either child to any contributor. Each question offered exactly two assignments and guaranteed that one was recorded. The result gives limited evidence about searches for previously unknown relatives.

When the search could nominate either family, both or neither for each child independently, it nominated only the recorded family for 90 of 140 children, only the other family for one, both for one and neither for 48. After removing both children, the two-copy rule nominated someone in 5 of 70 cohort searches and 5 of 70 same-site searches (7.1% each). The corresponding counts were 9 and 9 for individual comparisons, and 8 and 11 for simple addition within families. Those people have unknown carrier status. These counts measure how often the search produces another lead.

## Can we find a person through a hidden relative?

Each [historical search](evidence/retrieval.tsv) ranked one held-out person against 20 others from the same cohort. In the first row the search could use four chromosomes associated with one parent. In the second it also had to reach across a missing generation. The last row required evidence through both parents on eight separate chromosomes.

| Person sought | Searches | Connected groups | First with two-copy recurrence | First with grouped individual scores | First with addition within groups | Two-copy nominations of target |
|---|---:|---:|---:|---:|---:|---:|
| Child through one parent | 162 | 28 | 136 | 132 | 138 | 113 |
| Grandchild through one grandparent | 46 | 6 | 22 | 25 | 25 | 8 |
| Child through both parents | 9 | 1 | 8 | 9 | 8 | 5 |

Among the 162 children, the mean reciprocal rank was 0.893 with the two-copy recurrence score. It was 0.849 for the strongest stretch alone, 0.834 for one consensus per stretch and 0.755 for counting stretches above a fixed cutoff. Eight of the 113 nominated children had no individual stretch above that local cutoff. With the child removed, the recurrence score nominated someone in 9 of 162 cohort searches (5.6%) and 5 of 161 eligible same-site searches (3.1%). Both were within the 8% limit.

Compared with individual searches combined across chromosomes, the two-copy model [improved rank for 21 children and lost ground for 18](evidence/comparisons.tsv). The gain in mean reciprocal rank was 0.014 (95% interval −0.042 to 0.079) and fell to −0.054 outside the largest cohort. Simple addition within the group gave 0.901, slightly ahead of the recurrence model. The [specified comparisons](evidence/decisions.tsv) support combining weak evidence over stopping at the strongest stretch or counting only clear matches. They leave the added value of the recurrence model open.

Among 23 grandchildren without a recorded regional pair to any contributor, nine ranked first and four cleared the cutoff. The grandparent and two-parent samples both fell short of the required 60 people and 12 groups. Every two-parent case came from the same connected group. These observations leave the usefulness of the search for more distant or multiple historical connections unresolved.

## What belongs in the atlas?

A researcher should be able to ask both who matches across several chromosomes and which proposed connections account for those matches. Keep the local evidence, its contributors and the proposed groupings available separately. The same observations can support a high rank for a person while leaving a second family connection uncertain. A shared group across chromosomes supplies no physical continuity between copies.

The historical tests used candidate intervals and pedigrees already selected in public studies. The simulations supplied the sharing patterns and used historical missingness. Neither establishes a new historical relationship or tells us which named ancestor supplied a stretch.

[Design and controls](DESIGN.md) · [Public inputs](inputs.tsv) · [Verification and reproduction](REPRODUCE.md)
