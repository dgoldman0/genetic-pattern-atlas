# Which pieces travel together across a gap?

**The left side helped predict the right in all 33 historical sibling trios.** Carrying each sibling's link to the person being tested separately gave nearly the same prediction error as carrying the two links jointly. In simulations with known local patterns, four children often let us work out which pieces their parent carried together. The model could also make confident choices when we broke the connection between the two sides.

## What can one sibling tell us about another?

Imagine three siblings with incomplete DNA records. On the left of a gap, one sibling may resemble a sister more closely than a brother. If that sibling has no observations on the right, how much should we rely on the sister? Each parent could have passed the same copy to two children, and a change of copy could alter the answer along the chromosome.

We selected one person to predict in each trio of recorded full siblings. We kept the other two siblings' observations on both sides of a 12-centimorgan (cM) gap. The person being tested supplied observations only on the left. Each flank spanned 8 cM. Nobody supplied evidence from the middle. We asked for the probability of the allele recorded on the right at each eligible marker.

For each parent, each of the other two siblings could have received the same copy as the person being tested or the opposite copy. That gives four possibilities for each sibling and **16 combinations** for the trio. The [joint calculation](paths.py) kept a probability for each combination, allowing switches along both flanks and across the gap.

The closest comparison used exactly the same fit on the left. At the far edge of the gap, we retained each sibling's four probabilities and formed the 16 combinations by treating the two links as independent. Both methods then used the same observations on the right. This tests the value of carrying the dependence between the links across the gap. It leaves the joint calculations within each flank intact.

| Comparison with the joint calculation | Mean squared probability error | Relative error reduction with joint calculation | 95% interval | Trios improved / worse |
|---|---:|---:|---:|---:|
| Start afresh on the right | 0.144837 | 0.761% | 0.638% to 0.883% | 33 / 0 |
| Exchange the two siblings at the gap | 0.145459 | 1.185% | 0.926% to 1.445% | 33 / 0 |
| Carry each link separately | 0.143712 | −0.016% | −0.040% to 0.002% | 12 / 21 |
| Use the sibling with higher expected sharing | 0.148655 | 3.309% | 2.771% to 4.044% | 33 / 0 |
| Average the two individual predictions | 0.147872 | 2.798% | 2.356% to 3.407% | 33 / 0 |

The joint error was **0.143736**. We averaged within each trio and then equally across trios. For the [intervals](evidence/historical.tsv) we resampled the 23 groups connected by family relationships or candidate matches. Among the 15 trios outside the largest cohort, carrying information across the gap reduced error by 0.771% compared with starting afresh. Keeping both links jointly increased error by 0.013% compared with carrying them separately. Across all 33 trios, the interval for the gain over separate links includes zero and excludes the [specified 0.1% gain](DESIGN.md#prediction-in-historical-sibling-groups).

The [coverage census](evidence/coverage.tsv) includes 449,279 scored draws in 3,639 of 3,795 windows across ten cohorts. All methods abstained in 156 windows for lack of observations. These are repeated measurements from 33 trios. The families were already identified, their historical transmissions are unknown, and a missing middle gives no evidence that they shared a particular haplotype there.

## Which left and right patterns were on the same copy?

In the [two possible arrangements](../DESIGN.md#which-extensions-travel-together), a parent carries A and B on the left and C and D on the right. Either A travels with C or A travels with D. We supplied those four local patterns from phased public 1000 Genomes chromosomes and concealed their pairing. We simulated transmissions across a 12 cM gap, sampled one allele at a time and removed observations according to historical coverage. This isolates the pairing problem. Reconstructing the four local patterns from scratch would introduce another source of error.

With 16 cM available on each side, moving from one child to four reduced the squared probability error for the pairing by **69.0%** (95% interval 65.2% to 72.8%). It improved 1,913 trials and worsened 199. We then gave the model only the left side of a fifth child. Predicting which right pattern that child inherited reduced error by **39.8%** (35.9% to 43.9%) against equal odds. The prediction improved in 1,665 trials, worsened in 435 and tied in 12. These [paired comparisons](evidence/simulation.tsv) resample whole chromosomes.

| Evidence on each side | Children used to infer pairing | Correct choices | Wrong choices | No choice | Choices with hidden breaks |
|---|---:|---:|---:|---:|---:|
| 2 cM | 4 | 417 | 5 | 1,690 | 196 |
| 8 cM | 4 | 1,516 | 18 | 578 | 960 |
| 16 cM | 1 | 0 | 0 | 2,112 | 0 |
| 16 cM | 2 | 1,050 | 36 | 1,026 | 783 |
| 16 cM | 4 | 1,602 | 18 | 492 | 1,085 |

Each row uses the same 2,112 simulations. A choice requires a model probability of at least 0.90. With four children and 16 cM on each side, 18 of 1,620 choices were wrong (1.11%). Each arrangement contributed nine errors. A single child favored the correct pairing 80.9% of the time with half credit for ties. Even perfectly identified ends in that child leave a chance of switching copies across the gap. Under the [specified switch model](DESIGN.md), this limits one child's support to about 88.6%. The [full table](evidence/pairings.tsv) covers all nine combinations of length and child count. The widths describe how much evidence the model received. Locating a boundary would require a separate test.

### When can a confident pairing be misleading?

When we gave the left and right observations to separate children, the model returned equal odds in all 19,008 comparisons. Each side could be interpreted locally, but no child's observations connected them.

In the last column we instead randomized the right pattern labels independently for each child and let the model assume a consistent connection. With four children and the longest flanks, it still made a confident choice in **1,085 of 2,112 trials (51.4%)**. Chance agreement among a few apparent transmissions can support a convincing pairing under a false assumption. This stress test measures vulnerability to a broken connection. It cannot estimate how often that happens in historical data.

The [decisions](evidence/decisions.tsv) support carrying evidence across a gap in these families and recovering known pairings under the simulated transmissions. The historical predictions showed no measurable gain from keeping the links jointly across the gap. A claim that two extensions belong on the same historical copy still needs evidence connecting them. Neither test estimates the position of a crossover or measures discovery of new carriers.

[Study design](DESIGN.md) · [Reproduction and archive](REPRODUCE.md) · [Atlas design](../DESIGN.md)
