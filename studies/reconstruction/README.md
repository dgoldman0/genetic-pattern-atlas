# Can two people help predict a missing parental allele?

Where a parent's DNA record had gaps, we used observations from two other people to estimate what the parent might have passed on. We then predicted the allele recorded in a child whose DNA had played no part in fitting the reconstruction.

**The joint reconstruction reduced prediction error by 0.70% compared with using one contributor and by 0.63% compared with pooling two predictions.** Both gains fell below the 1% target. Only 49 of 83 children had enough usable observations, leaving all three [historical comparisons unresolved](evidence/decisions.tsv) under the [pilot design](DESIGN.md).

## What did the second contributor add?

Suppose one contributor shares a copy with the parent on the left of a gap and another shares a copy on the right. To combine their observations we need to allow for the possibility that they share different copies with the parent. We estimated the probabilities of 16 possible arrangements over 24 centimorgans (cM). Sharing could change every 1 cM. We then held that reconstruction fixed and used the child's two outer 8 cM stretches to estimate which copy the child received in the middle.

The single-contributor method used the person who covered more of the parent's missing central markers. Equal pooling gave each contributor a separate prediction with the same access to the flanks, then averaged the available predictions. The joint method estimated both contributors' connections to the parent and to each other at once. Among the 3,065 scored observations, both contributors supplied a call at 1,602. The second person covered 378 positions that the chosen single contributor missed.

We scored the probability of the child's recorded allele. The joint method's mean squared probability error was **0.15121**, averaging first within each child. Each row gives the relative decrease from another method's error to that value. Positive numbers favor the joint method.

| Comparison | Other method's error | Reduction | 95% interval | Children improved / worse |
|---|---:|---:|---:|---:|
| Single contributor | 0.15228 | 0.70% | −0.31% to 1.17% | 26 / 23 |
| Equal pooling | 0.15217 | 0.63% | 0.14% to 1.29% | 31 / 18 |
| Cohort allele frequencies | 0.15749 | 3.99% | 2.13% to 7.43% | 35 / 14 |

The [paired intervals](evidence/comparisons.tsv) resample the 11 connected groups. Two groups alone accounted for 28 children. Of the 49 children, 41 came from the Carpathian migration cohort. Among the other eight children the joint method **increased** error by 0.57% against one contributor and reduced it by 0.90% against pooling. We required at least 60 children in 12 groups, including ten children outside that cohort.

Two further comparisons help explain the small gains. Against a simple average of the available alleles adjusted for one shared copy, the reduction was 1.74%. Against the same joint reconstruction without the child's flanks, it was 0.56%. Much of the advantage over population frequencies was already available from one contributor. In the [highest confidence bin](evidence/confidence.tsv), 761 joint predictions averaged 93.06% confidence and 94.09% agreement with the recorded draw. Even a correct prediction can come from the other parent's allele.

## Where did coverage run out?

The expanded records changed which regions we could examine. Across 2,578 previously benchmarked pairs, the selected windows alone gave one triple with at least 8 cM in common across all three pairs. Using all candidate intervals gave [1,453 such triples](evidence/intervals.tsv). Of these, 1,183 passed review and identity checks and shared at least 24 cM of candidate coverage. At the 8 cM threshold we also found 534 groups of four with overlapping candidates for all six pairs, up from zero with selected windows alone. These counts describe where we could look for a common copy. They leave open whether anyone carries it throughout the region.

One region per potential test child gave [131 preliminary choices](evidence/roster.tsv). One failed cohort matching. We removed 47 children who contributed to other reconstructions. The remaining 83 children had **11,003** recorded central observations where their selected parent had none.

| Eligibility step | Child observations remaining | Reason for loss |
|---|---:|---|
| At least one additional contributor observed | 8,469 | Neither contributor covered 2,534 positions. |
| Reference frequency between 5% and 95% | 3,439 | At 5,030 positions one allele was too rare in the reference group. All met the minimum reference count. |
| Enough observations in the center and on both sides | 3,065 | Each of the 34 excluded children had fewer than 20 eligible central observations. Two also lacked sufficient flank coverage. |

The [coverage counts](evidence/coverage.tsv) show why finding more overlaps alone may yield little additional evidence. The frequency screen removed 59.4% of the covered observations. Retaining rare alleles would change the prediction task and the population comparison. This pilot leaves their value open.

A subsequent [identity audit](IDENTITY.md) found no held records among the children, parents or additional contributors. Two held profiles were eligible for the original Carpathian frequency reference. The new input check excludes them from future fits. The results here retain the original frequencies.

## What can we tell when inheritance is known?

The [simulation controls](evidence/simulated.tsv) used the 49 supported observation patterns with four simulated families per pattern in each scenario. Only here could we check the transmitted allele directly. The two reductions below compare the joint reconstruction with population frequencies.

| Imposed sharing | Reduction for true transmission | Reduction for child's recorded draw |
|---|---:|---:|
| One copy common to all three people | 8.72% | 1.93% |
| Different copy for each pair | 11.55% | 2.59% |
| Contributors sharing opposite parental copies | 10.80% | 2.43% |
| One contributor stops sharing near the end | 7.76% | 1.96% |
| Inheritance switches between opposite copies | 7.96% | 1.78% |
| Neither contributor shares a copy | −0.50% | −0.09% |

The model gave the [star](../DESIGN.md#three-matches-two-explanations) more probability than the triangle in 145 of 196 simulated stars. It preferred the triangle in 149 of 196 simulated triangles. Across all 16 possibilities, the true configuration received only about 31% of the probability on average in each case. A useful allele prediction can coexist with substantial uncertainty about who shares which copy.

Both transmission checks and the unrelated control passed. The simulations impose sharing on independent markers and reuse the selected intervals and observation masks. The historical records reflect earlier family and interval screens. Neither exercise establishes a new historical match, a continuous phased sequence or a confirmed boundary.

[Design and decision rules](DESIGN.md) · [Reproduction and archive retrieval](REPRODUCE.md) · [Genetic Pattern Atlas](../README.md)
