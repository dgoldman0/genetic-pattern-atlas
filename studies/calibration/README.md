# Calibrating the atlas across the autosomes

**A network helped predict inherited alleles in real families and find simulated carriers. It was unreliable at deciding whether sharing extended to both ends of an interval.** When a misleading candidate shared half the interval, 4.99% of the weighted network's nominations were wrong. When that candidate shared seven eighths, 48.23% were wrong. This distinction matters for an atlas. The same observations can support a local allele prediction while leaving the extent of sharing uncertain.

## What the search recovered

We imposed known sharing on phased public 1000 Genomes chromosomes. The historical data supplied missing-marker patterns from 11,503 people. We used separate historical masks and modern populations for fitting and testing. Each chromosome's cutoffs came from the other 21. We supplied the location and neighborhood, then looked for one full carrier among 20 candidates. [The design](DESIGN.md) fixed the scoring model, calibration policies and two comparisons.

The primary test covered 427 intervals on 22 autosomes. Two starting people supplied diploid genotypes at 10%, 20% or 30% of markers. Each group had five or ten genuine contributors including those two people, plus one misleading neighbor for every additional genuine contributor. The same 6,832 positive searches at three starting coverages yielded 20,496 positive observations. An equal number of control observations had no full carrier or an incorrect starting pair.

| Evidence | True carrier ranked first | Recovered after cutoff | Wrong nominations |
|---|---:|---:|---:|
| Starting pair | 56.47% | 2,028 (9.89%) | 110 / 2,138 (5.14%) |
| All neighbors treated as full carriers | 71.13% | 2,044 (9.97%) | 117 / 2,161 (5.41%) |
| Neighbors weighted by likely sharing | 75.95% | 5,120 (24.98%) | 269 / 5,389 (4.99%) |
| Same weighting with unrelated replacements | 34.25% | 440 (2.15%) | 31 / 471 (6.58%) |

The [weighted model gained](outputs/paired.tsv) 3,158 correct recoveries and lost 66 against the starting pair, a net 15.09 percentage points. It gained 3,077 and lost one against equal pooling, a net 15.01 points. Paired [95% intervals](outputs/uncertainty.tsv) from resampling whole chromosomes were 14.08–15.95 and 14.03–15.84 points respectively. They condition on this calibration and these recurring donors.

**Both gains exceeded ten points. Both primary comparisons missed the complete rule.** The [decision](outputs/decision.tsv) required each method in a comparison to stay within 5% wrong nominations. Both baselines exceeded that limit. The joint model itself met it by less than one nomination. Its conditional 95% interval was 4.29–5.75%. Under the original pilot calibration rule its error fraction was 273 of 5,448 (5.01%). The added statistical margin reduced that to 269 of 5,389, at a cost of 55 correct recoveries.

The 15-point gains include differences in how often a method could establish a cutoff. At 20% starting coverage, weighting qualified for a cutoff in all 44 chromosome and group-size combinations. Equal pooling qualified in two. The improvement in first-place ranking over pooling was 4.82 points. This helps explain why the accepted counts differ by much more than the rankings do.

## Which conditions mattered?

| Starting markers observed | Joint recovery | Wrong joint nominations |
|---|---:|---:|
| 10% | 0 / 6,832 | No calls |
| 20% | 1,868 / 6,832 (27.34%) | 103 / 1,971 (5.23%) |
| 30% | 3,252 / 6,832 (47.60%) | 166 / 3,418 (4.86%) |
| 65% reference | 4,549 / 6,832 (66.58%) | 200 / 4,749 (4.21%) |

At 30% starting coverage with ten genuine contributors, all three methods stayed below 5% errors. Weighting recovered 52.63% of carriers against 28.86% for pooling and 23.74% for the pair. This is one group within the [full table](outputs/performance.tsv). Across the four test populations the weighted error fraction ranged from 3.70% to 6.37%.

The marker availability of the person being sought also mattered. In a [descriptive check after scoring](DIAGNOSTICS.md), the weighted search [recovered](evidence/diagnostics/coverage.tsv) none of 2,739 positive cases below 10% candidate coverage. It recovered 207 of 3,585 at 10% to below 30%, 1,993 of 6,972 at 30% to below 65%, and 2,920 of 7,152 at 65% or more. Another 48 cases had no visible markers on the grid. The hidden carriers supplied observations at 47.80% of all visible positions in aggregate. Uniform 25% observation gave 3.64% recovery. Uniform 55% gave 43.28% with a lower allele error rate. These comparisons change the amount of data as well as the missingness pattern.

### Mistaking a long partial match for a complete one

In the main test, 103 wrong nominations occurred with a full target present, 74 with no target and 92 with a broken starting pair. Of all 269 errors, 73 named the half-sharing candidate. Extending that candidate's shared region from four to seven blocks raised the error count to 4,122 of 8,547 nominations. The long partial match accounted for 3,949 of those errors. The unshared terminal block can itself be hidden by the prediction test. Even a high score for the visible markers then gives little information about that endpoint. The experiment tests one such competitor in every search. Its frequency in historical data is unknown.

A second limit concerns how often a real target exists. If only 5% of searches contained one, holding the original rates of correct and incorrect calls within each scenario fixed would put **38.88% of weighted nominations in error**. The separate rule calibrated for that mixture produced no primary nominations. Neither figure estimates historical prevalence.

## What the family data checked

In each quartet we withheld one parent. We also hid one child's genotype in two blocks, giving the model the other child's sampled alleles as evidence. Where the visible parent carried two different alleles and the withheld parent carried two identical ones, the hidden child's genotype could reveal which allele the visible parent transmitted. Each row below combines both parental directions and both choices of child. Error is mean squared probability error, averaged first within each evaluable window. Lower is better.

| Public family data | Informative marker observations | Pair error | Pooled error | Weighted error | Reduction over pooling |
|---|---:|---:|---:|---:|---:|
| Karasuk-3, direct diploid calls, 22 autosomes | 79,497 | 0.25210 | 0.31764 | 0.21240 | 33.13% |
| Västerhus, imputed calls, chromosomes 14 and 22 | 6,846 | 0.25140 | 0.28453 | 0.22987 | 19.21% |
| Five modern families, chromosomes 20–22 | 27,258 | 0.25270 | 0.32722 | 0.20435 | 37.55% |

In Karasuk-3 the model improved on the starting pair by 15.75%. The [transversion check](evidence/family/prediction.tsv) also favored weighting. We excluded 581 incompatible Karasuk-3 observations and two modern ones. The imputed Swedish checks use inferred genotypes, and related views reuse families and markers. These counts measure opportunities to check a transmission. They cannot be read as independent families.

The [three-generation test](evidence/family/ranking.tsv) asked a different question. In 75 windows where withheld evidence supported transmission to a grandchild, weighting nominated that grandchild in 24 windows, pooling in 25 and the pair alone in 20. None made a call in the 70 windows supporting the opposite inheritance. Weighting also nominated the grandchild in one mixed and two sparse windows. Four windows contained contradictions. These small, related samples give no clear search advantage over pooling.

## How much confidence to place in an allele

In the simulated searches, weighting [reduced prediction error](outputs/predictions.tsv) by 14.61% over pooling, with a conditional 95% interval of 14.25–14.89%. At sites missing in both starting genomes the reduction was 13.32%. Of 20,496 positive views, 63 had no held-out markers and contributed only to the search results.

The [post-test probability check](evidence/diagnostics/confidence.tsv) shows why family predictions still need qualification. In the largest Karasuk-3 confidence bin, 31,858 predictions averaged 72.40% confidence and 66.59% were correct. For the 96 predictions at 95% confidence or higher, the mean was 96.53% and 84 were correct (87.50%). Simulation in that highest bin gave 98.85% stated and 98.86% observed. The simulations include many ordinary sites while the family assessment deliberately selects heterozygous parental sites. An atlas should retain the observations, alternative copies and uncertainty separately. A probability alone cannot confirm the boundaries or identity of a historical carrier.

[Reproduction and provenance](REPRODUCE.md) · [Design](DESIGN.md) · [Atlas overview](../README.md)
