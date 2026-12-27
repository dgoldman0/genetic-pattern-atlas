# What can an atlas learn by following people across chromosomes?

**The strongest use for the atlas is to rank people for review at a known location.** In a historical search given only the chromosome, the recorded partner ranked among the first ten in 81.93% of cases. The partner and the recorded stretch of DNA appeared together in just 16.25%. Evidence from other chromosomes helped identify people. The local marker score determined where to look.

The [simulation](DESIGN.md) gives us the true copies. The [public family comparison](#what-did-parents-pass-on) checks predictions against observed transmissions. Two historical searches test whether the toolkit can recover [the partner at a known location](#can-the-toolkit-retrieve-an-existing-partner) and [both the partner and location](#what-if-only-the-chromosome-is-known). These are separate components. The full six-copy model has been evaluated with simulated inheritance, while the historical searches combine a marker score with evidence from the recorded network.

## What changed in the atlas?

Consider three starting pairs. For each parent the child received one of two copies at a marker. Another person might have inherited a copy from each of two groups. If we count their single observed allele in favor of both, we exaggerate the evidence. The [model](paths.py) instead considers 19 possibilities together, including no contribution, six single contributions and twelve ways to contribute one copy from each of two groups.

The model follows those possibilities through three adjacent segments of eight centimorgans (cM) each. A switch in either transmission can change which copy matches. At a new chromosome, both parental copies are equally plausible again. Only the evidence about which groups recur in that person carries over. The atlas estimates probabilities at observed marker positions. It does not assemble continuous, phased chromosome sequences.

We simulated 24 training networks and 32 test networks on public phased chromosomes. Each network has three starting pairs, 15 possible contributors and 20 candidates, with new transmissions on all 22 autosomes. Candidates supply no evidence for the templates. We drew each sparse person's observation pattern from the historical panel and sampled the starting genotypes at 20% of markers. In the primary test each assigned group contributed on 65% of chromosomes on average. This deliberately gives relationships room to recur. The same test networks also supplied the controls.

## What did parents pass on?

The model predicted which of two different alleles a parent transmitted to a child. We hid the other parent and the child's answer, and allowed a sibling to contribute a single observed allele. Each method saw the [same held-out blocks](evidence/family/windows.tsv) as in the earlier family test.

| Public family observations | Informative marker observations | Previous local model | New model over 8 cM | Whole chromosome | All chromosomes |
|---|---:|---:|---:|---:|---:|
| Karasuk-3, direct ancient calls | 79,497 | 68.31% | 69.72% | 70.87% | 70.87% |
| Västerhus, imputed ancient calls | 6,846 | 66.18% | 68.78% | 68.84% | 68.84% |
| Five modern families | 27,258 | 70.10% | 71.32% | 72.24% | 72.24% |

In Karasuk-3 the model made 2,034 more correct allele choices than the previous local model, including 915 gained by carrying the paths beyond 8 cM. Adding other chromosomes gave no further correct choices in these [family comparisons](evidence/family/summary.tsv). This is consistent with a sibling already supplying strong evidence of membership on that chromosome. Each family here provides one neighbor and one group at a time. The one directly genotyped ancient family contributes many related observations across both parental and child directions. As before, 581 incompatible Karasuk-3 observations and two modern ones were excluded. Tied choices receive half credit.

The simulation also tests positions missing in **both** starting genomes. Across 1,505,398 such assessments, the [allele accuracy](evidence/outputs/prediction.tsv) rose from 78.16% with the previous method to 81.15% using adjacent segments and 81.25% with cross-chromosome tracking. The latter reduced mean squared probability error by 14.65% against the previous method and by only 0.43% against the chromosome model. The [decision](evidence/outputs/decisions.tsv) required 10% and 5% respectively.

## Can we find every carrier of a copy?

A search can have several correct answers or none. In 6,336 group windows there were 5,226 true person–group matches and 2,457 windows without any full carrier. We counted each of the 20 candidates separately for each group and window. A match required the same transmitted copy through all eight blocks. The earlier [autosomal benchmark](../calibration/README.md) allowed at most one correct nomination per search, so the recovery percentages across studies answer different questions.

| Model on the recurring networks | True matches found | Recovery | Wrong among calls | Correct in top 3,000 |
|---|---:|---:|---:|---:|
| Previous local model | 0 | 0% | No cutoff | 1,908 |
| Three groups over 8 cM | 633 | 12.11% | 6.50% | 2,510 |
| Three groups over 24 cM | 2,786 | 53.31% | 5.24% | 2,841 |
| One group at a time across chromosomes | 2,600 | 49.75% | 4.62% | 2,846 |
| Three groups across chromosomes | 3,012 | 57.63% | 4.77% | 2,866 |
| Same templates, candidates new to the atlas | 2,829 | 54.13% | 5.07% | 2,848 |
| Other chromosomes assigned to different people | 2,414 | 46.19% | 5.59% | 2,787 |

The first three numeric columns use separate [training cutoffs](evidence/train/cutoffs.tsv). The previous model could rank candidates but found no qualifying cutoff. The joint model made 151 errors in 3,163 calls. Resampling entire networks gave a conditional 95% interval of 4.00–5.66% for its error fraction. Two of four [test populations](evidence/outputs/populations.tsv) exceeded 5% individually. Both primary discovery comparisons remain unresolved under the rule requiring both methods to make calls and stay within 5% errors.

Adding identity across chromosomes gained 253 correct calls and lost 27 relative to chromosome tracking, a [net 4.32 percentage points](evidence/outputs/comparisons.tsv) with a conditional 95% interval of 3.49–5.24 points. This fell short of ten points. Some of that difference reflects how many calls each model made. At an [equal review budget](evidence/budgets.tsv) of 3,000 highest scores across all test networks, the joint model found 25 more true matches than the chromosome model. This last column and the error intervals are post-test diagnostics. The budget comparison does not impose an error threshold.

**Recognizing two groups is easier than proving two transmissions.** Among 1,780 contributor observations known to involve two groups, the model ranked both correct groups first in 1,778 cases. Chromosome tracking alone got 1,708, while independent cross-chromosome fits got 1,777. The gain over chromosome tracking was 3.93 points and the gain over scrambled identities was 13.37 points. Only the latter cleared the ten-point criterion. Among 474 candidate windows carrying both full transmitted copies, the model nominated both in 230, compared with 207 for chromosome tracking.

### Where tracking failed

| Test condition | Chromosome recovery | All-chromosome recovery | Wrong among all-chromosome calls |
|---|---:|---:|---:|
| Recurring groups | 53.31% | 57.63% | 4.77% |
| A contribution on 15% of chromosomes | 34.62% | 26.30% | 4.01% |
| New group assignments on each chromosome | 53.54% | 44.42% | 3.97% |
| Recurring groups with three near matches | 53.31% | 57.63% | 48.54% |

All [controls](evidence/outputs/search.tsv) used the original cutoffs. In the sparse setting, history cost 113 correct calls and gained seven. In the turnover setting it cost 511 and gained 15. In the last test each group had a competitor carrying the opposite copy for just one terminal block. The model made 2,841 errors in 5,853 calls. Evidence elsewhere can identify the right group and leave the final block unobserved. The prevalence of such competitors in historical data is unknown.

## Can the toolkit retrieve an existing partner?

The [Discovery inventory](evidence/registry.tsv) contains 3,636 distinct pairs on the standard GRCh37 map. Only 149 appear on more than one chromosome. Among the 3,487 remaining pairs, 1,959 had a common contact after hiding the entire chromosome of their match. A contact can link two people through different chromosomes. This supplies a reason to compare them, with no assertion that the contact carried the target copy.

The [supplementary marker test](RETRIEVAL.md) used the public Study 63 panel and Discovery's backward snowball scoring function. Starting with one person and the central 8 cM of the pair's longest recorded segment, we ranked everyone else in that person's cohort using transversions. We then added fixed bonuses for previous matches and for common contacts elsewhere. We withheld all links on the searched chromosome. Of 3,636 pairs, 392 lacked an exact identity match in the older panel, 552 lacked a common owning cohort and two had too few candidates. Each of 2,690 included pairs supplied both directions. Across 6,167,474 candidate comparisons, 5,290,873 had sufficient markers.

For pairs recorded on only one chromosome, how often did the partner appear among the first ten?

| Candidate pool | Directed searches | Markers alone | Markers and contacts | Both network bonuses | Shuffled bonuses |
|---|---:|---:|---:|---:|---:|
| Whole cohort | 5,306 | 55.62% | 68.62% | 67.92% | 55.75% |
| Whole cohort, excluding the largest cohort | 2,480 | 64.19% | 70.20% | 70.12% | 64.85% |
| Same named site only | 3,656 | 72.62% | 82.47% | 81.81% | 70.99% |
| Same site, excluding the largest cohort | 1,000 | 86.20% | 87.00% | 87.00% | 86.09% |
| Other named sites only | 232 | 56.03% | 60.78% | 60.78% | 56.20% |

The combined [cohort search](evidence/retrieval/retrieval.tsv) put 661 additional partners in the first ten and lost eight, a net gain of 12.31 points. Removing the Carpathian migration cohort left 5.93 points. Both conditions of the supplementary retrieval test passed. Previous direct matches alone slightly reduced recovery here because only competitors could have them. Common contacts accounted for the gain.

The last three rows are a [post-test check](LOCALITY.md) prompted by the 5,074 searches in which both people had the same site label. Restricting the pool left fewer than 20 candidates for 1,418 of those searches. In the remaining 54 sites, the combined [within-site gain](evidence/locality/locality.tsv) was 9.19 points when weighting each search equally, but 1.20 points when weighting each site equally. The latter's conditional 95% interval from resampling whole sites was 0.34–2.14 points. Without the largest cohort, the within-site gain was just eight additional recoveries in 1,000 searches. Across sites the gain was 11 recoveries from 116 pairs searched in both directions.

## What if only the chromosome is known?

The [blind search](BLIND.md) puts the location itself to the test. We supplied the origin and chromosome for the same 5,306 single-chromosome questions. For each person in the candidate pool, the toolkit scored 8 cM windows at 4 cM steps and kept the highest-scoring one. The recorded partner contributed a successful recovery only if that person ranked in the first ten and the chosen window overlapped the recorded interval by at least 4 cM with physical marker support. The [4,051 distinct searches](evidence/blind/scans.tsv) evaluated 208,166,651 eligible candidate windows. Some origins had several recorded partners on the same chromosome.

| How people were ranked | Partner in first ten | Partner and location | Joint recovery |
|---|---:|---:|---:|
| Random order among scorable people, same window selection | 85.8 expected | 18.2 expected | 0.34% |
| Markers alone | 3,742 | 748 | 14.10% |
| Markers and past direct matches | 3,648 | 732 | 13.80% |
| Markers and common contacts | 4,409 | 871 | 16.42% |
| Markers and both network bonuses | 4,347 | 862 | 16.25% |

The [combined ranking](evidence/blind/summary.tsv) gained 121 joint recoveries and lost seven against markers alone. Its 2.15-point gain fell short of five points. Removing the largest cohort left a 1.09-point gain. Among the 232 directed cross-site questions it recovered 70 partners at the recorded location, compared with 66 using markers alone.

For just 1,018 of 5,306 questions (19.19%), the strongest marker window for the recorded partner covered the recorded location. Even perfect ranking of people could reach only that fraction under this one-window rule. A different peak could reflect background similarity, a second unrecorded match or insufficient information at the target. This test cannot distinguish those explanations. The bonuses are constant along a chromosome and therefore cannot move a peak.

Both historical exercises use links already selected for the registry and some of the same markers used to record them. They assume the chromosome contains a recorded match. Neither measures the chance that a new nomination is genuine. The results favor using common contacts to prioritize people at a known interval and retaining separate evidence for the position, transmitted copy and endpoints.

[Study design](DESIGN.md) · [Historical retrieval](RETRIEVAL.md) · [Blind scan](BLIND.md) · [Reproduction, provenance and runtime](REPRODUCE.md)
