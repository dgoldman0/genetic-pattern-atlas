# How long can an autosomal pattern retain distinguishable branches?

**Proposed follow-up to [pattern biographies](PATTERN_QUESTIONS.md#1-haplotype-biographies-across-time).** The earlier observations motivated this design. The new study has yet to run. The windows, minimum counts and decision rules below are proposals to freeze before scoring.

## The question

Suppose two variants of a pattern share a core. One also carries a particular group of alleles on its left flank. The other carries a different group on its right. A thousand years later, does knowing which variant is present still predict alleles elsewhere in the pattern? How far through time can we follow **both distinctions within the same core** as the surrounding DNA changes?

This is the useful part of the Y-chromosome haplogroup analogy. An older set of markers could support a classification into more specific, persistent branches. A local autosomal segment can also acquire new combinations through recombination. Across chromosomes, a shared association can recur when the mixture of ancestries recurs. We will compare these explanations explicitly. The primary result concerns the lifetime of a predictive classification. Establishing how the branches arose requires additional evidence.

## Two starting observations

* **Persistence.** The [biographies audit](BIOGRAPHIES.md#biographical-archetypes-3204-eligible-rare-haplotypes) found that 1,092 of 1,386 West Eurasian nominations met its replication rule for persistence. For the 13-marker chromosome 10 pattern `rcl_c0320066f77f841e:h1`, the estimated frequency exceeded 1% in every one of eight West Eurasian periods in the held-out sample. The 70 probable carriers spanning about 8,900 years came from the worldwide held-out sample. A posterior probability of at least 0.8 qualified a carrier. Sparse calls leave the phase and completeness of each copy uncertain.
* **Differentiation.** In the [hierarchy audit](HIERARCHICAL.md), three West Eurasian patterns contain the six-chromosome Carpathian core. Intersecting their exact local identifiers gives eleven common constituents. Two combinations add one constituent each, on chromosome 20 or 21. The third adds four, on chromosomes 8, 12, 14 and 15. All three registered only in the first millennium CE. The ancestry-adjusted analyses favored the background model for the two smaller combinations and abstained for the third. The eleven-member intersection has no separate score in that graph.

These are exploratory examples. The first leaves branching open. The second leaves even the lifetime of the proposed common core open. In particular, an algorithmic split of a whole into complementary parts answers a different question from whether two variants **each retain the same core**.

## What counts as a branch?

The unit of analysis is one core, its two proposed variants and a specified time interval. Write the variants as `C+A` and `C+B`. Each must contain the same alleles at the same core markers. Each must also carry distinguishable information outside the core. Keep the core alone, both extensions together, extensions without the core, alternative copy assignments and unresolved observations in the comparison. A pair of extensions on opposite copies of a chromosome is compatible with two different variants in the same individual.

| Scale | Candidate search | Interpretation |
|---|---|---|
| Local, primary | Rediscover rare-marker clusters in intervals of 0.9 centimorgans. Compare the results with all 3,131 archived clusters, including the 73 previously fitted with two rare profiles. | Can the same local core support two durable variants? |
| Longer linked combinations | Extend either side through the atlas's adjacent short templates and 935 local combinations, up to 2.5 centimorgans in total. | Does the core retain its distinctions when its outer markers change partners? |
| Across chromosomes | Repeat the shared-core and extension search on the [hierarchy inputs](HIERARCHICAL_DESIGN.md), retaining multiple memberships. Score each intersection on its own. | Can a set of associations sustain a useful classification even when its constituents segregate separately? |

Search the full eligible pool at each scale. Treat the 1,092 previously replicated patterns as a descriptive stratum. Selecting on that replication would favor apparent longevity. Within each scale merge duplicate allele sets, group overlapping tests by shared constituent and report the number of distinct cores as well as the number of proposed splits.

## Observations and time

Use the frozen public [catalog and verified bundle](../OPERATIONS.md) identified below. Reproduce the identity exclusions, family partition, genetic map, allele orientation, assay and damage rules. Use the [biographies](BIOGRAPHIES_DESIGN.md) regional assignments and the [evolution audit](EVOLUTION_DESIGN.md) masks on chromosome 6 (25–35 megabases) and chromosome 8 (7–13 megabases). Record marker coordinates, eligibility and file digests before fitting. Stop on a mismatch.

The primary comparison is in West Eurasia, with a minimum separation of **1,000 years** between the end of the first sampling window and the start of the last. Use 500-year endpoint windows on a fixed calendar grid from 8000 BCE to 2000 CE, stepping by 500 years wherever both endpoints fit. For example, compare 2000–1500 BCE with 500 BCE to the start of the Common Era, checking the intervening millennium separately. Use the atlas year coordinates with the upper endpoint excluded. Earlier observations supply context.

Repeat at separations of 500, 2,000, 4,000 and 8,000 years where coverage permits. Divide long intervening periods into blocks of at most 1,000 years. Report the duration between endpoints, which intervening blocks support each variant and the longest gap. If only the endpoints agree, report recurrence across a gap. Record the oldest observation separately from any estimate of origin. Repeat with dates drawn from the available dating distributions and with boundary-uncertain samples omitted. Report the global comparison separately because it includes West Eurasia.

## Keep selection and testing separate

1. **Reserve families and sites.** Use the reference partition for marker eligibility and background frequencies. Use one representative from each of the 1,853 `fit` families for testing. Divide test sites into five folds, keeping related families together. For each fold remove every overlapping site and family from the 8,273 catalog observations. Allocate the remaining groups to discovery and calibration in a two-to-one ratio, balancing region, assay and period. Record assignments and seeds before fitting.
2. **Reserve markers.** Use the reference marker map to tile autosomes in 0.9-centimorgan intervals with a second grid offset by half a window. Partition each interval in map order into three contiguous blocks of as nearly equal marker count as possible. Rotate the hidden block. Omit its calls from discovery, branch assignment, covariates and all derived predictors. Reconstruct the search inside each interval from eligible visible markers. The full catalog informed the archived boundaries, so report recovery of the 3,131 original clusters separately from this blind search.
3. **Learn the distinction.** In the first window, compare one and two rare profiles plus background using the [recognition audit's](RECOGNITION_DESIGN.md) two-copy model and Bayesian information criterion. For a two-profile nomination, require at least two visible core markers with fitted minor-allele probabilities of 0.8 or greater in both profiles. Require a different marker for each extension with probability at least 0.8 in that profile and at most 0.2 in the other. Keep ambiguous markers in the likelihood. Only the early calibration groups supply the mapping from visible profiles to hidden targets.
4. **Test transfer.** Freeze the definitions. Predict the first, intervening and last windows in the withheld sites. Align variants across folds using their visible marker identities, allowing a swap of labels. Require compatible assignments in at least two rotations with common diagnostic markers. Report incompatible or unalignable assignments separately. Pool out-of-fold scores, counting each observed target once per family and candidate. The broader 3,915-family sample includes `fit` and reference families and supplies a sensitivity check. Earlier audits have examined both panels. Label this internal validation. Reserve confirmation for disjoint public observations outside the original search and its reference panel.

## Prediction and competing histories

Integrate over the two chromosome copies and leave missing calls unscored. Keep the branch profiles fixed over time. Estimate changes in their prevalence from visible markers in the corresponding non-test groups. Give every comparison the same markers and calibration data.

Compare four alternatives. The background model uses ancestry, geography, assay, coverage and individual marker frequencies. The second adds the shared core alone. The third fits local pairwise associations without assigning branches. The fourth allows recombination, exchange of flanks and repeated assembly on different backgrounds. Freeze model specifications, fitting tolerances and tie rules on the synthetic development set.

Estimate ancestry from markers outside the tested chromosome. For associations across chromosomes, exclude all tested chromosomes from the ancestry estimate or flag that comparison as unavailable. Report the original chromosome-by-chromosome adjustment separately. Match regional sampling across periods, balance sites within regions and repeat after omitting each major contributing site and each assay class. Check transversions alone and compare regions matched for genetic length, marker density, allele frequency and call rate.

First check whether the core by itself improves on the ancestry background. Then measure how much the fixed branches improve the log probability per directly observed hidden allele over the best alternative. Compute paired differences on identical calls, average within family, then give sites equal weight. Weight each branch's contribution by its probability from visible markers alone. Use the weaker branch's gain in the last window as the test statistic. Report earlier and intervening gains, incompatible combinations, uncertainty from resampling sites with families intact, and the strongest competing explanation for every core. If a flexible model predicts equally well, leave the mechanism unresolved.

For each supported split, look for one further division within either variant using the same rules. Search earlier samples for the core alone, reporting how often each branch would have been detectable at its first measured frequency. An earlier core and a later split remain chronologically unresolved wherever that power is low. Tabulate how often later extensions preserve the previous distinctions and how often they cross them. Compare the observed frequency of incompatible marker combinations with that expected from errors and opposite-copy assignments. This exploratory test asks whether repeated subdivision gives a useful tree or whether the same extensions recur on several backgrounds.

For the cross-chromosome comparison, hide an entire chromosome in turn. Require evidence for the core by itself, then compare the extra prediction from each extension with ancestry and the core alone. Include independent assortment within matched populations among the alternatives. A surviving association supports a statistical classification across chromosomes. It cannot demonstrate transmission as one physical segment.

## Calibration and decisions

Start with a census of callable markers, independent sites and families by window, without examining hidden alleles. For each duration report how many intervals could support both variants even under perfect recognition. Estimate runtime from a small synthetic pilot before scheduling the complete control searches.

Generate synthetic histories at the observed map distances, frequencies, date ranges and missingness. Include inherited branches with known divergence times, a stable core without branches, recombination with partner exchange, independent assembly, ancestry shifts, and site or assay turnover. Include mixtures in which the same visible markers occur on opposite copies. Develop on one set of seeds and assess the frozen rules on fresh seeds. Run the complete discovery and testing procedure on controls, including the search over intervals and hidden blocks.

* **Adequate information.** Require each branch in each required window to have at least eight effective family observations across at least two sites. Compute effective count as the squared sum of visible-data branch probabilities divided by the sum of their squares. Require their sum to reach eight as well. Count each family once per window. Confirm at least 80% recovery of both true variants in 200 independent positive simulations per reported information stratum. Otherwise report the affected span as unresolved.
* **Error budget.** For each null scenario generate 999 independent complete searches. Keep the maximum statistic across all eligible cores, branch choices and start dates per search. A completed search with no eligible split has a maximum of minus infinity. Rerun failed jobs. Add one to the number of maxima at least as large as the observed statistic and divide by 1,000. Require the largest of these scenario-specific probabilities to be at most 0.05. This targets a 5% family-wise error rate under the simulated nulls. Report power and false calls by scenario. Keep other durations, scales and geographic scopes exploratory.
* **Persistent differentiation.** Require positive gains for the core over background and for both branches over the alternatives in every required window. Each branch must have a positive lower 95% site-bootstrap bound in the last window and the weaker must pass the primary search correction. Report dependence on geography, assay or a single site as such. Support for only one branch establishes no persistent split.
* **Alternatives and limits.** Distinguish a persistent core alone, a change of partners favored by the data, recurrence across an unobserved interval, competing explanations with similar support, a powered search with no qualifying branch, and insufficient information. A claim about descent would also require independent phase-resolved evidence that core and extension travel together on the same copy, and a comparison against recurrent assembly and recombination.

Stop each underpowered comparison after the census and synthetic benchmark. If only shorter spans are assessable, retain their exploratory status and report the millennium question as open. Finish each powered search once, retain every abstention and failure, and repeat with a different worker count. Require identical canonical reports.

Report how many cores qualified at each step, the longest supported interval at each scale and the number of assessable patterns behind each estimate. Diagram supported branches alongside conflicting memberships. Preserve the candidate definitions, observed targets, controls, seeds and verification hashes under the [archive policy](../OPERATIONS.md).

## Evidence record

Both motivating reports are present at Genetic Pattern Atlas revision `d5a35f9573a4e715fba344255af483d59e561626`. The input and report identifiers below are SHA-256 digests.

| Object | Digest |
|---|---|
| Catalog manifest | `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` |
| Genetic Networks collection | `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` |
| 45-panel merge manifest | `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33` |
| [Biographies](biographies.json) | `e047ea7d69f3f4c062f26f483cb6ae1d0d4fcb5c3e25474b6078aace79003ff7` |
| [Hierarchies](hierarchical.json) | `c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168` |

For chromosome 10, read `archetypes_WestEurasia` in the biographies results. The frequency series is `era_em_held` and carrier dates come from the worldwide `bounds_held`. In the hierarchy results, intersect the paired chromosome and pattern identifiers for `hpat_18ca330f7eb4`, `hpat_289ae9d20de2` and `hpat_ceda9937d8db` in `WestEurasia_PoolM_TrackB`. Compare the intersection with `hpat_45081b20fea5`, the six-chromosome core. The intersection was calculated after the audit.
