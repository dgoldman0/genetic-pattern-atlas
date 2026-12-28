# What the 22-autosome pattern atlas can predict

The archive supports local comparisons. It lets a reader examine alternative allele profiles at a locus, follow each profile into its flanks and ask which combination best predicts withheld alleles. Among the changes examined here, including contributors reserved for calibration and testing has the largest effect on the number of candidate cores in a descriptive catalog.

This is an exploratory audit of `atlas-autosomes-v1`. It uses the [archived scores and public inputs](../OPERATIONS.md#reproduce-the-autosomal-benchmark). The [audit script](autosomes.py) reconstructs the original sample allocation, checks the recorded nominations and counts possible changes from interval coordinates alone. The [summary](autosomes.json) contains aggregate counts and means. All comparisons below retain the original fitted models. No wider sample has been scored.

## What the local patterns add

The atlas contains 2,152 long cores of 6–12 centimorgans (cM) and 12,347 short templates in 3,389 windows of 0.5 cM. The long cores have 2,716 fitted components. Of the 375 cores with more than one component, 61 had enough evaluation data for the comparison below. A component represents a proposed local pattern. Several components can fit overlapping observations without establishing phase.

For each nominated evaluation person, the builder withheld one 1 cM block at a time when weighting components or choosing the best individual donor. The Brier score is the mean squared error of the predicted allele probabilities against observed calls. Lower scores are better. Each core receives equal weight here, regardless of how many observations it contains.

| Fitted components | Cores | Reference frequencies | Single consensus | Best donor | Long pattern model | Blend with short patterns | Blend wins over donor |
|---|---:|---:|---:|---:|---:|---:|---:|
| One | 169 | 0.105010 | 0.100089 | 0.099220 | 0.100089 | 0.098999 | 82 |
| Two to four | 61 | 0.103229 | 0.105492 | 0.097149 | 0.097783 | 0.097394 | 27 |
| All | 230 | 0.104538 | 0.101522 | 0.098671 | 0.099477 | 0.098573 | 109 |

The strongest case for preserving alternatives comes from the 61 cores with competing components. There, the long pattern model lowered mean error by about 7.3% against the consensus. The best donor still had the lowest mean error in that group. Across all cores the blend beat the long pattern model on 150 of 230 cores. Its advantage over the best donor was about 0.1% in mean error, with 109 wins, 121 losses and a lower mean on 11 of 22 chromosomes.

Calibration assigned 65% of the weight to the long pattern model and 35% to the interior predictor. The latter uses the reference frequency wherever a short template cannot supply a prediction. Some gains may therefore come from pulling estimates toward the reference. Isolating the contribution of the short patterns would require a comparison against a blend with 35% weight on the reference alone. The model groups above were examined after scoring. People and genomic regions recur across cores, so the counts do not describe independent trials.

## What the evaluation labels mean

The registry records a selected segment and often much broader candidate intervals for the same pair. An evaluation person was nominated when a candidate with a fitting group member covered at least half the core. The builder required 20 observed markers for a supported comparison, at least one supported nomination and at least ten supported comparison people from networks represented in the fitting group. It used the first source network in lexical order for each person. Some comparison people may share the pattern.

The 295 supported person–core nominations involve 53 people. In all 295 cases the normalized site label matched a site in the fitting group. Of the 230 evaluated cores, 183 had just one supported nomination. The table repeats the half-core overlap check using the original measured spans on the same map, including measurements outside the regional screen.

| Source of the nomination | Nominations | With a measured overlap |
|---|---:|---:|
| Only baseline candidates without replayable votes | 228 | 2 |
| Only candidates containing the selected window | 41 | 2 |
| Both kinds | 26 | 2 |
| Total | 295 | 6 |

Four overlaps came from the selected measurements and two from other measured links. The count stayed at six after limiting the fitting group to the actual contributors used by the model. A missing measurement leaves sharing unresolved. Even a measured overlap may reuse the original observations. Holding out a block during prediction cannot remove any influence it had on the upstream screen.

The ranking scores measure retrieval of those nominations. Mean area under the receiver operating characteristic curve rose from 0.7822 for ancestry components to 0.8292 for consensus, 0.8625 for the long pattern model and 0.8736 with flanks. The best pair scored 0.9288. With about half the core markers masked, adding flanks raised the mean from 0.8178 to 0.8377, with 68 wins, 69 ties and 93 losses. These comparisons leave cross-site transfer and inheritance through a particular copy open.

The archive contains no cross-chromosome edges. The earlier [chromosomes 20–22 pilot](../studies/atlas/README.md) found that none of 45 ancestry-adjusted short-pattern pairs or 60 compound pairs cleared the controls. No long-core pair reached the sampling minimum. A search across all 22 autosomes would be a separate test.

## How much more can be described under the current rules?

The registry includes 14,475 historical people. Of 14,471 rows in the public Study 71 roster, the identity screen excluded three retired assays and 76 held profiles. Requiring a primary profile with review exactly `none` left 11,215 people. The benchmark assigned 11,188 to five roles after keeping one representative per catalog component and setting aside 27 peers. Of 2,103 people in regional candidates, 1,050 were available for fitting, 504 for calibration and 549 for evaluation. Supported long-core entries represent 476, 64 and 53 people respectively across 21 source networks. A separate sample of 1,846 people supplied the short templates.

Of 7,706 measured segments on 3,885 pairs, 4,883 are on the standard map. Each of the 3,385 regional records already identifies one of those measurements. The 41,309 wider intervals are candidates. Under the current screen, 32,683 remain, including 29,911 with only baseline support, 2,703 containing the selected measurement, 55 recurrent windows and 14 below the source threshold.

Among additional standard-map measurements for eligible people, 345 involve retained pairs and 370 involve unassessed pairs. The 345 cover 62 pairs absent from the regional table and 93 people, 64 of whom have no eligible regional candidate. Pair review applies to the pair. It cannot certify every interval. Keeping the original roles leaves 83 measurements between 14 pairs of fitting contributors. Adding those intervals changes the candidate set from 2,156 to 2,169 cores. Matching on chromosome, bounds and contributor set gives 27 new or changed candidates and 14 absent or changed ones.

For a **descriptive catalog**, the same overlap algorithm can count possible cores using every eligible endpoint. It requires at least three contributors across a stretch of at least 6 cM. These are raw counts before checking markers, coverage or allele agreement. For comparison, four of the benchmark's 2,156 raw candidates failed later checks. No catalog profiles or new predictions were produced.

| Contributors eligible for overlap counting | Regional candidates alone | Including additional standard-map segments on retained pairs |
|---|---:|---:|
| Original fitting group | 2,156 cores | 2,169 cores |
| All eligible endpoints under the current screen | 5,225 cores | 5,280 cores |
| Also admit exact `Pass` and `MERGE_PASS` | 5,313 cores | 5,368 cores |

Using every eligible endpoint for description adds 3,069 candidate cores under the existing review and interval rules. Adding the retained segments and exact passes to that descriptive sample adds a further 143. The first change gives up the benchmark's held-out interpretation. A descriptive store should preserve its own membership and fit history and stay separate from the benchmark. The existing `catalog` role in the benchmark supplies only the short templates.

## Which decisions belong upstream?

The [person registry](https://github.com/dgoldman0/genetic-networks/tree/b9953f115f4c2719b0ad41454ac5ca1e5daded87) already publishes the historical measurements, source maps and review records. It can keep compact candidate inventories alongside the measured graph without promoting candidates to links. Source studies retain the full screens. [Discovery](https://github.com/dgoldman0/genetic-network-discovery/blob/cf2993e9baef8b4f8733fd94149068c3627b5eda/INTERVALS.md) checks those records, preserves both spans and applies explicit screening options. The pattern atlas chooses which observations enter each descriptive or predictive study.

Exact passes add 314 eligible people and 591 regional candidates. Four people marked `Pass` remain on identity hold. The number of additional standard-map segments on retained pairs stays at 345. The larger change concerns the other maps.

| Map | All measured segments | Additional segments after allowing exact passes | Pair review of those additional segments |
|---|---:|---:|---|
| Standard | 4,883 | 717 | 345 retained, 372 unassessed |
| Pacific offset | 2,335 | 2,012 | Unassessed |
| Lake Sevan offset | 270 | 245 | Unassessed |
| Jewish imputed | 197 | 33 | Retained |
| Mediterranean legacy | 21 | 4 | Unassessed |

The 33 Jewish segments already qualify under the current person screen. Adding only unknown mitochondrial or X-chromosome annotations to the exact passes admits another 105 people and leaves those 33 unchanged. Separately allowing unknown damage raises the Jewish count to 91 and calls for an assay and damage assessment. Neither sensitivity changes the benchmark. Warnings, provisional passes and identity holds remain excluded.

A useful first extension would keep the current person screen and compare the two standard-map interval sets in a separate descriptive catalog. A later cross-map analysis could select markers by physical position on the same genome build, record the source span and target marker digest and check coverage, allele alignment and assay compatibility. Shared physical coordinates alone cannot transfer genetic distances, imputation quality or phase between maps.
