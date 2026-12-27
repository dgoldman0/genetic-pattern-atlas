# Finding carriers when both starting genomes are sparse

**The network improved candidate ranking. Its nominations exceeded the allowed error rate.** When a full carrier was among 20 candidates, the joint model ranked that person first 59.02% of the time. Using the starting pair alone put the carrier first 40.67% of the time. Once we required a score high enough to nominate someone, the joint model recovered 7.81% of targets and made 74 wrong nominations in 1,198 calls (6.18%). The [design](DESIGN.md) allowed at most 5%.

## What the network added

We simulated inheritance on public 1000 Genomes chromosome 21 backgrounds. Two people appeared to share a chromosome segment. We supplied neighbors who might share the same copy, the other copy, only half the interval, or neither. Each neighbor and candidate supplied a single allele at 25% of markers on average. We varied how often each of the two starting people supplied a diploid genotype, keeping everything else in each search fixed.

The main test used groups of five or ten genuine contributors including the pair. Each additional genuine neighbor came with one misleading neighbor. We tested each search at 10%, 20% and 30% marker availability in the starting pair. These three observations of the same 4,800 positive searches give 14,400 chances to recover a carrier. Another 14,400 observations covered absent targets and incorrect starting pairs. Each method used [cutoffs set on separate populations](evidence/fit/cutoffs.tsv) for each starting coverage.

| Evidence used | True carrier ranked first | Recovered after cutoff | Wrong among nominations |
|---|---:|---:|---:|
| Starting pair | 5,857 (40.67%) | 156 (1.08%) | 9 / 165 (5.45%) |
| Pair and equally pooled neighbors | 8,129 (56.45%) | 704 (4.89%) | 44 / 748 (5.88%) |
| Pair and neighbors weighted by likely sharing | 8,499 (59.02%) | 1,124 (7.81%) | 74 / 1,198 (6.18%) |
| Same weighting with unrelated substitutes | 4,104 (28.50%) | 0 | No calls |

The two network methods use the same model of both chromosome copies and the same candidate scoring rule. Equal pooling treats every neighbor as a carrier of the focal copy. The joint method estimates what each neighbor shares. Replacing those neighbors with unrelated people from the same population reduced first-place accuracy even below the starting pair's. No cutoff qualified for the substitute control, so its precision is unknown.

| [Paired comparison](outputs/paired.tsv) | Gained | Lost | Net recovery gain | Paired 95% interval |
|---|---:|---:|---:|---:|
| Joint model over starting pair | 978 | 10 | 6.72 percentage points | 5.63–7.74 points |
| Equal pooling over starting pair | 595 | 47 | 3.81 percentage points | 3.12–4.46 points |
| Joint model over equal pooling | 443 | 23 | 2.92 percentage points | 2.41–3.40 points |

[Neither primary comparison passed](outputs/decision.tsv). Both gains fell short of ten points and all three methods exceeded the 5% ceiling. These differences describe performance at the frozen cutoffs. Their observed error rates differ. The [95% interval](outputs/uncertainty.tsv) for the joint model's false fraction was 4.79–7.72%, so the observed miss leaves uncertainty about the underlying rate. Intervals resample the 36 population and window combinations, keeping all views of each search together. They condition on the calibration and a single chromosome with recurring donors.

## Where the evidence ran out

| Markers observed in each starting person | Pair recovery | Pooled recovery | Joint recovery | Wrong joint nominations |
|---|---:|---:|---:|---:|
| 10% | 0% | 0% | 0% | No calls |
| 20% | 0% | 3.88% | 4.79% | 14 / 244 (5.74%) |
| 30% | 3.25% | 10.79% | 18.63% | 60 / 954 (6.29%) |
| 65% reference | 37.96% | 40.42% | 44.33% | 106 / 2,234 (4.74%) |

At 10% availability the network ranked 2,195 of 4,800 carriers first. No method could nominate at least 40 people in calibration while meeting the error rule. At 30%, adding the network gained 15.38 percentage points over the pair, but errors still exceeded the ceiling. With only one genuine neighbor, the separate three-contributor check at 30% recovered 162 of 2,400 carriers and made 12 errors in 174 calls. The [full table](outputs/performance.tsv) also shows variation across regions. In the first 8-centimorgan window the joint model made one nomination across all three sparse conditions. It was wrong.

The 65% reference used the same chromosome 21 searches with the original starting coverage. Weighting added 3.92 points over pooling. Only the joint model among the three met the error ceiling there. This reference stays outside the sparse decision.

## Predicting an allele and accepting a match

To check prediction, we withheld two blocks of markers from the search in each trial. We then used the contributors’ observations at those markers to predict the hidden carrier’s inherited alleles. Across the withheld blocks, [mean squared probability error](outputs/predictions.tsv) fell from 0.10848 with the pair to 0.08952 with pooling and 0.08412 with weighting. Weighting reduced error relative to pooling by [6.03%](outputs/prediction_gain.tsv), below the 10% secondary benchmark. Where neither starting person had a call, the reduction was 5.47%. These scores use imposed inheritance at measured marker positions. They leave unobserved sequence between markers unresolved.

Of the [74 wrong nominations](outputs/errors.tsv), 32 shared only half of the interval, five shared the opposite copy, 14 matched just one person in a false starting pair and 23 came from the remaining candidates. In 37 cases a genuine carrier was available. The other 37 errors arose in controls, with 22 absent targets and 15 incorrect starting pairs.

Half of the searches included a full carrier by design. If only 5% did, holding the observed conditional call rates and the control mixture fixed would put [39.70% of joint nominations](outputs/mixtures.tsv) in error. This is a sensitivity calculation. The prevalence of carriers in a historical search remains unknown. The experiment supports using network evidence to prioritize candidates for independent review. It supplies no verified historical matches.

[Design](DESIGN.md) · [Reproduction and input identities](REPRODUCE.md) · [Atlas overview](../README.md)
