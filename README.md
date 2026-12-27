# Genetic Pattern Atlas

Can several incomplete observations of the same stretch of DNA reveal a pattern in someone else? A searchable atlas could store the evidence for individual markers, uncertainty about which chromosome copy carried them, and the places and periods where compatible fragments occur. The experiments test how much a network of possible carriers adds to a search at a supplied location.

**Following neighboring segments improved reconstruction. Shared contacts on other chromosomes helped retrieve recorded partners, especially in one large historical cohort.** The [tracking experiments](tracking/README.md) distinguish these effects from identifying an entire inherited segment. The evidence supports ranking candidates for review. No historical carrier has been confirmed by the atlas.

## What did tracking add?

The [experimental model](tracking/paths.py) follows six chromosome copies across three overlapping groups. It uses information from other chromosomes to estimate group membership and starts each chromosome with fresh copy choices. In simulations with recurring groups it recovered 57.63% of full matches, compared with 53.31% using adjacent segments alone. The extra history reduced recovery when contributions were sparse or group assignments changed. When competitors matched seven of eight blocks, 48.54% of nominations were wrong.

The [public family comparison](tracking/README.md#what-did-parents-pass-on) repeated the earlier transmission test with the same hidden observations. In the directly genotyped Karasuk-3 family, continuing paths along each chromosome raised accuracy from 68.31% to 70.87%. Evidence from other chromosomes gave no further gain there.

A separate [historical retrieval test](tracking/README.md#can-the-toolkit-retrieve-an-existing-partner) used the Discovery toolkit to rank people at known locations. For partners linked on only one chromosome, network information raised top-ten recovery from 55.62% to 67.92%. With candidates restricted to the same site and the largest cohort omitted, the gain fell to 0.8 percentage points. These retrospective rankings measure how readily the toolkit can recover existing links.

When we supplied only the chromosome, the [blind scan](tracking/README.md#what-if-only-the-chromosome-is-known) put the recorded partner among the first ten in 81.93% of searches. Requiring the top window for that person to overlap the recorded location lowered recovery to 16.25%. Even perfect ranking of people could reach only 19.19% with this window selection rule. The historical searches use a marker score and network contacts. The six-copy reconstruction has been tested separately in simulations.

[Study design](tracking/DESIGN.md) · [Results and limitations](tracking/README.md) · [Reproduction](tracking/REPRODUCE.md)

## How well did the original local model work?

In the earlier [family benchmarks](calibration/README.md#what-the-family-data-checked), weighting evidence from a sibling reduced hidden-allele prediction error by 15.75% relative to the starting pair in Karasuk-3.

### Can the local model identify another carrier?

In the [22-autosome benchmark](calibration/README.md), public historical records supplied the pattern of missing markers. We imposed known sharing on public 1000 Genomes chromosomes. As in the two single-chromosome experiments, we supplied a starting pair, location and potential neighbors. Each simulated search considered 20 people. In half the searches one candidate carried the shared copy across the full interval.

Weighting neighbors recovered 24.98% of true carriers, compared with 9.89% for the pair and 9.97% for equal pooling. The weighted model made 269 errors in 5,389 nominations (4.99%). Both baselines exceeded 5%, so the two comparisons missed the [registered rule](calibration/outputs/decision.tsv). When a competing candidate shared seven eighths of the interval, errors rose to 48.23% of weighted nominations. The evidence supports local prediction and prioritizing candidates for review. Automatic confirmation of complete historical intervals remains unvalidated.

[Calibration design](calibration/DESIGN.md) · [Full results](calibration/README.md) · [Reproduction and provenance](calibration/REPRODUCE.md)

## Chromosome 21 with sparse starting genomes

The [chromosome 21 experiment](sparse_anchors/README.md) used starting genomes with diploid observations at 10%, 20% or 30% of markers. Other people supplied one allele at 25% of markers. When a full carrier was present, the starting pair ranked the right person first in 40.67% of cases. Giving all neighbors equal weight raised that to 56.45%. Weighting each neighbor by the likely extent of sharing raised it to 59.02%.

A first-place ranking alone gives no protection when the true carrier is absent. With score cutoffs set in separate populations, the weighted network recovered 7.81% of targets, up 6.72 percentage points over the starting pair and 2.92 points over pooling. Of its 1,198 nominations, 74 were wrong (6.18%). [Both gains](sparse_anchors/outputs/decision.tsv) fell short of ten points and all three methods exceeded the 5% error limit. The experiment used uniform sampling of the other people’s markers. The autosomal benchmark tests how uneven sampling affects the search.

[Chromosome 21 design](sparse_anchors/DESIGN.md) · [Results by coverage](sparse_anchors/README.md) · [Reproduction](sparse_anchors/REPRODUCE.md)

## Chromosome 22 with 65% starting coverage

In the first experiment each starting person had diploid observations at 65% of markers. **The joint model predicted hidden alleles more accurately. It fell short of the required gain in finding new carriers.** The [decision](benchmark/outputs/decision.tsv) leaves the atlas experimental. All results below concern simulated inheritance on real public chromosome 22 backgrounds. No historical match has been added to a network.

### What the extra people contributed

Two people appear to share a stretch of DNA. Others match the first person across some or all of it. Any one of those neighbors might supply an allele missing from both starting genomes. They might also share the first person's other chromosome copy.

We compared three ways to use this information. One used the starting pair alone. A second pooled every neighbor as a carrier of the same copy. The joint model gave each neighbor a probability of sharing that copy, the other copy, only one half of the interval, or neither. Equal pooling was the strongest alternative. It used the same two-copy model and candidate scoring rule as the joint method. The difference lay in how each method treated the neighbors.

We drew intact chromosome copies from the public 1000 Genomes sample and imposed known sharing. The starting pair had partial unphased genotypes. Each other person supplied one allele at either 55% or 25% of markers, on average. We withheld two blocks from the search, then used the contributors' observations in those blocks to predict the hidden carrier's inherited allele. We scored against the actual simulated copy. This tests prediction where another person can supply evidence. It leaves unobserved sequence between markers open.

| Test across 9,600 searches | Result | Required | Decision |
|---|---:|---:|---|
| Reduction in mean squared probability error versus pooling | 16.75% | At least 10% | Met |
| Gain in carrier recovery over pooling at its best cutoff under the error ceiling | 0.40 percentage points | At least 10 points | Fell short |
| False discoveries among nominations at the frozen cutoff | 125 of 3,394 (3.68%) | At most 5% | Met |

[Paired resampling](benchmark/outputs/uncertainty.tsv) gave a 95% interval of 16.12–17.40% for the reduction in prediction error, −2.92 to +2.43 percentage points for the recovery gain and 2.97–4.49% for the false fraction. These intervals describe variation among 40 population and window combinations on one chromosome. Donors recur across trials.

### Did the network help?

At cutoffs set in advance on separate populations, the two starting people recovered 2,765 of 4,800 hidden carriers (57.60%). Adding the neighbors through equal pooling recovered 3,158 (65.79%). The joint model recovered 3,269 (68.10%). Substituting unrelated people for the neighbors reduced recovery to 2,563 (53.40%). The identity of the contributors mattered. Pooling captured much of the gain.

| Full contributors including the starting pair | Joint prediction error | Pooled prediction error | Joint recovery | Pooled recovery |
|---|---:|---:|---:|---:|
| 3 | 0.05512 | 0.05920 | 64.81% | 63.38% |
| 5 | 0.04478 | 0.05331 | 66.50% | 64.25% |
| 10 | 0.02952 | 0.04296 | 73.00% | 69.75% |

These figures use the [frozen cutoffs](benchmark/evidence/fit/cutoffs.tsv). Each group had 1,600 hidden carriers and 1,600 control searches. Every additional true neighbor came with one misleading neighbor. At 158,541 reserved marker observations where neither starting person supplied a genotype, [prediction error](benchmark/outputs/predictions.tsv) fell from 0.10385 with pooling to 0.09189 with the joint model. Error is the mean Brier loss with equal weight per search.

The [paired counts](benchmark/outputs/paired.tsv) show why the comparison matters. The joint model recovered 2,046 carriers missed by both pairwise rules. Against pooling it gained 163 and lost 52, a net 111 carriers or 2.31 percentage points. The strongest-single-pair rule found no eligible calibration cutoff. It made no calls.

The [design](benchmark/DESIGN.md) gave every alternative the benefit of its best test cutoff at up to 5% false discoveries. Pooling reached 3,250 recoveries. The joint method at its frozen cutoff gained 19 of the 480 additional recoveries required. Giving both methods the same retrospective choice yields 3,480 versus 3,250, a gain of 4.79 points. Neither comparison met the 10-point criterion. The [retrospective cutoffs](benchmark/outputs/curves.tsv) use test labels and cannot serve as calibrated thresholds for new searches.

### Where the search failed

Of the [125 false nominations](benchmark/outputs/errors.tsv), 69 shared half the proposed interval, seven shared the opposite copy, three matched only the first member of a broken starting pair and 46 came from background candidates. When a true carrier was present, a wrong candidate won 50 searches. The model also nominated someone in 67 of 2,400 searches with the target absent and eight of 2,400 with an incorrect starting pair.

Recovery fell from 87.00% at 55% marker availability and 1% allele error to 49.21% at 25% availability and 2% error. In that sparser condition the false fraction reached 63 of 1,244 calls (5.06%). The first 8-centimorgan window crossed a [gap in the marker grid](benchmark/PREFLIGHT.md). Only 74 of its 475 targets were recovered and 11 of 85 calls were wrong. The pooled error rate therefore offers limited guidance for an individual poorly observed region.

Excluding low-frequency markers reduced recovery from 68.10% to 65.48% under separately calibrated cutoffs. This comparison also changes marker count. Restricting the model to transversions, a class of base substitutions less sensitive to typical ancient DNA damage, yielded 16.46% recovery and 5.28% false discoveries. The simulation used symmetric errors. Transfer to damaged historical samples remains untested.

The proposed atlas would need to find useful intervals and contributors in the first place. Here we supplied the location, a starting pair and a candidate neighborhood. Each search considered 20 people, and half the searches contained a full target. A collection with fewer true targets could have a higher fraction of false discoveries. The present result supports further work on local allele prediction. It leaves automated historical carrier discovery unresolved.

[Full performance table](benchmark/outputs/performance.tsv) · [Design](benchmark/DESIGN.md) · [Reproduction and provenance](benchmark/REPRODUCE.md)
