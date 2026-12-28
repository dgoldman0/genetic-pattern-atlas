# Genetic Pattern Atlas

A short stretch of DNA can occur within several longer ones. People who share the middle may match different groups on either side. **Which pieces travel together on one chromosome copy, and when can we tell?**

Genetic Pattern Atlas is a research prototype for reconstructing these patterns from incomplete observations. The [proposed graph](DESIGN.md) connects people to possible inherited patterns and records how shorter patterns fit into longer ones. It keeps competing explanations when the same local matches allow different arrangements.

The [public historical networks](https://github.com/dgoldman0/genetic-networks) supply reviewed identities and reported comparisons. The [Genetic Network Discovery toolkit](https://github.com/dgoldman0/genetic-network-discovery) helps find overlaps and compare the marker observations. The atlas uses those records to make predictions that can be checked in other people.

## What the evidence supports

**Two contributors can help predict a missing allele.** In the [historical family test](expansion/README.md), two contributors helped predict a child's recorded allele where a parent had a gap. Across 87 children, fitting both contributors together reduced prediction error by 0.73% relative to using one. The estimated 0.29% improvement over averaging two separate predictions remained uncertain.

**The choice of contributors matters.** In a [search among groups with overlapping candidate intervals for every pair](carriers/README.md), a reconstructed pattern recovered 113 of 150 withheld people at the study's cutoffs, compared with 71 using the best individual comparison. The respective methods also nominated someone in 10 and 8 of 150 control searches with the target removed. When a connecting parent was hidden, one consensus pattern ranked children worse than the best individual comparison. Different neighbors could have shared different copies with the parent.

**Finding the person leaves the extent of sharing open.** When only the chromosome was supplied in [5,306 historical searches](tracking/README.md#what-if-only-the-chromosome-is-known), the recorded partner ranked in the first ten in 81.9% of cases. The search also located the recorded stretch in 16.2%. These tests recover previously selected comparisons. The reliability of new matches and the positions of their endpoints remain open.

## Explore the evidence

| Question | What to read |
|---|---|
| Can a reconstructed multi-contributor pattern find carriers that pairwise search and pooling miss? | [Multi-contributor carrier search](carriers/README.md) |
| When do two contributors improve predictions over one? | [45-panel rare-marker expansion](expansion/README.md) |
| Can two people help fill gaps in a parent's DNA record? | [Reconstruction in historical families (pilot)](reconstruction/README.md) |
| How can a sibling help predict what a parent passed on? | [Observed and imputed family transmissions](calibration/README.md#what-the-family-data-checked) |
| When does following the same people across groups and chromosomes help? | [Tracking, reconstruction and blind searches](tracking/README.md) |
| Could a partial match look like a complete segment? | [Carrier searches across 22 autosomes](calibration/README.md) |
| How much do additional people contribute when the starting genomes are sparse? | [Chromosome 21 comparison](sparse_anchors/README.md) |
| How does the model distinguish two copies of a chromosome? | [Chromosome 22 model and benchmark](benchmark/README.md) |

The experiments use public data. Simulations supply known inheritance paths, while family observations allow checks at informative markers. A predicted allele carries uncertainty about which chromosome copy it came from and where the shared stretch ends.

## Verify the results

From the repository root, check the study manifests and summary counts with Python 3.10 or later.

```sh
python3 -B verify.py
```

The [evidence guide](EVIDENCE.md) covers full numerical replay, access to the archived trial records and regeneration from public inputs.
