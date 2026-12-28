# Genetic Pattern Atlas

Genetic Pattern Atlas is a research prototype for reconstructing short stretches of inherited DNA from incomplete observations. It estimates which alleles people may have shared and tests whether that pattern helps find another carrier. The experiments use [public historical networks](https://github.com/dgoldman0/genetic-networks) and the [Genetic Network Discovery toolkit](https://github.com/dgoldman0/genetic-network-discovery) to compare people and markers.

The [project design](DESIGN.md) shows how three people can match one another at the same location even when no single pattern is common to all three.

**Can a reconstructed pattern predict missing DNA?** In the [historical family pilot](reconstruction/README.md), we predicted children's recorded alleles at markers where a parent had no observation. Estimating how two contributors shared the parent's copies reduced prediction error by less than 1% compared with using one contributor or pooling their predictions. Too few families had enough usable markers to resolve the comparison.

**The strongest evidence supports ranking people for review when the stretch of DNA is known.** In 5,306 historical searches, the recorded partner appeared in the first ten results 55.6% of the time using markers alone and 67.9% when the ranking also used links on other chromosomes. Shared contacts accounted for the gain.

When only the chromosome was known, the toolkit ranked the recorded partner in the top ten in 81.9% of the same cases. In just 16.2% of all cases, it also located the recorded stretch of DNA for that person. Network links can raise a person's rank, but they give every stretch of that person's chromosome the same bonus.

These [historical tests](tracking/README.md#can-the-toolkit-retrieve-an-existing-partner) measure how often the search recovers existing links. Gains varied by cohort and burial site. The reliability of new matches remains open.

## Explore the evidence

| Question | What to read |
|---|---|
| Can two people help fill gaps in a parent's DNA record? | [Reconstruction in historical families](reconstruction/README.md) |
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
