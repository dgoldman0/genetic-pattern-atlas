# Genetic Pattern Atlas

Genetic Pattern Atlas is a research prototype for reconstructing short stretches of inherited DNA from incomplete observations. It estimates which alleles people may have shared and tests whether that pattern helps find another carrier. The experiments use [public historical networks](https://github.com/dgoldman0/genetic-networks) and the [Genetic Network Discovery toolkit](https://github.com/dgoldman0/genetic-network-discovery) to compare people and markers.

The [project design](DESIGN.md) shows how three people can match one another at the same location even when no single pattern is common to all three.

**Can a reconstructed pattern predict missing DNA?** In the [historical family pilot](reconstruction/README.md), too few families met the common-marker coverage floor (`49/83` children) to resolve the comparison. In the [45-panel rare-marker expansion](expansion/README.md), restoring canonical multi-panel membership (`Discovery 0.8.4`), integrating rarer variable markers (`minor_profiles ≥ 2`, `Genetic Kinship 0.2.4`) and admitting parent-centered V-triples resolved sample size (`72` supported children in strict triangles; `87` across ten cohorts in nested V-triples). Joint reconstruction beat cohort frequencies (`+3.23%` to `+3.77%`), simple allele averaging (`+1.31%`) and a single contributor (`+0.73%` on nested V-triples, `+1.35%` on free V-triples), but added only `+0.29%` to `+0.33%` over equal pooling of two separate single-contributor models (intervals crossing zero; `+0.03%` in `17` previously uninspected children).

**Can a reconstructed multi-contributor pattern find another carrier?** In the [45-panel multi-contributor carrier search](carriers/README.md) (`150` held-out non-immediate-kin clique targets across `21` connected groups and `8` cohorts, searched against `64–479` component-disjoint ancient cohort decoys with locus genotypes only), reconstructing a single haplotype pattern with a continuous-interval HMM (`pattern_hmm`) outperformed pairwise search (`max_pair`) across all four regimes (`5%`-FWER recall `75.3%` vs. `47.3%` on natural coverage; `50.0%` vs. `14.7%` on staggered `6 cM` contributor slices; `MRR` `0.473` vs. `0.224` on `~15%` sparse masks) and outperformed both unweighted and EM-weighted pairwise pooling (`+13.3` recall points on contaminated clusters, `+5.3` points on staggered slices, `+0.034–0.037` `MRR` on sparse masks, and `6.0%` vs. `15.3%` `8 cM` partial-match false nominations on natural coverage). On unsplit diploid stars around a withheld parent (`143` children, `83` unlinked), forcing a single consensus pattern lost to `max_pair` (`MRR` `0.454` vs. `0.549` in low-density stars) because collapsing both parental copies into one pattern discards the minority copy. Near-complete `14 cM` partial matches (`41%–47%` false nominations) and sparse `5%`-FWER calling (`8.0%` recall, `63.3%` top-5) remained open physical limits across all methods.

**The strongest evidence supports ranking people for review when the stretch of DNA is known.** In 5,306 historical searches, the recorded partner appeared in the first ten results 55.6% of the time using markers alone and 67.9% when the ranking also used links on other chromosomes. Shared contacts accounted for the gain.

When only the chromosome was known, the toolkit ranked the recorded partner in the top ten in 81.9% of the same cases. In just 16.2% of all cases, it also located the recorded stretch of DNA for that person. Network links can raise a person's rank, but they give every stretch of that person's chromosome the same bonus.

These [historical tests](tracking/README.md#can-the-toolkit-retrieve-an-existing-partner) measure how often the search recovers existing links. Gains varied by cohort and burial site. The reliability of new matches remains open.

## Explore the evidence

| Question | What to read |
|---|---|
| Can a reconstructed multi-contributor pattern find carriers that pairwise search and pooling miss? | [Multi-contributor carrier search](carriers/README.md) |
| Does expanding panels, V-triples and rarer markers make joint reconstruction beat pooling? | [45-panel rare-marker expansion](expansion/README.md) |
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
