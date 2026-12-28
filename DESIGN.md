# Genetic Pattern Atlas design

Can we reconstruct a stretch of inherited DNA that no one in a group has supplied in full? We can test the reconstruction by predicting alleles in someone left out of the group and by searching for another carrier.

Genetic Pattern Atlas is a research prototype. The proposed network would give each reconstructed pattern an identity of its own. Researchers could then follow the same pattern across searches, even when the best evidence for it comes from different people at different markers.

## Three matches, two explanations

Suppose Alice, Bob and Carol each match the other two across the same stretch of an autosome. Each person has two copies of that stretch. Even if we knew that each pair shared exactly one copy throughout, two explanations would still fit. Each letter below represents a distinct pattern of alleles across the stretch.

| Person | One pattern common to all three | A different pattern for each pair |
|---|---|---|
| Alice | X and A | X and Y |
| Bob | X and B | X and Z |
| Carol | X and C | Y and Z |

Both arrangements give the same triangle of pairwise matches, with the same coordinates and copy counts. In the first, all three carry X. In the second, Alice shares X with Bob and Y with Carol. Bob and Carol share Z.

Now suppose Alice carries G on both copies at a marker where Bob and Carol lack observations. What does that tell us about the copy **Bob and Carol share with each other**? Ignoring mutation and measurement error, X must carry G in the first arrangement. In the second, Alice tells us about X and Y, leaving the allele on Z open. The two explanations lead to different predictions at the missing marker.

## How people connect patterns

The [original network](https://github.com/dgoldman0/genetic-networks) represents people as vertices. An edge records a supported comparison between two people over a particular interval. A search can start with a person and follow those comparisons to other people.

Genetic Pattern Atlas would also allow a search to start with a pattern. If we knew both copies for everyone across this interval, we could draw each pattern as a vertex and each person as an edge joining the two patterns they carry. The first arrangement would form a star around X. The second would form a triangle between X, Y and Z.

With incomplete observations, even the choice between the star and the triangle may be uncertain. The proposed **bipartite graph** keeps both people and patterns as vertices. Each connection represents a hypothesis about which of a person's chromosome copies carries a pattern and over what stretch. Sharing can end on one copy while it continues on the other.

The model assigns probabilities to combinations of connections. For example, Bob might carry X on one copy and Z on the other. If we observe only one allele from Bob at a marker, either copy could have supplied it. The model weighs both possibilities and counts the observation once. Evidence on another chromosome may help identify likely contributors. The assignment of copies starts afresh on each chromosome.

## Why keep the networks separate?

One database could store both graphs. Both can represent uncertainty. The reason to keep them logically separate is that a new reconstruction can change what we think people share while every source measurement stays the same.

The original network preserves what a source study reported. Its [regional interval records](https://github.com/dgoldman0/genetic-networks/blob/54269ddeeae25526fe0505a2d7bea7450c0b0098/OPERATIONS.md#regional-candidate-intervals) keep the broader candidate stretches alongside the window selected for a pair. Repeated marker selections may support that window while leaving both ends of the larger stretch uncertain. These candidates guide review without creating additional paths through the original network.

[Genetic Network Discovery and Genetic Kinship](https://github.com/dgoldman0/genetic-network-discovery/blob/f52336dbb1191c93cae9d7acfa62d5f33b835cd1/LOCI.md) can already find overlapping groups and compare copy assignments using the source studies' marker observations. Genetic Pattern Atlas would preserve alternative reconstructions for reuse. Each version would record allele probabilities at individual markers, competing copy assignments and the evidence for where sharing begins and ends. A later fit could split one proposed pattern into two.

Each version would refer back to the people, assays, genetic map, marker observations and model used to fit it. When a reconstruction uses regional candidates, it needs to identify both the original graph and the collection containing those candidates. Two collections can have identical links and different supporting records.

The distinction matters when a search proposes a new carrier. A network path, an inferred allele or a second analysis of the same observations supplies no independent confirmation. Adding a supported link to the original network requires separate evidence and review.

## When do two observations come from different people?

Two publications can describe different assays of the same museum specimen. Suppose both records have links to the same four people. Blocking a direct match between the two records still leaves both linked to each neighbor. Counting those links as independent evidence could double the support for a pattern. Putting one record in the fit and the other in the test could also let the model predict an observation from the same person.

Genetic Pattern Atlas uses the original network's reviewed identities, duplicate clusters and unresolved holds **before** choosing contributors, estimating population frequencies or dividing people between fitting and evaluation. The unit for counting carriers is the biological individual. The observations retain their assay and publication provenance.

* When the source has reconciled records, use its designated representative once. Keep all assays of that person on the same side of every holdout. A repeat assay can improve coverage under a model that accounts for shared material. It supplies no additional carrier or independent replication.
* When the source places a pair on hold, keep both endpoints out of automatic inference, including indirect support through third parties, reference panels and controls. Preserve both records for review. A hold can reflect a suspected duplicate, twins or a sample problem. It leaves the biological identities open.
* Require an exact link to the reviewed registry. A different identifier, a matching specimen number or a shared network neighbor alone cannot settle identity. An unresolved mapping requires review before use.

Distinct people can still be relatives. The family and connected-group checks therefore follow the identity check. Record the source release, exclusions and resulting denominators with each fit. A new identity decision can change the admissible observations while leaving every measured link intact. The [family input check](reconstruction/IDENTITY.md) applies these rules separately from the original pilot replay.

## What would establish the value of a pattern?

Consider a person whose observations overlap too little with any single contributor for a reliable pairwise match. One contributor might cover the left end of the region, a second the right end and a third enough of both to help identify the shared copy. Could the combined pattern reveal a carrier whom every individual comparison missed?

Two questions need separate tests.

1. **Can we predict missing alleles?** Reserve people and contiguous marker blocks before fitting. Compare predictions on the withheld observations with those from the starting pair and from pooling contributors equally. Check how often predictions at each confidence level prove correct.
2. **Can we find another carrier?** Keep candidates out of the reconstruction. Repeat the entire search on controls, including cases with no carrier, a different copy or sharing that ends just short of the full interval. Count false nominations, missed carriers and abstentions. A well-supported middle can coexist with an unresolved endpoint.

The [chromosome 22 experiment](benchmark/README.md) improved allele prediction while falling short of its carrier recovery goal. The [sparse chromosome 21 comparison](sparse_anchors/README.md) and [autosomal calibration](calibration/README.md) show how coverage and partial sharing affect that distinction.

The [parental reconstruction pilot](reconstruction/README.md) tested the first question in historical families, leaving the comparison unresolved because only 49 of 83 children met the common-marker coverage floor. The [45-panel rare-marker expansion](expansion/README.md) resolved that sample-size limit (`72` supported children in strict triangles and `87` across ten cohorts in nested V-triples) using `Discovery 0.8.4` identity screening and `Genetic Kinship 0.2.4` frequency integration. Two-contributor predictions with flank orientation outperformed cohort frequencies (`+3.2%–3.8%`), simple allele averaging (`+1.3%`) and single contributors (`+0.73%–1.35%`), while joint three-person coupling fell short against equal pooling of two independent single-contributor models (`+0.29%–0.33%`, intervals crossing zero; `+0.03%` across `17` previously uninspected children).

The [multi-contributor carrier search](carriers/README.md) tested the second question directly on `150` held-out non-immediate-kin clique carriers (`k = 3..6` contributors, `16 cM`, `21` connected groups across `8` cohorts) and `143` parent-withheld children (`83` unlinked) against component-disjoint ancient cohort decoys with locus genotypes only. On coherent multi-contributor clusters, reconstructing a joint haploid posterior with a continuous-interval HMM passed all four regimes against both pairwise search and pairwise pooling — raising `5%`-FWER recall on natural coverage (`75.3%` vs. `47.3%` pairwise), staggered `6 cM` slices (`50.0%` vs. `14.7%` pairwise and `44.7%` pooling) and contaminated clusters (`53.3%` vs. `40.0%` pooling), improving sparse `~15%` ranking (`MRR` `0.473` vs. `0.224` pairwise and `0.436–0.438` pooling), and cutting `8 cM` partial-match false nominations on natural coverage from `15.3%` to `6.0%`. On unsplit diploid stars around a withheld parent, forcing a single consensus pattern lost to pairwise search (`MRR` `0.454` vs. `0.549` in low-density stars) because collapsing both parental copies discards the minority copy, pointing directly toward multi-pattern bipartite representation when contributor sets span two copies.

In the [tracking study](tracking/README.md), simulations tested joint assignments and family observations checked transmissions. Historical searches used marker scores and network contacts to recover existing links. The reliability of new historical matches remains open.

If reconstructed patterns predict DNA in new people, researchers could ask where and when those patterns occur across sampled populations. Connecting those observations to a particular ancestor or migration would require further evidence.
