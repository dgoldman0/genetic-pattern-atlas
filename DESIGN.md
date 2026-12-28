# Genetic Pattern Atlas design

Which shorter stretches of DNA occur together on one chromosome copy? A haplotype is a pattern of alleles along one copy. A short haplotype can occur within several longer ones. People who share the middle may share different lengths to the left and right. In sparse records, the observations that help distinguish the longer haplotypes may come from different people.

Genetic Pattern Atlas is a research prototype. The proposed atlas would let a researcher start with a person, an interval or a pattern, follow competing extensions through a group of people and ask what observation could distinguish them. Two ambiguities guide the design. One arises among people at a single location. The other arises as we follow the same people along a chromosome.

## Three matches, two explanations

Suppose Alice, Bob and Carol each match the other two across the same stretch of an autosome. Each person has two copies of that stretch. Even if we knew that each pair shared exactly one copy throughout, two explanations would still fit. Each letter below represents a distinct pattern of alleles across the stretch.

| Person | One pattern common to all three | A different pattern for each pair |
|---|---|---|
| Alice | X and A | X and Y |
| Bob | X and B | X and Z |
| Carol | X and C | Y and Z |

Both arrangements give the same triangle of pairwise matches, with the same coordinates and copy counts. In the first, all three carry X. In the second, Alice shares X with Bob and Y with Carol. Bob and Carol share Z.

Now suppose Alice carries G on both copies at a marker where Bob and Carol lack observations. What does that tell us about the copy **Bob and Carol share with each other**? Ignoring mutation and measurement error, X must carry G in the first arrangement. In the second, Alice tells us about X and Y, leaving the allele on Z open. The two explanations lead to different predictions at the missing marker.

## Which extensions travel together?

Imagine a person with the same short pattern X on both chromosome copies. We can distinguish two patterns on the left, A and B, and two on the right, C and D. The letters in this example name local stretches, ordered by increasing map position.

| Possible arrangement | One copy | Other copy |
|---|---|---|
| First | A–X–C | B–X–D |
| Second | A–X–D | B–X–C |

Both arrangements contain A–X, B–X, X–C and X–D. A search that joins every path through X would return four longer patterns. Only two can occur together in this person. Even perfect knowledge of the four shorter patterns leaves the pairing open. In the first arrangement A and C lie on the same copy (*cis*). In the second they lie on opposite copies (*trans*).

Suppose a child inherited A from this parent. If the transmission continued on the same copy across X, the arrangements predict different right sides. A switch between copies could reverse that prediction. Observations in several children can help distinguish the arrangements once we allow for those switches. If each child supplies only one side, and nothing else connects the sides, the symmetry remains. A second record of the same child cannot supply another transmission.

The [Västerhus family comparison](https://github.com/dgoldman0/adna-cross-site-kinship/blob/5fd37651af0f31e6a72d08db3818f42a8eefda2a/13_parental_transmission/vasterhus_chr14/README.md) illustrates the value of asking about adjoining stretches. The father's genotype helped distinguish the maternal alleles inherited by two siblings. A man buried at Staraya Ladoga agreed with the allele they shared in one stretch and more often with the daughter's allele where the siblings differed. This retrospective comparison used imputed family genotypes and direct observations in the man. It left the precise boundary open.

## How people connect patterns

The [original network](https://github.com/dgoldman0/genetic-networks) connects people through supported comparisons on particular intervals. In the atlas, people and patterns form the two sides of a bipartite graph. If we knew both copies throughout an interval, we could also draw each person as an edge joining their two patterns. The first example would then give either a star around X or a triangle between X, Y and Z.

The proposed representation keeps four kinds of records. Their common coordinate system includes the genome build, genetic map, chromosome, marker alleles and interval convention.

| Record | What a researcher can recover |
|---|---|
| Evidence block | An immutable reference to the original observations and missing positions, the people and assays that supplied them, the pinned source files and the block's role in selection, fitting or evaluation. |
| Pattern version | A stable identity for the proposed stretch, allele probabilities at observed positions, support for its extent and links to the fit and any earlier versions. |
| Person and pattern | The probability of membership in each block, the possible copy assignments and which assignments can coexist across people and positions. Either copy, both copies or neither may carry the pattern. |
| Pattern and pattern | A proposed containment, overlap, left or right branch, or junction. Each relates specific versions, identifies the relevant carriers and blocks, and retains competing arrangements and uncertainty about position. |

For a query starting at X, return its possible extensions **together with the combinations that can occur on the same copy**. A fit can preserve a weighted set of complete alternatives or a model from which their joint probabilities can be recovered. Separate probabilities for A–X and X–C alone lose that information. Copy labels can be exchanged without changing the result. Parental names require evidence connecting a copy to that parent. Evidence elsewhere may help identify contributors, while copy assignments start afresh on each chromosome.

Containment requires compatible alleles over the inner stretch. Coordinates alone nominate the comparison. Trace carrier membership in both directions from a proposed core. If one group continues farther to the left and a different group to the right, retain both extensions. A longer mosaic can contain pieces found separately in other groups. An inferred intermediate remains a hypothesis even when it explains every observed piece.

### Where does sharing change?

A fall in support near the end of a stretch can reflect a change of partner, sharing on the other copy, a gap in coverage or disagreement at observed markers. Compare those possibilities with continued sharing. Preserve the support across blocks, the plausible ranges for each boundary and any unobserved span. A block's width describes the calculation. How closely a boundary can be located depends on the observations. If two separated ranges fit, retain both. Leave the location unresolved when the observations cannot distinguish them.

The [breakpoint tools](https://github.com/dgoldman0/genetic-network-discovery/blob/e01ce82b08ea845d57103420a6a15d8e45112898/BREAKPOINTS.md) already compare partner changes and follow carriers outward from an assumed core. Their ordered junction search excludes nested intervals. The atlas would also ask which longer patterns contain the core and whether the same junction recurs across groups. Compare recurrence with the local population background, shared relatives and gaps common to the assays. Several descendants may preserve a single event. A change in matching partners alone cannot identify a crossover.

## Why keep the networks separate?

A new fit can split a proposed pattern or change the preferred pairing while every source measurement stays the same. The atlas consumes the reviewed identities and comparisons in a pinned release. The registry's [regional candidate intervals](https://github.com/dgoldman0/genetic-networks/blob/70c55cbeae21a28edb5b0ffb96b4620944fdbb24/OPERATIONS.md#regional-candidate-intervals) can guide a search beyond a study's selected window. That selection leaves the extent of sharing open. Record both the graph and the collection because identical graphs can have different supporting records.

[Genetic Network Discovery and Genetic Kinship](https://github.com/dgoldman0/genetic-network-discovery/blob/e01ce82b08ea845d57103420a6a15d8e45112898/LOCI.md) can nominate groups and compare original marker observations. The atlas would preserve alternatives for reuse across searches. Each fit identifies its input versions, model, reference population, observation errors and exclusions. A split or merger creates new versions with links back to the earlier hypotheses. A new link in the original network requires separate evidence and review.

### How often can a marker contribute?

Partition the observations for a fit into disjoint blocks. Each person, assay and marker observation contributes once to the likelihood of a proposed arrangement. If X occurs in three overlapping reconstructions, all three refer to the same evidence for X. Compare the alternatives against that evidence directly. Multiplying their fitted probabilities together would count X repeatedly. Likewise, a single allele drawn from Bob can come from either copy. Sum over the possibilities before counting his observation.

Disjoint coordinates alone cannot guarantee independence. Nearby alleles can be correlated, relatives can share transmissions and several paths may lead back to one assay. Account for these dependencies in the model and in the units used to estimate uncertainty. Withhold the original observations and all estimates derived from them together. An inferred allele, a graph path or another selection of the same markers supplies no independent confirmation.

## When do two observations come from different people?

Two publications can describe different assays of the same museum specimen. Suppose both records have links to the same four people. Blocking a direct match between the two records still leaves both linked to each neighbor. Counting those links as independent evidence could double the support for a pattern. Putting one record in the fit and the other in the test could also let the model predict an observation from the same person.

Genetic Pattern Atlas uses the original network's reviewed identities, duplicate clusters and unresolved holds **before** choosing contributors, estimating population frequencies or dividing people between fitting and evaluation. The unit for counting carriers is the biological individual. The observations retain their assay and publication provenance.

* When the source has reconciled records, use its designated representative once. Keep all assays of that person on the same side of every holdout. A repeat assay can improve coverage under a model that accounts for shared material. It supplies no additional carrier or independent replication.
* When the source places a pair on hold, keep both endpoints out of automatic inference, including indirect support through third parties, reference panels and controls. Preserve both records for review. A hold can reflect a suspected duplicate, twins or a sample problem. It leaves the biological identities open.
* Require an exact link to the reviewed registry. A different identifier, a matching specimen number or a shared network neighbor alone cannot settle identity. An unresolved mapping requires review before use.

Distinct people can still be relatives. The family and connected-group checks therefore follow the identity check. Record the source release, exclusions and resulting denominators with each fit. A new identity decision can change the admissible observations while leaving every measured link intact. The [family input check](reconstruction/IDENTITY.md) applies these rules separately from the original pilot replay.

## What would establish the value of a pattern?

The [experiments](README.md#explore-the-evidence) ask different questions about the same reconstruction. Choose the prediction and the evidence available at query time before selecting cases. Reserve people and contiguous blocks, repeat the complete search on controls and count unsupported cases, abstentions, gains and losses.

**Can the pattern predict missing alleles?** Compare predictions against the starting pair, individual contributors, pooled predictions and population frequencies. Check the accuracy of stated probabilities. In the [historical families](expansion/README.md), much of the improvement over a single contributor was already available by pooling two predictions.

**Can the pattern find another carrier?** Keep candidates out of the fit. Include absent carriers, opposite copies and matches ending just short of the requested span. The [carrier search](carriers/README.md) benefited from combining contributors with overlapping candidate intervals for every pair. A single consensus performed worse around a withheld parent whose neighbors could share either copy. The [tracking experiments](tracking/README.md) distinguish ranking people from locating their shared DNA.

**Does the arrangement predict something the pieces cannot?** Keep the local evidence fixed. Compare a joint reconstruction with one that preserves individual links but discards their dependence, and with one that begins again across a gap. Ask whether the left side predicts a withheld right side. In known transmissions, test both possible pairings, changes of copy and cases with no evidence connecting the sides. An unwarranted choice between indistinguishable arrangements counts as an error.

**How far does the pattern extend?** Score membership of the core separately from membership on either side. A person sharing 14 of 16 centimorgans fails a search for the full stretch but may help distinguish shorter patterns. Check proposed boundary ranges against known changes and against gaps with no change. Keep an unknown endpoint distinct from an observed end of sharing.

A reproducible pattern would let researchers ask where and when its different extensions occur among sampled people. Assigning a particular ancestor, event or migration requires further evidence.
