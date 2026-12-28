# Which patterns in historical DNA recur together at other sites?

The atlas found 22 relationships between observed marker combinations on different chromosomes. **All 22 predicted which combinations would have higher partner frequencies at other sites. None exceeded the local background control.** The [primary test](DESIGN.md) therefore failed. The predictions carry information across samples, but the evidence leaves open how much of that information comes from differences among the populations sampled.

## One branch predicts two distant patterns

Consider the six-centimorgan interval starting at 64 centimorgans on chromosome 19. The search held the state of the middle marker fixed. Each of its two neighbors could have either of two observed allele states, giving four combinations. Both distant patterns were most frequent with one combination, code 2 on both flanks. The other three combinations together gave the comparison rate.

| Distant pattern, by interval start | Discovery, both 2 | Discovery, others | Held-out sites, both 2 | Held-out sites, others |
|---|---:|---:|---:|---:|
| Chromosome 12, 112 centimorgans | 175/370 (47.3%) | 89/773 (11.5%) | 140/335 (41.8%) | 84/803 (10.5%) |
| Chromosome 6, 168 centimorgans | 184/383 (48.0%) | 127/808 (15.7%) | 125/356 (35.1%) | 120/851 (14.1%) |

Each denominator counts observations with the specified middle allele and all five markers available for that link. The partners have different missing observations. These two predictions share evidence and give no count of how often both partners occurred together in a single sample. The original assay can supply just one allele per marker. The three calls on chromosome 19 may come from different physical copies.

The [offline graph](REPRODUCE.md#explore-the-graph) opens on this example. Select the chromosome 12 partner to see all nine branches that nominated it. The [marker table](evidence/patterns.tsv) gives exact locations and alleles. The [discovery counts](proposals.tsv) and [held-out counts](evidence/replication.tsv) preserve the four combinations separately in order 00, 02, 20 and 22.

## What did the search have to discover?

The public historical matrix contained 14,471 profiles. The registry screen retained 11,215 eligible profiles in 9,455 connected groups. We kept one representative per group, applied site and date exclusions and capped contributions at eight per recorded site. The [split](selection.tsv) assigned 877 people to reference frequencies, 573 to learning sequence patterns, 2,793 at 1,042 sites to discovery and 2,813 at 1,025 other sites to replication. Recorded links helped separate the samples. The search had no proposed relationship, target location or list of carriers.

We supplied a grid of intervals on the 22 autosomes, assigned odd chromosomes to branches and even chromosomes to partners, and allowed [14 ways](../guidance/README.md) to divide the four combinations into higher and lower rates. The direct search chose markers in the reference sample, favoring variables whose frequencies differed among source networks. It compared 218 branches with 212 possible two-marker partners. All 46,216 comparisons had sufficient observations. It retained the leading branch on each odd chromosome and its two strongest partners on distinct chromosomes. The [sealed list](seal.tsv) fixed these choices, the predicted groupings and the discovery rates before replication.

At the held-out sites, all 22 predictions improved on a single pooled rate. Allowing each comparison to choose freely again recovered the predicted grouping every time. This tests the grouping at the chosen locations. It does not establish whether a new search across all locations would prioritize the same links.

| Prediction from discovery | Lower error than comparator | Same error | Higher error |
|---|---:|---:|---:|
| Grouping compared with a pooled rate | 22 | 0 | 0 |
| Grouping compared with the better single flank in discovery | 16 | 6 | 0 |
| Grouping compared with adding the two separate flank effects | 14 | 0 | 8 |

Six predictions used a single flank. In the other 16, one combination stood apart from the other three. None selected a diagonal pairing. Twelve improved on both simpler flank models. The [individual decisions](evidence/decisions.tsv) give the change in mean squared prediction error for each comparison. Positive values favor the grouping.

## Why did the primary test fail?

The marker selection favored differences among source populations. If several alleles are common in the same populations, their association can recur across disjoint sites whenever those sites sample a similar mix of populations. The [two controls](evidence/controls.tsv) ask how unusual the strongest recurring association would be under different restrictions on who can exchange their even-chromosome observations. Each of 199 shuffles per control repeated selection and testing, preserving the correlations among all the potential partners. Each prediction faced the strongest result of each complete shuffled search.

When the control matched only assay class and coverage, no shuffled maximum reached even the weakest of the 22 joint scores. Each adjusted probability was 0.005. Further matching on site, source network and millennium produced a median maximum score of 12.454. The strongest real score was 12.327. The smallest adjusted probability was 0.720, well above the 0.05 limit. **No association, two-partner branch or higher-order interaction passed.**

The local control also had limited freedom to rearrange the observations. Only [1,417 of 2,793 discovery observations and 1,465 of 2,813 replication observations](evidence/shuffles.tsv) had eligible exchange partners. The median shuffle moved 931 and 932 respectively. A genuine association could persist in the fixed observations. The result leaves both the contribution of local background and the power to detect additional structure uncertain. Recorded site names can also overlap in geography and undetected relatives can remain.

## Which relationships recur as a group?

This [exploratory review](evidence/network.tsv) used the discovery nominations after the primary decision. Seven distinct partner patterns accounted for all 22 links. Branches on chromosomes 7, 13 and 19 selected the same two partners on chromosomes 6 and 12. Two other branches, on chromosomes 3 and 11, shared partners on chromosomes 2 and 12. That gives four unordered pairs of branches with identical partner sets.

| Feature of the discovery graph | Observed | Technical shuffles at least this large | Local shuffles at least this large |
|---|---:|---:|---:|
| Branches pointing to the most frequent partner | 9 | 0/199 | 42/199 |
| Branches choosing the same high combinations for both partners | 11 | 0/199 | 77/199 |
| Pairs of branches sharing both partners | 4 | 0/199 | 116/199 |

The controls counted the same features anywhere in each shuffled graph. The identities of particular chromosomes were free to change. These are descriptive frequencies for features noticed after scoring. Testing the graph itself would require fixing a prediction about its connections and evaluating it on fresh evidence. The held-out observations have already served to test the individual links.

## What happened to longer sequences?

The second search used [inferred patterns](../structures/vertices.py) in three neighboring six-centimorgan intervals, with gaps of two centimorgans between them. It found 46 branches and 193 possible partners. **All 8,878 comparisons lacked support.** The [follow-up count](evidence/support.tsv) shows why. Although 1,540 reached the combined requirement of 80 units of membership weight, every comparison needed at least 12 units for each of the four combinations. In every comparison at least one combination had 0.475 units or less. In the direct marker search the median size of the smallest group was 119 observations.

The historical result therefore concerns short, directly observed combinations. The study could not evaluate associations between the longer inferred sequences. It also leaves open whether the atlas can learn new forms of relationship outside the 14 supplied groupings.

The [summary](evidence/summary.tsv) records both searches. The [reproduction guide](REPRODUCE.md) covers the inputs, checks and graph.
