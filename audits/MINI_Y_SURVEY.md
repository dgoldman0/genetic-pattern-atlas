# Which local allele patterns can trace a lineage?

**The search found 46 new predictive patterns across 34 intervals on 14 autosomes.** Each pattern predicted every constituent allele in turn in ancient families held out of discovery. For 21 patterns we also found the alleles together on phased modern chromosomes. The remaining 25 lacked a complete alignment to the modern panel. None of the ancient branch comparisons had enough information to establish a genealogy.

The clearest limit on discovery was the original frequency ceiling. **Every new pattern contains at least one allele with a reference frequency from 3% to below 5%.** In a follow-up check, removing just the 3% limit allowed the original pair test to connect all 46 sets of markers. This explains why the older search missed useful material. It leaves open whether a broader pair search would fit the same haplotypes or discover as many useful patterns as the collective search.

[Design before scoring](MINI_Y_SURVEY_DESIGN.md) · [Results](mini_y_survey.json) · [Definitions](mini_y_cores.tsv) · [All two-marker leads](mini_y_pairs.tsv) · [Modern split tests that passed](mini_y_branches.tsv) · [Reproduction](MINI_Y_SURVEY_REPRODUCE.md) · [Atlas queries](../GUIDE.md#query-the-mini-y-survey)

## What counts as a mini-Y here?

The name is an Atlas analogy. A small stretch of an autosome may preserve an identifiable combination of alleles through many generations. Either parent can transmit it, and recombination can give neighboring parts different histories. In the literature, [Kidd and colleagues' lineage-informative mini-haplotypes](https://www.nature.com/articles/ejhg201269) use at least three closely spaced variants, typically within 10 kilobases, and seek loci with little evidence of recombination. Of our 46 new definitions, only 12 span less than 10 kilobases. The median distance between outer markers is 27,156 base pairs. Predictability alone cannot establish a common origin for all copies.

The [regional mini-Y study](MINI_Y.md) used fitted states that passed regional and temporal criteria. Those labels stand. This survey asks three separate questions about exact allele combinations, allowing a lineage to disperse or disappear from the modern sample.

| Question | Evidence required | Result outside flagged intervals |
|---|---|---|
| Does a pattern predict missing ancient DNA? | Hide each position in turn. Every test must show adjusted enrichment, at least three hits across at least two sites, and a positive predictive gain over the discovery marginal. | 47 ancient predictive cores. One is a subset of an earlier marker set. |
| Do the alleles occur together on the same chromosome? | In phased modern donors, require at least four full copies and adjusted linkage for each allele conditional on the others. | All 21 alignable new cores passed. A [diploid follow-up](MINI_Y_DIPLOID.md) placed ten new cores on individual ancient copies. |
| Do distinct branches persist across time? | A split supported by two neighboring markers must replicate in separate carriers. Both states must recur in two ancient periods at least a millennium apart. | No historical branch qualified. |

We added the 47 predictive cores to a separate, queryable Atlas supplement. The catalog retains the earlier definitions. An unmeasured position leaves a comparison unresolved. A failed prediction excludes a pattern from this supplement without deciding whether it ever existed as a haplotype.

## What the search covered

The original search considered 769,254 pairs among 65,451 low-frequency markers. Of those pairs, 759,721 lacked the required joint observations, 1,955 missed the remaining screen and 7,578 passed. The resulting 3,131 connected components on 8,425 markers yielded 3,204 fitted states. Of these, 1,140 used at least three markers. Study 73 designated 123 regional mini-Ys. An independent regional qualification retained 93 states.

Study 87's 957 fitted alternatives occupy 897 distinct marker sets. Compared by positions with the original Atlas, 765 states use identical sets, 80 regroup existing markers, 104 add markers and eight use entirely different ones. Six of the 271 regional pairs appear inside larger Study 87 sets. We included both catalogs, all their triples, and the searches below. A new core has a marker set that neither catalog contains, even as a subset. The new tests use the reference-minor allele at each position. Two fitted profiles on one marker set can still differ.

| Discovery route | Scope before validation | Ancient predictive cores |
|---|---|---|
| Revisit fitted sets and their subsets | 12,236 distinct unflagged definitions | 1 subset |
| Extend isolated pairs | 286,221 additions ranked around all 2,064 pairs, including common markers | 1 new core |
| Combine evidence without a pair threshold | 35,005,929 triples and 230,386 groups of four to eight markers | 47 cores |
| Search from dense blocks into their flanks | 13,801 templates in 3,660 windows | 0 cores |

Routes overlap. The search ranked every eligible triple below 5% frequency within one centimorgan, a unit of genetic map distance. It also ranked larger groups around focal markers. It retained leading candidates at different spans and checked the collective support of the weakest member. The larger groups were a directed search through promising neighbors. The survey did not enumerate every larger combination or every allele orientation. Of 208,139 eligible transversions, 79,396 entered the below-5% search.

After deduplication, 157,974 definitions entered validation. Of 63 that passed every ancient marker test, 16 fell near a centromere, in the chromosome 17 inversion interval or in a region of unusually low recombination. These remain in the detailed archive. Of the 47 admitted cores, the 46 new ones include 35 triples, seven groups of four, one of five, two of six and one of seven. Overlapping spans can reuse carriers and markers. Even the 34 merged intervals need not represent independent histories.

### What became of the 271 regional leads?

We found a candidate extension for every pair. For 118 pairs at least one unflagged proposal had three target hits across two evaluation sites. Only 16 pairs had any proposal whose observed counts allowed it to reach the first adjusted threshold for the added marker. None passed that test. Of 33 pairs with an alignable extension, 19 had at least one extension supported by modern phase. This is evidence worth retaining for linkage. The ancient data did not establish the extensions.

Among all 2,064 pairs, six had an extension that predicted the added marker and one passed all the ancient tests. That chromosome 8 extension came from outside the 271. It also appeared in the collective search and lost 11.49 natural log units to the best single marker. Its original component is `rcl_3b0139fff590ce3d`.

### Which discovery rule mattered?

Of 47,851 new, unflagged proposals made entirely from markers below 3%, none passed every ancient test. Among the 46 new cores, 44 lacked even one original passing edge. For 44, fewer than two positions were eligible at the old frequency limit.

The [post-result diagnostic](MINI_Y_DIAGNOSTIC.md) restored the original 8,273 catalog people, site division, matching procedure, masks and half-centimorgan pair limit. The original edges among eligible positions agreed exactly. With just the frequency condition removed, qualifying internal pairs connected each new set. The [assay and pair checks](mini_y_diagnostic.json) include all tested edges, the two joint counts, reference frequencies and allele sequences. This check used the selected results and supplies no independent replication.

### What did dense templates contribute?

The [sweep survey](SWEEPS.md) found that two copies of a well-resolved block can predict flanking alleles. Here we required prediction of an entire newly nominated group of low-frequency targets outside the block. Of 1,302 templates with enough confident discovery calls at each copy count, the search produced 2,975 template and flank combinations. Only 233 combinations had three or more observations at every dosage for every target in evaluation. One showed strictly increasing frequencies at all targets. None passed the corrected block test. The stronger requirement on several rare targets limits how far the earlier single-target result carries.

## How much did the patterns predict?

The 2,069 reference people supplied frequencies and ancestry axes. Discovery used 7,999 representatives of connected family groups. The 587 evaluation representatives came from groups outside both discovery and reference. We estimated a two-copy model using visible markers and learned the target rates in discovery. We then tested enrichment on measured targets in evaluation, conditioning on assay, coverage and ancestry estimated without the target chromosome. The public collection has contributed to earlier studies. This separation protects the new fits within the present survey.

We allocated a total error budget of 0.05 across the six test families in the [design](MINI_Y_SURVEY_DESIGN.md#tests-and-error-budget). Each used Holm adjustment, with a separate 0.01 allocation for the weakest prediction across all positions. Conditional tests assume observations are exchangeable within strata. Unmeasured structure, remaining kinship, damage and phase error can affect that assumption.

Of the 143,557 unflagged definitions, 482 passed the designated ancient target and 2,183 showed modern linkage. Requiring both gave 70, including 64 new definitions. This earlier criterion can leave other markers untested. The supplement requires success at every position and allows ancient-only evidence.

For 44 of the 46 new cores, the sum of held-out log scores across positions exceeded that of the best visible single marker chosen in discovery. Two lost ground. The difference was +1,311.09 natural log units over 48,440 paired predictions. These comparisons reuse people, markers and overlapping definitions. We selected the cores using the same evaluation set for the marginal comparison, so the gain is descriptive.

An exact observation means all the proposed alleles were measured in one person. Among the 46 new cores, 45 had such an observation in evaluation, 32 had observations at least 2,000 years apart by sample mean date, 29 appeared in multiple broad regions and 22 met both the time and regional descriptions. One definition predicted all its markers from partial observations without a complete evaluation example. The ancient calls can sample different chromosome copies. Dates bound what we observed and leave continuity between samples open.

## What the overlapping trees resolved

We reconstructed local unrooted splits wherever neighboring markers allowed them. Under a single change per site, two biallelic sites showing all four combinations cannot share a single tree. Recurrent mutation and errors can also produce that conflict. We used the [four-gamete compatibility criterion](https://pmc.ncbi.nlm.nih.gov/articles/PMC1456386/) to retain overlapping stretches with compatible splits, leaving ambiguous branches unresolved. The ancient-only analysis used overlapping windows of up to four flanking markers and the people measured throughout each window. Those splits describe observed people. The phased analysis partitions chromosome copies.

After pedigree screening, we chose one chromosome per donor from 1,399 public Phase 3 donors. We used 901 donors for tree construction and 498 for branch validation. The separate modern linkage screen used the full 1,399. Among 2,183 phased definitions, 1,362 had a conflict between neighboring splits. We tested a branch only when two positions marked the same split, predicting the allele on the right from the one on the left. Of 1,297 modern predictions, 35 passed across 33 definitions. They reduce to 14 distinct oriented marker pairs. None belonged to the admitted ancient cores.

For example, at chromosome 1, positions 229,962,416–229,988,711 on GRCh37, the two tags agreed in all 47 reserved modern carriers. Thirty-six carried one state and eleven the other. Only one ancient carrier had both tags measured. Even this clear modern comparison supplied almost no evidence about ancient branching.

The table preserves the original results. [Correcting the allele coding of the modern predictions](MINI_Y_DIPLOID.md#correction-to-the-earlier-historical-counts) raised the count with both states observed at least twice from 60 to 62. The other totals and the historical decision stand.

| Ancient branch evidence as archived | Across both routes | On admitted cores |
|---|---:|---:|
| Predictions tested | 38,669 | 15 |
| At least four carriers measured at both tags | 647 | 9 |
| Largest number of paired observations | 15 | 11 |
| Both concordant states observed at least twice | 60 | 1 |
| Both states represented before or at 1000 BCE and from 1 CE onward | 4 | 0 |
| Smallest possible one-sided probability given the strata and margins | 1/6 | 1/2 |
| Historically supported branches | 0 | 0 |

There were no usable paired observations for 23,422 comparisons. Even the most favorable possible overlap in the remaining comparisons could not reach 0.05 before correction. In a synthetic control with perfectly linked, balanced tags in a single stratum, 0 of 200 trials with 16 carriers passed the initial threshold of 0.0025 divided by 38,669. At 32 carriers, 199 of 200 passed, and at 64 carriers all 200 passed. No independent-tag trial passed in 1,000 attempts. Real strata further reduce power. The experiment resolves the shortage of informative observations more clearly than the historical trees.

## Controls and an independent question about use

Repeating the search after independently shuffling ancient markers and missing calls within matched strata produced 77,485 candidates. No designated ancient target, all-marker test, dense combination or historical branch passed. The control retained the earlier dictionaries and the actual modern panel. It therefore still found 1,253 unflagged modern linkage signals and 31 supported modern branch predictions. This single replay checks the search for obvious failures. The error bounds come from the conditional tests and their assumptions.

Separately, we reconstructed the 51,584 simulated donor-only placements at 2% ancestry in Study 90. Each row below uses the **older** catalog. We counted placements supplying weak clues on at least three chromosomes and compared pooling with the strongest clue after balancing donors, sites and source groups. A donor can contribute several placements. Accuracy requires both sides of a source comparison.

| Older candidates | Placements | Donors contributing to accuracy | Pooled | Strongest clue |
|---|---:|---:|---:|---:|
| 93 regionally requalified states | 0 | 0 | Unmeasured | Unmeasured |
| 1,140 states with at least three markers | 76 | 11 | 85.0% | 85.0% |
| All 3,204 states | 337 | 109 | 54.3% | 55.2% |

The 76 placements involved 37 donors. Only two source contrasts had both sides represented, leaving 11 donors. Their identical scores yield a degenerate bootstrap difference. That small sample cannot establish equivalent accuracy. With all states the pooled difference was −0.89 percentage points, with a 95% site bootstrap interval of −6.10 to +4.42 points. The increased availability in this simulation leaves the ancestry accuracy of the new cores untested.
