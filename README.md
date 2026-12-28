# Genetic Pattern Atlas

A short stretch of DNA can occur within several longer ones. People who share the middle may match different groups on either side. **Which pieces travel together on one chromosome copy, and when can we tell?**

Genetic Pattern Atlas is a research prototype for reconstructing these patterns from incomplete observations. The [proposed graph](DESIGN.md) connects people to possible inherited patterns and records how shorter patterns fit into longer ones. It keeps competing explanations when the same local matches allow different arrangements. Across chromosomes we can also ask whether several matches point to the same family or to different families.

We can also start with the patterns themselves. Suppose a short stretch has two common extensions on each side. Does a particular combination of left and right predict a separate stretch on another chromosome, even when neither side predicts it alone?

The [public historical networks](https://github.com/dgoldman0/genetic-networks) supply reviewed identities and reported comparisons. The [Genetic Network Discovery toolkit](https://github.com/dgoldman0/genetic-network-discovery) helps find overlaps and compare the marker observations. The atlas uses those records to make predictions that can be checked in other people.

## What the evidence supports

**Does linking short-LD haplotypes to multi-cM IBD cores add information beyond either builder alone?** Generalizing the graph store ([schema v2](cross_scale/README.md)) to separate vertex fit provenance from projection cohorts enabled `2,260` leak-free cross-scale edges across chromosomes 20–22 (`960` interior `contains_scale`, `973` flanking short-LD, `327` competing-copy branch edges) under a five-role nuclear-family-isolated split, passing `4/6` pre-registered criteria and reproducing byte for byte. Copy-resolved `ibd_clade_v2` lifted same-network carrier AUC over single-consensus `ibd_v1` (`0.8367` vs. `0.8033`; `max_pair` `0.8817`) and reversed the allele-prediction order under strict leave-one-1cM-block-out evaluation (`0.092017` Brier vs. `0.094053` `max_pair_loo` and `0.097751` `chr1–19` PCs; `12/19` cores beating `max_pair_loo` with `15%` short-LD blending). Adding non-IBD flanking 0.5 cM `short_ld` haplotypes rescued 50%-masked sparse cores (`0.7913` to `0.8182` same-network AUC, `10/19` wins, `2` ties, `7` losses) and edged full cores upward (`0.8367` to `0.8444`), whereas general-population core-to-flank Brier prediction missed permutation significance (`0/60`, `min p_max = 0.110`) and `0` two-copy cores held enough evaluation carriers of both copies on three chromosomes.

**Can one inference-agnostic store host both IBD-clade and short-LD vertices?** In the [chromosomes 20–22 dual-builder pilot](atlas/README.md), one durable four-record store (`870` blocks, `1,136` vertices, `1,433,510` incidences, `751` edges) hosted both IBD-seeded multi-cM cores (`208` cores, `19` two-copy splits, `178` variable-length flanking branches) and 0.5 cM multi-marker local haplotypes (`597` templates across `167` windows, `115/154` supported 1.5 cM compound branches), reproducing byte for byte across worker counts. Against 10 out-of-chromosome ancestry PCs (chromosomes 1–19), local vertices carried genuine local information: 0.5 cM haplotypes beat ancestry PCs on masked within-window markers (`99/167` windows, `+0.001463` mean Brier gain), and IBD cores outperformed ancestry PCs on same-network carrier discrimination (`0.8985` vs. `0.8156` AUC across `19` evaluated cores; `max_pair` reached `0.9300`) and allele prediction (`13/19` cores, `+0.002514` gain). Across chromosomes, `45/45` raw short-LD nominations beat pooled prevalence (`+0.008736`), but chromosomes 1–19 ancestry PCs explained nearly four times as much (`+0.033849`), leaving `0/105` ancestry-adjusted or branch pairs above 199 PC-stratified permutations and `0` IBD pairs reaching the eight-carrier floor on three chromosomes.

**Which patterns recur together in historical DNA?** In the [historical search](empirical/README.md), the atlas chose 22 links between marker combinations on different chromosomes. At 1,025 sites excluded from discovery, all 22 predicted which combinations would have higher partner frequencies. Three branches even selected the same two distant partners. Shuffling observations within local groups frequently produced similarly strong links and shared partners. No prediction passed the local control. The longer inferred sequences had too few observations to test.

**What can a starting pattern reveal?** In [fresh simulated searches](guidance/README.md), supplying two locations raised full recovery of a proposed kind of relationship from 29 to 184 of 256 cases with historical gaps in coverage. Most of the gain came from calibrating the cutoff for the narrower search. All 202 reports identified the right grouping, but 18 missed the requirement for recognizing which observations carried the patterns. Starting with only one location, the atlas also followed a relationship to a second partner on a third chromosome. Both steps succeeded in 126 of 128 trials with both copies visible and 21 with historical gaps.

**Can the atlas discover a relationship between patterns?** In a [blinded simulation](structures/README.md), we reversed which combinations of extensions predicted a distant pattern while keeping every pair count among the planted patterns fixed. The search found the locations, patterns and correct direction in 249 of 256 searches with both chromosome copies visible. It recovered 212 with one allele per marker and 64 with historical gaps in coverage. With those gaps, 9 of 73 reports were wrong. The search knew the form of the relationship. The single-allele results establish co-occurrence in the simulation and leave the physical copy unresolved.

**Which matches belong together across chromosomes?** In [simulated searches](multilocus/README.md), four matches could involve one group or split evenly between two. Keeping the matches grouped gave 74.2% credit for distinguishing those arrangements, compared with 51.4% for a single total. Ties and unsupported comparisons received half credit. Using the strongest individual comparison at each stretch and keeping the groups gave 73.8%. When the search had to nominate both groups, it did so in only 6 of 512 evenly split cases. A high rank for a person can leave the second connection uncertain.

**Who shares which copy?** A parent may match several people through different copies of the same stretch. We [repeated 93 searches](copies/README.md) where the parent was hidden and the contributors had few recorded links to one another. The two-copy model ranked the child first 49 times, the earlier consensus 34 times and the strongest individual comparison 42 times. The gain over a single pattern held up in the paired comparison. The advantage over individual search remained uncertain. With the child removed, the two-copy model nominated someone in 8 of 93 searches (8.6%), above the study's 8% limit.

**How far does a match help?** Across [143 historical children](extent/README.md), keeping the estimated copy assignment from the central stretch reduced prediction error on the neighboring DNA by 1.19% compared with giving both copies equal weight. The calculation used 8 centimorgans on each side. In simulations, the cutoff for declaring sharing detected only 17 of 2,112 true continuations. A stretch can help prediction while its extent remains unresolved.

**When does combining people help?** Where every pair had overlapping candidate intervals, the [single-pattern search](carriers/README.md) recovered 113 of 150 withheld people at the study's cutoffs, compared with 71 using the strongest individual comparison. With the target removed, the two methods nominated someone in 10 and 8 of 150 searches respectively. In a [separate prediction test](expansion/README.md) across 87 children, fitting two contributors together reduced error by 0.73% relative to using one. The estimated 0.29% improvement over averaging two separate predictions remained uncertain.

**What connects two sides of a gap?** In [33 historical sibling trios](flanks/README.md), observations on the left improved predictions on the right in every trio. Error fell by 0.76% compared with starting afresh. Carrying both sibling links across the gap jointly gave no measurable advantage over carrying them separately. In [simulations with known local patterns](flanks/README.md#which-left-and-right-patterns-were-on-the-same-copy), four children often distinguished two possible pairings. Concealing a break in the connection still led to confident choices in 51.4% of trials with four children and 16 centimorgans on each side.

**Finding the person leaves the extent of sharing open.** When only the chromosome was supplied in [5,306 historical searches](tracking/README.md#what-if-only-the-chromosome-is-known), the recorded partner ranked in the first ten in 81.9% of cases. The search also located the recorded stretch in 16.2%. These tests recover previously selected comparisons. The reliability of new matches and the positions of their endpoints remain open.

## Explore the evidence

| Question | What to read |
|---|---|
| Can leak-free cross-scale edges link short-LD haplotypes to copy-resolved IBD cores? | [Cross-scale store v2 & chr20–22 *cis* pilot](cross_scale/README.md) and [design](cross_scale/DESIGN.md) |
| Can one inference-agnostic store host IBD-clade and short-LD vertices beyond ancestry PCs? | [Dual-builder chr20–22 pilot](atlas/README.md) and [pilot design](atlas/DESIGN.md) |
| Which combinations predict patterns at other historical sites? | [Historical pattern search](empirical/README.md) and [interactive graph](empirical/REPRODUCE.md#explore-the-graph) |
| What does the atlas discover from one starting interval, a sequence or a proposed relationship? | [Starting patterns and alternative groupings](guidance/README.md) |
| Can two extensions together reveal an association that each hides alone? | [Discovery of compound patterns](structures/README.md) |
| Can separate patterns distinguish two family connections at the same site? | [Cross-chromosome comparisons](multilocus/README.md) |
| Can a child be found through either of a missing parent's copies? | [Two-copy carrier search](copies/README.md) |
| Does sharing continue to the left or right of a central match? | [Neighboring stretches and copy assignments](extent/README.md) |
| Which left and right extensions travel together on one copy? | [Known pairings and historical siblings](flanks/README.md) |
| Can a reconstructed pattern find carriers that pairwise search and pooling miss? | [Multi-contributor carrier search](carriers/README.md) |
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
