# Which parts of a genetic pattern stay associated across time?

Only the shortest scale met the [predefined transfer criterion](CONCORDANCE_DESIGN.md). Within a half-centimorgan window, associations among four blocks in earlier families favored the same grouping on different markers in later families. Yet simply pairing neighboring blocks predicted more of the later winners. The evidence supports local structure. It gives little reason to treat the inferred grouping of each window as its own reliable branch.

Larger patterns show a different kind of continuity. In 24 previously selected worldwide patterns that retain population structure, every pattern had at least one constituent active in all five periods, and 21 also had constituents whose activity varied. Across the wider set of 604 complete patterns, the association of their parts was strongly sensitive to adjustment for population background, assay and coverage. The adjusted test failed to distinguish persistence from the shuffled comparison.

These findings describe relationships among the parts of patterns. Neither a stable core nor a change of grouping identifies transmission, a fusion, or the people through whom a pattern passed.

## What the graph can resolve

The [history graph](../HISTORY.md) lets one ask separately whether patterns nest, whether the same parts remain active and whether their associations recur in other families. Strict nesting would allow any two sets of constituents to be disjoint or one to contain the other. All eight hierarchy analyses contain pairs that intersect without satisfying either condition.

For example, the worldwide analysis that allows short templates and retains population structure has 237 definitions. Of 27,966 pairs, 14,308 were disjoint, 1,286 nested and 12,372 overlapped without nesting. The corresponding analysis after ancestry adjustment also contained such overlaps, 83 of 496 pairs among 32 definitions. The search itself promoted shared cores and enlarged existing sets. These counts show why a single rooted tree cannot represent the catalog's memberships as clades. They cannot measure the rate at which lineages merged.

In the [evolution report](EVOLUTION.md), 28 named sets had enough detail to follow individual constituents. Its activity lists describe the first fitted module in each period. The 24 worldwide ancestry-inclusive sets drew on 96 distinct constituents. Counting each constituent once per definition gives 328 positions, of which 162 were active in all five periods and 166 in some periods. The median overlap between consecutive active sets was 0.917, measured as the size of their intersection divided by that of their union. The sets matched exactly in 43 of 96 transitions. Only three of 24 patterns kept their full membership active throughout.

The remaining four sets comprised one worldwide ancestry-adjusted call and three West Eurasian calls. None had consecutive periods with activity in both. One West Eurasian record had three underpowered periods. These gaps provide no estimate of turnover. The report's weak activity labels count as active in this description.

## How the transfer test works

For any four parts A, B, C and D, the competing pairings are AB with CD, AC with BD and AD with BC. Each pairing scores the average correlation of its two pairs in the same families. The earlier catalog nominated a pairing only when it led the runner-up by at least 0.02. The later families could favor that pairing, favor another, or provide too little separation or variation to decide. Comparing these results across distances borrows the idea of [counting informative agreements](https://pubmed.ncbi.nlm.nih.gov/32365179/). The parts are measured features of human autosomal patterns. A pairing is an association hypothesis.

The catalog provided 4,097 nuclear-family representatives before astronomical year zero for nomination and 4,176 from year zero onward for later normalization. Separate families in the fit partition supplied 872 earlier and 981 later representatives. Reference people supplied background estimates. Each comparison required 80 complete families and eight effective positive deviations per feature. Periods use mean dates, so cases near the boundary can change sides under dating uncertainty. The samples and template definitions had already contributed to earlier work. This is an internal exploratory comparison.

Of 3,660 catalog windows, 1,180 had fewer than 16 markers and 2,480 entered the experiment. A replay checked their order, nonoverlap and 57,585 distinct marker columns. The four template tests used separate halves of each marker block in discovery and evaluation. The selected patterns used previously fitted carrier states for their whole constituents on the same markers across different families. All 7,008 distinct quartets from those patterns involved four chromosomes. Of these quartets, 700 occurred in more than one pattern's sample and each counted once.

### Worldwide results in the later families

The primary outcome measures how much the earlier pairing's mean product of standardized features exceeds the average of its two alternatives. The calculation includes adequate comparisons even when the late grouping is unresolved. It averages first over comparisons within each family and then across families within each site, giving sites equal weight. Positive scores favor the earlier pairing. The threshold required a positive score above the shuffled result and a one-sided site sign probability at most 0.01 across five primary comparisons.

| Parts compared | Tried | Nominated | Late eligible | Same / decisive | Other | Unresolved margin | Gain | Shuffled gain | Site probability |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Four blocks in 0.5 cM | 2,480 | 1,786 | 1,786 | 610 / 1,339 (45.6%) | 729 | 447 | 0.01355 | −0.00176 | 0.0001 |
| Four linked windows within 2.5 cM | 1,224 | 483 | 483 | 108 / 285 (37.9%) | 177 | 198 | 0.00312 | −0.00391 | 0.3192 |
| One chromosome, gaps of at least 10 cM | 2,312 | 598 | 598 | 97 / 279 (34.8%) | 182 | 319 | −0.00662 | −0.00133 | 0.7625 |
| Four chromosomes in map order | 2,480 | 660 | 660 | 116 / 350 (33.1%) | 234 | 310 | −0.00848 | −0.00005 | 0.7760 |
| Four constituents of selected patterns | 7,008 | 3,106 | 3,084 | 769 / 1,971 (39.0%) | 1,202 | 1,113 | 0.00165 | 0.00178 | 0.3075 |

A centimorgan (cM) measures genetic map distance. The early losses all came from small margins. In late evaluation 22 selected quartets lacked variation and none failed the family count. A total of 975, 972, 972, 971 and 981 families respectively contributed to the five scores across 195 site labels. The partition uses normalized site names and falls back to the source network when a name is missing. The sign test assumes independent site effects symmetric around zero. The 9,999 random sign reversals give a minimum reported probability of 0.0001. Deleting any one site changed the local score by at most 0.00138.

Agreement counts and the primary score answer different questions. Counts give each decisive quartet one vote and discard small late margins. The score retains the size of the advantage, includes close contests and gives sites equal weight. Overlapping quartets and site structure make a binomial test against one third inappropriate.

### Comparison rules and controls

The positional rule always chooses the most common early pairing for the scale. It competes on exactly the same decisive late cases as the learned rule. The earlier-family check uses different families from the same broad period as discovery. The shuffled control repeats the whole search after independently exchanging each measurement and its missingness within role, period, original time interval, region and assay. Its nominations therefore differ from the main search.

| Scale | Learned rule, late | Positional rule, late | Learned rule, early | Shuffled search, late |
| --- | ---: | ---: | ---: | ---: |
| Local | 610 / 1,339 | 716 / 1,339 | 603 / 1,345 | 203 / 595 |
| Linked | 108 / 285 | 105 / 285 | 107 / 283 | 83 / 265 |
| Distant | 97 / 279 | 98 / 279 | 105 / 324 | 197 / 573 |
| Four chromosomes | 116 / 350 | 101 / 350 | 119 / 362 | 208 / 592 |
| Selected constituents | 769 / 1,971 | 705 / 1,971 | 914 / 2,105 | 503 / 1,571 |

## What explains the apparent continuity?

**Physical order predicts much of the local association.** The most frequent early local grouping joined the first two blocks and the last two. Always choosing that grouping would have matched 716 of 1,339 decisive later results (53.5%). Using each window's own early winner matched 610 (45.6%). In the [individual records](#verification-and-reproduction), the two rules differ on 530 decisive windows. The learned grouping won 159 of these, the adjacent grouping won 265 and the third option won 106. The local score measures an advantage over the two alternative pairings averaged together. It does not establish an advantage over physical order.

**Marker choice matters.** Reusing the same markers in different families raised local agreement to 1,244 of 1,429 (87.1%) and linked agreement to 157 of 286 (54.9%). New markers gave much weaker agreement at both scales. The earlier families in the fit partition also showed only 603 of 1,345 local agreements on new markers (44.8%). Thus a change of families and markers alone can produce much of the apparent disagreement across time. Assigning those differences to historical recombination would overstate what this test identifies.

**The previously selected patterns were especially sensitive to background adjustment.** With raw standardized measurements, 1,079 of 1,645 decisive later groupings repeated (65.6%), with a site score of 0.04635. After adjustment, 769 of 1,971 repeated (39.0%). A fixed positional guess matched 705 of 1,971 (35.8%) in this analysis. Here position follows the ordering of constituent identifiers and has no necessary physical meaning. In the adjusted test, the small positive site score fell below the shuffled score. The shuffled search itself produced 503 agreements in 1,571 decisive comparisons (32.0%).

Adjustment changed which pairs qualified. The percentages describe two searches with different denominators. The model combines ten background ancestry components from outside each feature's chromosome with assay and local and genome-wide coverage. Other constituents can contribute to the ancestry estimate. These results leave open both residual population effects and the possibility that adjustment removes part of a real association. The data do not isolate a causal share attributable to ancestry alone.

**A second measure of shape gives a similar ordering at the extremes.** [Four-point distance departure](https://pubmed.ncbi.nlm.nih.gov/12446797/) is zero when the two largest paired distance sums agree and increases toward one as the middle sum approaches the smallest. The later local median was 0.367 versus 0.505 after shuffling. The medians for linked, distant and cross-chromosome comparisons were 0.469, 0.510 and 0.474 respectively. For selected pattern constituents the median was 0.443 versus 0.444 after shuffling. These are descriptive measures of distances between feature vectors. They provide neither a fraction of tree ancestry nor a count of exchange events.

Two sensitivity checks retain the same broad result. In West Eurasia the local score was 0.01373 across 130 sites, while the selected-pattern score was 0.00200 (site probabilities 0.0005 and 0.1718). The regional analysis used worldwide normalization. Limiting each set to windows available at every scale left 1,171 local, 1,160 linked, 120 distant and 148 cross-chromosome comparisons. Only the local score remained clearly positive (0.01165, site probability 0.0049). The latter two groups retained just 13 and 18 decisive results. This restriction gives a small, uneven comparison and cannot establish a universal distance boundary.

### The named branch candidate

The [branch audit](AUTOSOMAL_BRANCHES.md) reported six diagnostic parts of a group with 24 loci on 15 chromosomes. The six comprise two core components, one first extension and three second extensions. Six of the 15 possible quartets include both chromosome 2 loci. Nine span four different chromosomes. The full 24-member set cannot be reconstructed from the diagnostic list.

The unadjusted search nominated seven groupings, six of which repeated. In the adjusted worldwide search, each quartet had 3,673 to 3,836 complete early families and sufficient variation, but none separated the top two pairings by 0.02. The result is zero nominations and **no later test**. In the West Eurasian sensitivity analysis one of three nominations repeated. The original branch comparison used windows from 500 to 2000 CE. The present split places those windows together in the later period and asks whether an earlier grouping anticipated them. It cannot adjudicate the original test of persistence within those windows.

## Verification and reproduction

The [design](CONCORDANCE_DESIGN.md) was committed at `5c6b8f6` before empirical scoring. The initial default bundle failed the catalog pin, and a preparation attempt applied a length operation twice when counting the shared windows. Both stopped before scoring. The corrected run used the explicit Tàrrega-inclusive bundle. No threshold changed. Runs with ten and six workers on Python 3.13.18 and NumPy 2.5.5 took 112 and 143 seconds and produced identical summaries and compressed records.

The [compact report](concordance.json) gives input digests, environments, all comparison counts and controls, scores, membership overlaps and decisions. Its SHA-256 is `8200463b61219d188b7f6f6ee26fb8e9709dc997fb6c04efeb66ce3210ee5384`. The external compressed ledger contains 15,519 rows (891,635 bytes), with SHA-256 `ffa4d66cfb17ce47a54d7d1bc5cfb262748388f26b26ca54811e06616f009b72`. Both the local and compute archives retain the graph under `history/<graph digest>/` and the study files under `concordance/<summary digest>/`. To restore a missing local copy, copy the matching directory from the compute archive under `genetic-pattern-atlas/archives/` to a fresh local archive path. Preserve any copy with a verification failure for investigation.

Use the [history builder and manifest comparison](../HISTORY.md#build-and-query) to obtain `STORE` and `GRAPH`. Set `ARCHIVE` to the archive root, normally `work/archives`. The following checks require only the standard library.

```sh
RESULT="$ARCHIVE/concordance/8200463b61219d188b7f6f6ee26fb8e9709dc997fb6c04efeb66ce3210ee5384"
cmp audits/concordance.json "$RESULT/summary.json"
python3 -BS -m audits.verify_concordance --history "$GRAPH" --ledger "$RESULT/quartets.jsonl.gz"
python3 -BS -m audits.verify_concordance --history "$GRAPH" --ledger "$RESULT/quartets.jsonl.gz" \
  --pattern hpat_e8c28b2b2ba6
```

The verifier checks the digests, pattern membership, sample sizes, adjusted counts and median distance departures. The optional pattern lookup lists the four constituents in A, B, C, D order. Only rows marked `nominated` enter the reported early and late comparisons. The compressed records store the pairing code, number of complete families, winning margin and distance departure for each phase. Codes 0, 1 and 2 give AB with CD, AC with BD and AD with BC. Codes −1, −2 and −3 indicate an unresolved margin, insufficient variation and too few complete families. The code for a pairing has no ancestry direction. The ledger omits individual observations, so reproducing site scores requires a numerical replay.

Use the [pinned numerical environment](../OPERATIONS.md#numerical-environment), set `REGISTRY` to the public Genetic Networks checkout, and set `OUT` to a fresh path. Keep the verified collection and catalog read-only.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
RELEASE="$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
python3 -B -W error -m unittest discover -s tests -p test_quartets.py
nice -n 10 python3 -B -m audits.concordance --store "$STORE" --reports audits \
  --history "$GRAPH" --panel-dir "$PANEL" --release-dir "$RELEASE" --workers 6 --out-dir "$OUT"
cmp audits/concordance.json "$OUT/summary.json"
cmp "$RESULT/quartets.jsonl.gz" "$OUT/quartets.jsonl.gz"
```

The numerical controls cover known tree and conflicting distances, ties, missing measurements, site weighting, sign reversals, shuffled masks, independent noise, changes of pairing and a planted two-period association on separate marker halves. They establish how the calculation behaves on those inputs. They do not calibrate its power for an unknown ancient lineage.
