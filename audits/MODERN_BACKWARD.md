# Following three modern patterns into earlier samples

The third group gave us the clearest example of both the promise and the limit of a backward search. Its four local states occur together in **115 of 541** modern validation donors. We started with the states on chromosomes 7 and 11 and asked how well they predicted the states on 16 and 19. Families dated to year 1000 or later suggested adding two more states, on 21 and 18. In 262 other families dated to years 0–999, adding those two raised the correlation with the targets from 0.127 to 0.165.

Did it matter which families in the later sample carried those four scores together? We exchanged the four scores as a unit among families with the same country and assay labels, then chose the two additions again. The median gain over those 99 searches **equaled the observed gain**. The extra states helped predict the targets, but this comparison gives us little reason to credit the particular intermediate association we found.

The same two additions also emerged from the sample dated −1000 to −1. When applied to 123 families dated −3000 to −1001, they lowered the correlation from 0.101 to −0.064. Each transition starts afresh from the four modern members. A useful addition in one period can hurt in another.

**Five of six measurable steps improved the correlation. Six other steps lacked enough observations.** None of the twelve met the [criteria for an informative step](MODERN_BACKWARD_DESIGN.md#historical-search-after-the-freeze). The complete shuffled search had too few usable observations to supply all 99 control gains in *any* step. The pilot therefore leaves the historical value of backward expansion unresolved. The results tell us where the evidence runs out.

## What the modern groups represent

We used the public phased 1000 Genomes Phase 3 panel from the Atlas calibration. Excluding recorded parents and children left 1,399 of 2,504 donors. We used 291 people to define local states, 567 to choose groups and 541 to check them. The search aligned 125,036 unambiguous transversions to the historical assay grid. At each locus we needed two sets of four markers that tended to occur together on the same chromosome copy.

The [first placement](modern_first.json) found only one eligible window, on chromosome 21. That made a four-chromosome search impossible. We kept this outcome and specified an [exploratory second placement](MODERN_PLACEMENT.md) before selecting any group. Moving the left block next to the right block, within the same half-centimorgan intervals, yielded 36 eligible windows. Limiting the dictionary to one per third of each chromosome retained 23 windows on 16 chromosomes. The halves are linked, and both contributed to fitting the local states.

| Group | Anchor chromosomes | Target chromosomes | Complete modern carriers out of 541 | Discovery correlation | Validation correlation | 99 validation controls |
|---|---|---|---:|---:|---:|---:|
| 1 | 1, 15 | 9, 14 | 170 | 0.339 | 0.348 | 0.209 to 0.373 |
| 2 | 2, 18 | 4, 11 | 116 | 0.190 | 0.234 | 0.040 to 0.271 |
| 3 | 7, 11 | 16, 19 | 115 | 0.153 | 0.173 | 0.002 to 0.233 |

The correlations average all six pairwise associations between copy counts. Discovery used the left blocks and validation the right blocks in different people. A complete carrier has at least one matching eight-marker copy at each of the four loci. Counts can overlap between groups. The [frozen definitions](modern_patterns.json) give each position, allele, assay column and assignment. The two groups involving chromosome 11 use different loci.

Every group showed positive association in the validation sample. All three scores fell within the ranges obtained by exchanging chromosomes within modern population labels and repeating selection and validation. The modern sample therefore supports recurrence of these combinations while leaving population structure as a sufficient competing explanation.

## Historical evidence

We compared partial agreement with the target alleles in 8,273 discovery families and 1,853 separate replication families. We used different marker halves in the two sets and required at least two unambiguous calls per locus. Each family contributed one representative. The agreement scores cannot establish a phased historical copy. We assigned people by mean date. The broad periods and changes in sampling limit the time resolution.

**Direct search.** In each cell the first number is the correlation between the average agreement at the two anchors and at the two targets. The remaining numbers count usable replication families and evaluable chromosome exchanges out of 99. A dash marks insufficient family support.

| Mean date in calendar years | Group 1 | Group 2 | Group 3 |
|---|---:|---:|---:|
| Before −3000 | 0.093 / 108 / 0 | −0.169 / 89 / 0 | −0.046 / 165 / 99 |
| −3000 to −1001 | 0.225 / 94 / 0 | −0.082 / 87 / 0 | 0.126 / 158 / 99 |
| −1000 to −1 | 0.305 / 86 / 0 | — / 79 / 0 | −0.014 / 124 / 48 |
| 0 to 999 | 0.027 / 255 / 99 | −0.134 / 208 / 99 | 0.143 / 335 / 99 |
| 1000 to 2099 | 0.300 / 114 / 94 | 0.067 / 84 / 0 | 0.158 / 188 / 99 |

Of the 15 direct comparisons, 14 supplied an observed correlation and six had all 99 controls. None of those six exceeded every control. The largest observed correlation, 0.305, illustrates why the distinction matters. It came from 86 families, near the minimum of 80, and none of the 99 exchanges supplied an evaluable comparison.

**Backward expansion.** For each group we used the later discovery families to choose two additional loci on different chromosomes. We compared the two original anchors with the expanded set of four predictors in the same earlier replication families, keeping the two targets fixed. Requiring six measurable loci changes the available families, so the baseline here can differ from the direct search.

| Later → earlier period | Group | Added chromosomes | Earlier families | Baseline | Expanded | Change | Matched controls usable | Shuffled controls usable |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| 1000 onward → 0–999 | 1 | 12, 13 | 200 | 0.050 | 0.097 | +0.046 | 99 | 56 |
| | 2 | 1, 21 | 193 | −0.129 | −0.099 | +0.030 | 99 | 26 |
| | 3 | 21, 18 | 262 | 0.127 | 0.165 | +0.038 | 99 | 96 |
| 0–999 → −1000 to −1 | 1 | 7, 12 | 45 | — | — | — | 7 | 0 |
| | 2 | 16, 1 | 67 | — | — | — | 0 | 0 |
| | 3 | 18, 3 | 69 | — | — | — | 66 | 0 |
| −1000 to −1 → −3000 to −1001 | 1 | 12, 13 | 78 | — | — | — | 23 | 0 |
| | 2 | 19, 7 | 59 | — | — | — | 31 | 0 |
| | 3 | 21, 18 | 123 | 0.101 | −0.064 | −0.165 | 97 | 0 |
| −3000 to −1001 → before −3000 | 1 | 13, 16 | 101 | 0.005 | 0.064 | +0.059 | 45 | 0 |
| | 2 | 3, 7 | 77 | — | — | — | 69 | 0 |
| | 3 | 1, 18 | 128 | 0.022 | 0.150 | +0.127 | 99 | 8 |

Changes use unrounded correlations. Group 2's one measurable gain still left a negative correlation. All five gains were equaled or exceeded by at least one matched alternative. For the largest gain, +0.127, a matched alternative reached +0.258.

Matched searches exchange the four starting scores as a unit in later families. Shuffled searches exchange each chromosome independently in both samples. Both preserve period, family role, country label and assay. They leave finer ancestry, site composition and coverage differences unresolved. The historical search made no separate genome-wide ancestry adjustment. Of the 8,273 discovery families, 8,143 had an exchange partner, as did 1,806 of 1,853 replication families.

The shuffles move missing observations with each chromosome. A person with usable data at six loci can lose that combination when chromosomes move independently. In the first example, the real comparison had 262 families. Among shuffles that nominated both additions, only 70 to 149 families had all six scores. Overall, 734 of 1,188 matched attempts and 186 of 1,188 shuffled attempts supplied a gain. Five shuffles failed to nominate both additions. The [historical results](backward_patterns.json) retain the counts and ranges for every step. An unsupported comparison cannot establish disappearance.

## Hungary, Austria and the West Eurasian biography

The earlier Jewish Genetics search began with 5,120 intervals shared by modern pairs. Of 2,736 historical recipients of its hits, 2,462 aligned to the Atlas by exact assay identifier. Among those aligned, 505 carried the country label Hungary and 300 Austria in years 0–999. These 805 people accounted for 8,586 earlier hits. This descriptive check used all aligned catalog roles, independently of the family eligibility rules for prediction.

Earlier intervals in those two countries intersected **22 of all 23** candidate windows and all twelve selected windows. They intersected at least one selected window in 234 people. For groups 1, 2 and 3 respectively, 141, 110 and 76 people had some overlap. Only four, one and two people had overlaps on three of a group's chromosomes. No one had overlaps on all four within a group. With such broad coverage, interval intersection alone has little ability to distinguish the groups.

Only the first group's chromosome 1 window intersected a constituent of the [sixteen-member West Eurasian biography](INTERNAL_PATTERNS.md). We inspected the underlying markers after scoring. The modern window spans positions 35,494,992 through 35,882,659 on GRCh37, inside a two-part, 35-marker catalog combination. Just three of its eight markers occur in that combination. The fitted state favors the modern allele at positions 35,695,274 and 35,882,659 and the other allele at 35,852,521. All three lie in the first part. These are estimated catalog alleles. The modern definition remains separate from the historical one.

## Direction of time

Starting with a surviving modern group selects which histories we can see. An ancient core could have occurred with two sets of companions while only one survived in today's sample. Retracing the survivor could recover the core and miss the other combination entirely. Equally, following an intact block backward can reveal less linkage in older samples even under ordinary recombination. Selection of an intact block early in time can produce the corresponding loss in a forward search.

Here the half-centimorgan windows contain local states on separate chromosomes. Evidence of local linkage and evidence of association among chromosomes answer different questions. Neither the first positive correlation nor the last observable combination dates an assembly, branch or fusion. The [proposed comparison in both directions](PATTERN_QUESTIONS.md#what-a-backward-search-can-miss) includes a forward search from recovered cores for alternative companions. This pilot tested only the backward direction.

## Reproduction

The [replay instructions](MODERN_REPRODUCE.md) identify the public inputs, code and checks for both placements, the historical comparison and the supplementary marker inspection. The three definitions use their modern discovery ranks and frozen marker lists. They supply no new descent edges in the [history graph](../HISTORY.md).
