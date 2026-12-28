# How much should a researcher tell the atlas?

In a simulation with gaps typical of historical assays, giving the atlas the **two locations** raised full recovery of a known kind of relationship from **29 to 184 of 256 searches**. Telling it exactly how the patterns should be related carried a different risk. A proposed relationship could replicate in a second sample while concealing a more specific one.

The two-location search missed the [predefined precision requirement](evidence/decisions.tsv). It got the grouping right in all 202 reports, but 18 failed to identify the occurrences of the sequences accurately enough. The test allowed at most 5% wrong, and 8.9% failed. This is evidence for using starting points to generate and compare possible explanations. Reliable historical assignment remains open.

## When a proposed explanation fits too easily

A short pattern X has two alternatives on its left, A and B, and two on its right, C and D. We want to discover which combinations predict a distant pattern Y. The first evaluation replicate used a core on chromosome 21 and a partner on chromosome 2. In one simulation, the two samples gave these same rates with both chromosome copies visible.

| Occurrence of Y | Right C | Right D |
|---|---:|---:|
| Left A | 7/10 | 7/10 |
| Left B | **1/10** | 7/10 |

The proposed explanation put A–X–C and B–X–D together. Their average was 70%. The other two averaged 40%. This 30-point contrast exceeded the 25-point cutoff in both samples. It correctly predicted a difference between averages.

When the atlas could compare all 14 directional divisions of the four cells, it found **one exception**. Only B–X–C had the low rate. The proposed explanation had put A–X–D in the low group too, although its rate was identical to the two high cells.

Across 128 phased trials with an exceptional combination, the fixed proposal passed its contrast test 62 times. Allowing alternatives with the same supplied sequences recovered the exception in 126 trials. With historical gaps the corresponding counts were 18 misleading acceptances and 93 full recoveries. By comparison, the fixed proposal never cleared its cutoff in 128 trials with a directly reversed diagonal under either observation regime. An incomplete explanation can be harder to challenge than a reversed one.

To inspect this case in the [offline viewer](REPRODUCE.md#explore-the-trials), leave the first trial selected and switch between **Fixed proposal** and **All six sequences**. The occurrence rates stay the same. The highlighted combinations change.

## How much did the two locations help?

The [primary comparison](DESIGN.md) held the earlier diagonal form fixed in both directions. The search had to learn all six local sequences and their occurrences. Each of 128 paired replicates contributed both directions. The unrestricted and two-location searches used identical observations. These are fresh simulations, so the unrestricted result here is the paired baseline for this test.

| Stage in the sparse search | All locations | Two supplied locations |
|---|---:|---:|
| Correct locations reached the shortlist | 77/256 | 236/256 |
| Full recoveries at the unrestricted cutoff | 29/256 | 32/256 |
| Full recoveries at the cutoff calibrated for each search | 29/256 | 184/256 |
| Wrong reports among reports made | 6/35 | 18/202 |
| Abstentions | 221/256 | 54/256 |
| Reports on the balanced and shuffled controls, each out of 128 | 2 and 2 | 0 and 0 |

Narrowing the search brought more candidates to replication. **The largest gain came from recalibrating the decision after narrowing the search.** At the same cutoff, the extra candidates yielded only three more full recoveries. Searching thousands of possible relationships gave chance matches more opportunities to score well than testing two prespecified locations did. Applying the same calibration rule to the complete searches gave cutoffs of 0.471 and 0.250 respectively. A location selected by inspecting the same observations would require repeating that selection in the controls.

At their own cutoffs the two-location searches gained 155 full recoveries and lost none, an improvement of 60.5 percentage points. The [paired 95% interval](evidence/comparisons.tsv) was 53.9–66.8 points, conditional on these public panels. The gain met the improvement requirement. The errors in recognizing occurrences prevented an overall pass. With both copies visible the unrestricted search already recovered 250 of 256 cases, leaving a gain of two cases.

## Which starting point helped when the form was hidden?

The search could group the four combinations in any way that assigned a higher rate to some and a lower rate to the rest. The 512 searches per strategy cover two diagonal directions, a single influential flank and one exceptional combination. These are four matched versions of each of 128 replicates. Each strategy has its own [calibrated cutoff](evidence/calibration.tsv). Exact sequences are optimistic clues. The atlas still had to estimate which observations carried them.

| Sparse starting information | Right locations and exact grouping | Full recoveries | Wrong reports / reports made |
|---|---:|---:|---:|
| No locations or sequences | 24 | 21 | 31/52 |
| X location | 157 | 144 | 17/161 |
| X sequence | 149 | 139 | 14/153 |
| All five sequences around X | 162 | 154 | 16/170 |
| Y location | 235 | 216 | 23/239 |
| Y sequence | 323 | 300 | 28/328 |
| Both locations | 373 | 337 | 57/394 |
| All six sequences | 434 | 401 | 49/450 |

Starting from Y left about 20 eligible comparisons per sparse search, compared with about 120 from X. Providing Y's exact sequence gained 86 full recoveries and lost two relative to its location alone. Giving X's exact sequence gained seven and lost twelve. The two ends play different roles in this graph. These results do not imply a universal advantage for the more distant sequence.

With all six sequences, 16 reports selected the wrong grouping and 33 more missed the occurrence requirement. None of the sparse searches across all four forms passed the complete criteria. With both chromosome copies visible, either single location yielded 504 full recoveries in 512 searches. The unrestricted search recovered 367, missing all 128 exceptional forms. The [form table](evidence/forms.tsv) separates alternatives from abstentions.

**Did different starting points converge?** The sparse X-only and Y-only searches both reported a result in 158 searches. They named the same sequences, locations and grouping in 157. Of those agreements, 144 passed all checks and 13 failed. All 144 full recoveries from X were also recovered from Y. Y found another 72. These [agreements](evidence/convergence.tsv) use the same DNA and cannot serve as independent confirmation.

**Could the search correct a wrong partner?** Forcing a particular unrelated partner produced four reports per 128 sparse trials, all wrong. Allowing that partner one reserved place and opening the remaining places to competitors restored 144 full recoveries in 512 searches, exactly the same successes as starting at X alone. The misleading clue supplied no extra predictive value. The forced comparison reused the same decoy across the four versions.

## Could the first discovery lead to a different one?

In the first phased example, the search was given only a location on chromosome 2. It found the branch on chromosome 21, then used that branch to find another partner on chromosome 7. Neither the branch nor the third chromosome was named in the clue. The two relationships grouped the same four combinations differently.

| Pattern on chromosome 21 | Partner on chromosome 2 | Partner on chromosome 7 |
|---|---:|---:|
| A–X–C | 8/10 | 7/10 |
| A–X–D | 2/10 | 7/10 |
| B–X–C | 2/10 | **1/10** |
| B–X–D | 8/10 | 7/10 |

Both panels reproduced these counts. The first partner followed a diagonal. The second distinguished one combination. Select **Another partner on a third chromosome** in the viewer to follow both steps.

| Starting information | Both copies visible | Historical gaps | Wrong sparse reports |
|---|---:|---:|---:|
| Known X interval, seek the additional partner | 126/128 | 25/128 | 1/26 |
| Five local sequences, seek the additional partner | 126/128 | 25/128 | 4/29 |
| Start at Y and recover both relationships | 126/128 | 21/128 | 4/25 |

In the sparse two-step search, 56 first proposals cleared the initial cutoff and 50 passed the full first-step checks. Twenty-one passed both steps. The controls kept the initial relationship and omitted the second one. The two-step search reported an extra relationship in 3 of 128 phased trials and 4 of 128 sparse trials on each control.

## What the experiment establishes

The atlas can use one clue to find another relationship with a different grouping. We supplied the four-cell framework and allowed all 14 directions within it. We also specified how to seek a further partner. The simulation tests recovery within those choices. It leaves discovery of new graph structures outside that framework open.

Public phased chromosomes supplied the sequences. Historical assay masks left 45.8% of the sampled marker observations visible. The repeated copies, associations and frequencies were imposed. The sparse results concern co-occurrence and leave physical continuity on one chromosome copy unresolved. The [full counts](evidence/outcomes.tsv) include failures, abstentions and controls. The error breakdowns and worked examples are descriptive reviews of the recorded results.

[Study design](DESIGN.md) · [Verification and viewer](REPRODUCE.md) · [Previous blinded test](../structures/README.md)
