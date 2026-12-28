# Can a combination of extensions predict a pattern on another chromosome?

## Primary question

Can a search recover the positions, six constituent sequences and direction of a relationship that disappears when we examine each extension separately? We supply the *form* of the relationship and a grid of possible intervals. The search must infer the patterns, the combinations they form, and which combination predicts a distant pattern. Success here would establish discovery within one specified class of relationships. Discovery of an unknown class requires another experiment.

A vertex represents a recurring local sequence. The evidence for it consists of occurrences with a physical copy when available, or probabilities of occurrence in the same observation when phase is unresolved. An ordered left extension, core and right extension form a compound pattern. Four such combinations define one candidate association with a separate vertex. An observation can support many vertices. The unit scored is a whole search, including all its failed comparisons.

## Matched worlds

Draw seven adjacent intervals of eight centimorgans each on each of 22 autosomes. Use a uniform integer start inside each map range. On every chromosome pick an interior core position with two flanks and a fourth position outside those three. Plant a core X in 40 of 48 simulated diploids. Ten each carry A-X-C, A-X-D, B-X-C or B-X-D on one copy. Plant a further recurring sequence in 24 diploids at the fourth position. The other three intervals contain background. Choose two different chromosomes at random for the focal core and the distant pattern Y. The other 21 cores and 21 distant positions supply alternatives of the same sizes.

| Simulated world | A-X-C with Y | A-X-D with Y | B-X-C with Y | B-X-D with Y | Y outside X |
|---|---:|---:|---:|---:|---:|
| Positive | 8 | 2 | 2 | 8 | 4 |
| Negative | 2 | 8 | 8 | 2 | 4 |
| Balanced | 5 | 5 | 5 | 5 | 4 |

In all three worlds, 10 of the 20 observations of each extension carry Y. Within each combination fix two observations with Y and two without. Divide the other six into two groups of three. Combine each group with its counterpart in the diagonally opposite cell. Assign the same multiset of each decoy's labels to all four resulting groups of six in independent random orders. Switch Y between two groups at a time. Check every pairwise intersection involving Y. The other columns remain fixed. Consequently all 132 planted primitive presence counts and every pair table agree exactly. A function of those tables alone must give the same answer in these three worlds. Background DNA, measurement error and incomplete recovery can change the *estimated* margins.

A second null shuffles Y freely in both panels, keeping its frequency. Random fluctuations can then produce associations. A separate physical control exchanges the two chromosome copies of the positive world's right interval. Verify identical unordered genotypes and identical sampled alleles using complementary copy choices. This destroys the planted continuous copy while preserving co-occurrence. Unphased outputs must agree exactly across this control and the positive world. They support statements about co-occurrence only.

## Sampling and blinding

Use the public 1000 Genomes Phase 3 phased arrays and reference frequencies prepared in [calibration](../calibration/REPRODUCE.md). Keep mapped transversions on the shared GRCh37 markers, excluding chromosome 6 at 25–35 megabases and chromosome 8 at 7–13 megabases. The [input index](inputs.tsv) binds the arrays through their manifest, the source studies, the 45-panel marker and assay files, and the existing mask selection. Use only callability from historical assays. Use no paths, relatives, geographical information or historical allele values in the search.

For each replicate draw six different template donors and two disjoint sets of 24 background donors from one population. The 40 frequency donors remain separate. Use one random copy per template donor on each chromosome. Each background copy supplies two slots in a panel of 48 diploids by two permutations with no shared slot. Overwrite one random copy for the three adjacent pieces, and an independently chosen copy for the separate pattern. Generate an independent second panel of 48 with the same planted sequences and locations but new assignments, backgrounds and masks. Neither synthetic diploids nor sites are independent trials. Donor reuse across replicates limits inference to simulations with the fixed panels.

Use 32 replicates each from JPT, TSI and ITU for calibration and 32 each from CHB, FIN, GIH and LWK for evaluation. The two sets use separate pools of 3,608 and 3,545 historical masks from the [multi-locus selection](../multilocus/evidence/selection.tsv). Draw 96 distinct masks per replicate. Use NumPy seed [91001, population index in this order, replicate index] starting at zero. Generate all five worlds and all three observation regimes for each replicate. Freeze the design and code before scoring. Stop after the fixed 96 calibration and 128 evaluation replicates without replacing failures, changing thresholds or extending the run in response to outcomes.

* Phased data reveal both simulated copies without error.
* Sampled data reveal one random copy at each site with a 0.5% allele flip probability.
* Sparse data keep exactly those sampled draws seen through the historical masks.

Hold back the second panel and the final two centimorgans of every interval before fitting. The search receives only pattern membership arrays indexed by chromosome, interval and learned sequence number. Reuse deterministic fits of unchanged inputs. Search each world from scratch with no access to its counterpart, planted labels, validation data or withheld blocks.

## Local reconstruction and search

Require at least 24 markers in the first six centimorgans. In phased data retain exact sequences observed in at least eight diploids. For single draws fit zero, one or two recurring sequences with an unrelated background class. Use the reference frequency as the allele prior. A carrier supplies a random draw from the recurring sequence or an unrelated copy with equal probability, subject to the flip rate. Initialize the single group by total similarity and the two groups by the leading centered similarity direction. Use eight template updates with soft assignments. Choose the positive maximum integrated sequence score less the allocation penalty and half the log of the supported sample size per component. Require eight effective observations per sequence. Treat fewer than ten visible markers in one observation as unsupported. Project frozen templates and class proportions onto the second panel.

Enumerate every learned core, pair of distinct left extensions and pair of distinct right extensions in the neighboring intervals. Multiply their weights on the same phased copy and sum across copies, capped at one. In unphased data multiply the three membership probabilities within an observation. Test every vertex on a different chromosome using the larger of its two copy indicators when phased. Compute its weighted occurrence rate in each of the four combinations, omitting missing observations. Require mass of at least two per combination and sixteen in total, separately in discovery and replication.

* The joint search ranks by the absolute value of half the sum of the A-X-C and B-X-D rates minus half the sum of the A-X-D and B-X-C rates.
* The comparison ranks by the larger absolute difference in pooled Y rates between either pair of extensions, collapsing over the other flank. It gets the same reconstructed vertices, common support filter and full joint replication test. Its ranking can use the eligible observations of the compound patterns. The exact pair-table argument above is a separate mathematical control.

Each method seals its top 12, or all available if fewer. Resolve ties at ten decimal places by vertex coordinates and index. For each, take the smaller of the absolute discovery contrast and the replication contrast oriented to the discovery sign. Unsupported replication scores −1. Keep the highest score to ten decimals with ties going to earlier discovery rank. Each search can report one association or abstain.

## Error budget and decisions

For each regime and method calibrate on the larger of the two null winners per calibration replicate. Require a score strictly above both 0.25 and the 94th smallest of these 96 scores. This allows at most two exceedances on the paired calibration controls. The cutoff applies to the entire search. Calibration uses neither signal outcomes nor evaluation controls.

After ranking, match both coordinates, align each pair of flanks by minimum total squared allele error against the planted sequences, and correct the contrast sign for either ordering reversal. Every one of the six learned templates must beat the reference allele frequencies in mean squared error against its planted sequence. For each, twice the sum of replication membership weights on true carriers divided by the sum of all estimated weights plus the true carrier count must reach 0.70. Missing weights contribute zero to this recovery check. Require the planted direction. Count every other report on signal worlds as wrong and every report on either null as false. Keep unsupported searches and abstentions in the recovery denominator. Report detection of the focal coordinates in the copy control separately.

Decide each observation regime separately. Require at least 64 of 128 full recoveries in **each** direction, at most 5% wrong among pooled signal reports, and at most 5% reports on **each** null. Require zero reports at the swapped target coordinates for phased data. For joint discovery also require at least ten percentage points more recovery than the comparison and a positive lower endpoint of the paired 95% percentile interval. Resample whole replicates within evaluation population 10,000 times with seed 91002, keeping signs and methods together. This interval measures simulation variability conditional on the chosen panels. The error limits are observed proportions and do not guarantee population error rates.

Report availability, support, shortlist inclusion, successful recovery in both directions together, gains and losses. Separately predict the withheld tails in the second panel from the first panel's tails weighted by the frozen head assignments, shrinking toward two background draws at each marker. Mix predictions by replication head membership, defaulting to the background when unresolved. Compare total squared error on all observed held-out draws against the same frequency model alone. This diagnostic covers all intervals and cannot select or validate a cross-chromosome association.
