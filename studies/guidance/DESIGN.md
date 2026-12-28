# What can a starting pattern help the atlas discover?

## Primary comparison

Does supplying the locations of a core X and a distant pattern Y improve full recovery in sparse observations when we keep the [earlier form of association](../structures/DESIGN.md) fixed? Compare the two locations against searching all eligible locations in the same simulated panels. Keep the local fits, four combinations, ranking statistic, maximum of 12 candidates and validation procedure the same. Calibrate the whole search separately for each scope. Also report recoveries using the unrestricted cutoff for both, so the benefit of changing the threshold can be separated from candidate selection.

The other comparisons ask how much information a proposed pattern supplies, whether starting at either end leads to the same relationship, whether evidence can correct a supplied hypothesis, and whether the first relationship leads to another. These are secondary comparisons on the same panels. Do not select a winning method to replace the primary comparison.

## Fresh simulations

Use the [pinned source reader and models](dependencies.tsv) and the [previous public inputs](../structures/inputs.tsv) without changing any earlier results. The phased 1000 Genomes Phase 3 hapROH arrays on GRCh37 provide sequences. Use the aligned map and allele coding, transversions and physical exclusions of the prior benchmark. The public 45-panel assays supply missing positions only. The simulator reads the two disjoint mask pools from the frozen selection. No pedigree, ancient allele or network path enters the graph.

Retain the earlier layout on all 22 autosomes. Each has seven adjacent intervals of eight centimorgans, a repeated core, two alternatives on each side and a separate repeated pattern. One replicate has a discovery panel of 48 simulated diploids and a second panel of 48 with disjoint background donors, masks and independent assignments. They share the six template donors, frequency reference and map. Withhold the last two centimorgans of every interval from all fitting, hints and scoring. Use both phased copies or one allele sampled at each site with 0.5% flip probability under historical masks. Omit the intermediate fully covered single-draw regime. These tests score co-occurrence when phase is hidden.

Use NumPy seed [92001, population index, replicate index] starting at zero. Run 32 replicates for each of JPT, TSI and ITU to calibrate, then evaluate separately on 32 each for CHB, FIN, GIH and LWK. The code can generate the panels together. Only calibration controls set cutoffs. The 96 calibration and 128 evaluation replicates are new draws from the same public donor pools as the earlier experiment. Stop after this roster. Retain all empty searches and failures. Repeat with different worker counts to check computation. Freeze this design, implementation and tests before scoring any public arrays.

## Relationships the search can infer

Ten observations per panel carry each of A–X–C, A–X–D, B–X–C and B–X–D. The other eight lack X. Across all worlds 24 of the 48 carry Y. Specify the following matched alternatives in both panels.

| World | Counts with Y among the four combinations, in order | Outside X |
|---|---|---:|
| Positive | 8, 2, 2, 8 | 4 |
| Negative | 2, 8, 8, 2 | 4 |
| One flank | 8 on the two combinations sharing one extension, 2 on each other combination | 4 |
| One exception | 9 in one cell and 3 in each other cell, or 1 in one and 7 in each other cell | 6 or 2 |
| Balanced control | 5 in every cell | 4 |
| Shuffled control | Permute Y freely | Varies |

The first two and balanced worlds retain identical pair counts among all 132 planted local patterns. The flank and exception worlds deliberately change the margins. Rotate the four possible flank cases and eight exceptional cases in equal numbers within population using shuffled lists seeded by [92002, population index]. Draw the affected observations independently within each cell of each panel.

For each supported core, flank pair on each side and distant vertex, estimate the four occurrence rates as in the previous study. Require at least 24 mapped markers for a local interval, ten visible markers per observation for unphased projection, mass of two per cell and sixteen total for each comparison in each panel. Missing observations provide no evidence. Enumerate every nonempty proper subset of four cells. For a subset of size k subtract the other cells' mean rate from its mean rate and multiply by √(k(4−k))/2. This gives equal length to all 14 contrast vectors. Choose the largest contrast in discovery. Its high cells specify a directional prediction, including which flank or exceptional combination matters. The earlier fixed search allows only the two diagonals.

Use bit weights 8, 4, 2 and 1 in local cell order. Resolve ties to ten decimal places by smaller subset code, then branch and remote vertex order. Each relationship contributes one proposal. Retain up to 12 in decreasing score order. In the second panel test the *same* high cells and take the smaller of the discovery and replication contrasts, or −1 if unsupported. Take the largest score, breaking ties by earlier shortlist position. Report at most one relationship above cutoff. Separately record how often a fresh maximization on those same four replication rates selects the same grouping. This diagnostic never changes the decision.

## Starting information

All searches receive the interval grid. The open searches receive no form labels. An interval clue restricts the role at the nominated position. An exact sequence clue replaces only that interval's learned templates with the donor alleles for the first six centimorgans. Project them onto both panels with equal prior probabilities for each template and background in the sparse case. Provide no membership labels. A supplied sequence is an optimistic input. Its identity earns no independent discovery credit.

| Search name | Supplied information and permitted changes |
|---|---|
| fixed_blind, fixed_sites | Only the diagonal form, without or with both locations. Infer direction. |
| blind, x, y, sites | Search all groupings starting with no location, X alone, Y alone or both. |
| x_sequence, y_sequence | Supply the single sequence at X or Y and seek the other end. |
| branch | Supply the five local sequences at X. Seek the distant sequence and grouping. |
| pieces | Supply all six sequences, withholding their relationship. |
| claim | Supply all six and assert that A–X–C and B–X–D have higher rates. Test only this claim, even in reversed and control worlds. |
| decoy | Supply X's interval and an unrelated recurring pattern's interval on a different chromosome as a mandatory partner. |
| revise | Give the same mistaken proposal one reserved slot when supported. Fill the remaining slots from the X search. Replacement requires evidence in the second panel. |

For the X-only and Y-only searches count agreement on the exact learned sequences, positions and directional grouping, including agreements on controls. These searches reuse observations. Agreement cannot provide another independent validation. Count recovery and disagreement against the withheld truth.

## A further relationship on a third chromosome

In paired additional worlds keep the positive X–Y relationship. Use a randomly chosen third chromosome, distinct also from the mistaken proposal. Plant a second distant pattern Z with one exceptional combination selected independently of Y by the balanced rotation. Its location, sequences and form are never supplied. Compare against the original positive world with its ordinary decoy at Z and against a matched shuffle of that decoy. In both controls the first relationship remains real.

* **extend_x** starts at the known X interval and excludes the entire Y chromosome.
* **extend_branch** supplies the five local sequences of the initial relationship and makes the same exclusion.
* **follow_y** starts only at Y's interval. Use the first discovery candidate's precise branch to seek another relationship outside Y's chromosome before reading either replication outcome. Require the first candidate itself to clear the calibrated Y-search cutoff. Count a full recovery only if both relationships satisfy the full checks. Carry every failure of the first step into the denominator.

The first two searches test the additional relationship conditional on a proposed starting point. The last tests discovery of the chain. Each gets one list of 12 per search step. The common branch is supported by the same observations at both steps.

## Calibration and decisions

For each mode and search, take the larger winner score across the two relevant controls in each calibration replicate. Require a score strictly above both 0.25 and the 94th smallest of the 96 maxima. In the chain control, a failed first gate contributes −1. Evaluate the two error controls separately.

Score only after ranking. Match both locations, align the two pairs of learned sequences by minimum sequence error, and require the exact oriented subset after alignment. Report this grouping outcome separately. Full recovery also requires every sequence to beat reference frequencies in mean squared allele error and to reach 0.70 for the membership score in the second panel. The score is twice the sum of estimated membership on true carriers divided by total estimated membership plus the true carrier count. Missing memberships contribute zero. Every other report counts as wrong. Record the false acceptance of the incorrect fixed claim and wrong partner separately.

For the primary decision require 50% full recovery in each diagonal direction, at most 5% wrong among signal reports, and at most 5% reports on each null. Require a gain of at least ten percentage points over the unrestricted search and a positive lower endpoint of the paired 95% percentile interval. Resample 32 whole replicates within each evaluation population 10,000 times with seed 92003, retaining all starting points, worlds and directions together. Count paired gains and losses. The uncertainty concerns simulations conditional on these source panels.

Use the same absolute criteria as diagnostics for each open search across all four signal worlds and for the extension across its extra world. Report gains with the same paired rule for the designated contrasts. The fixed claim and mandatory decoy are challenges to acceptance, with no overall pass decision. Error limits apply per search strategy. They do not bound the error of selecting across strategies. The four combinations, a single distant vertex at each step and two levels of occurrence remain design assumptions. No historical association or physical continuity follows from single-draw recovery.
