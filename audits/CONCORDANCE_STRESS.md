# Can we still recognize a pattern after population replacement?

**The test often missed genuine persistence, even when given each family's true ancestry.** The current adjustment detected a persistent pairing within the moderately associated pattern in 21 of 128 simulations. Giving the method the simulated ancestry classes yielded 20 recoveries. Excluding all six tested chromosomes from ancestry estimation yielded 22. In this setting, supplying better ancestry information alone offered little help. The [prespecified decision](CONCORDANCE_STRESS_DESIGN.md) is **inconclusive about preservation of the signal** because even the known-ancestry comparison fell far below 80% recovery.

A second limitation concerns what counts as persistence. When every original part was gradually replaced, the two-period test accepted the original pairing just once in 128 trials. A separate experimental search followed the changing group through all five periods in 84 trials. It could also find a persistent group with no preferred pairing. Reconstructing which groups split or merged proved much harder.

These are simulations with known histories, using real ancient sampling schedules and gaps in coverage. They establish ways in which [empirical concordance](CONCORDANCE.md) can miss continuity. They cannot identify which historical patterns, if any, followed these paths.

## Does the adjustment remove the association?

In the replacement scenario one simulated source accounted for about 90% of ancestry in the first period and 10% in the last. For each of four constituents we held its expected frequency within each ancestry class fixed across two matched histories. In one history the parts occurred independently within classes. In the other they shared a draw across the whole group in 22% of families and within two preferred pairs in a further 12%. This lets us ask how much of the association remains after accounting for the population alone.

Among the three ways to divide four parts into pairs, the test chose the one with the largest average correlation in earlier families. The winner had to lead by at least 0.02. A recovery required the correct pairing to win decisively again in later families using other markers, with a positive advantage over the shuffled control and a site probability at most 0.01. Each method faced the same 128 trials under authentic gaps in coverage and uncertain dates. Every abstention counted against recovery.

| Adjustment | Correct early choice | Same decisive choice later | Full recovery | Mean score with pattern | Mean score with population alone |
|---|---:|---:|---:|---:|---:|
| None | 128 | 121 | 33 | 0.09834 | 0.01702 |
| Assay and coverage | 128 | 122 | 30 | 0.09716 | 0.01688 |
| Ancestry alone | 128 | 113 | 23 | 0.08085 | −0.00391 |
| Current combined model | 128 | 113 | 21 | 0.08017 | −0.00378 |
| All six chromosomes excluded | 128 | 113 | 22 | 0.08012 | −0.00373 |
| Known simulated ancestry and technical variables | 128 | 112 | 20 | 0.08008 | −0.00399 |

The two rightmost columns hold the proposed pairing fixed, even if the method would have rejected it. The score measures the excess mean product of standardized features for that pairing over its two alternatives, weighting sites equally. The descriptive difference between matched histories was 0.08132 before adjustment, 0.08395 under the current model and 0.08407 with known ancestry. The current adjustment reduced the score in both histories by roughly the same amount. This comparison gives little indication that it removed the additional association planted within ancestry classes.

There was a cost in positive calls. Thirteen trials passed only without adjustment and one passed only with it. The unadjusted rule also produced one false transfer in the replacement control and none in the stable population control. Both the current and known-ancestry methods had zero false transfers in each set of 128 controls. The 95% Wilson upper limit for zero in 128 is 2.9% per control under independent repetitions.

The current and known-ancestry methods succeeded together 19 times. Two further trials passed only with the current method and one passed only with known ancestry. The estimated recovery advantage of known ancestry was −0.78 percentage points, with a paired 95% bootstrap interval from −3.13 to +1.56 points. The specified ten-point loss did not appear here. Low recovery with both methods limits the inference to this particular signal and measurement regime.

## Where the test lost the pattern

The current model nominated the right moderate pairing in every trial. Among later families there were 11 close contests and four different winners. Of the 113 correct repetitions, 91 missed the site probability threshold and one more lacked an eligible shuffled control. Only 21 passed.

The site test asks how often a score this high would arise if the sign of each site's contribution were random. It requires at least 30 sites and uses 9,999 random sign assignments. The shuffled control addresses a separate question. How well could a pairing do if we repeated the search after breaking the associations among its parts? We shuffled each part with its missing observations within family role, period, region and assay, then pooled eligible comparisons from 16 searches.

| Observation regime | Moderate, replacement | Moderate, stable population | Strong, replacement | Strong, frequency independent of ancestry |
|---|---:|---:|---:|---:|
| True carrier states and true dates | 101 | 102 | 114 | 107 |
| One allele per marker, complete coverage | 30 | 57 | 108 | 107 |
| Same draws with actual gaps | 18 | 34 | 113 | 116 |
| Gaps and recorded mean dates | 21 | 37 | 116 | 110 |
| Also remove sites preferentially | 13 | 20 | 84 | 74 |
| All sites, reuse discovery markers in later families | 15 | 32 | 117 | 112 |

Entries are full recoveries out of 128 per column with the current adjustment. The largest loss for moderate persistence under replacement came when we had to infer carrier states from single draws, even with complete coverage. The mean fixed-pair score fell from 0.213 to 0.104, then to 0.082 after adding gaps. In the four evaluation sets only 49.5–51.1% of marker observations remained available. Assigning mean dates instead of sampled years moved about 419 families between the five periods and 106 across year zero per trial. The small change in recoveries on introducing date uncertainty gives no evidence that dating errors improve resolution.

The stronger simulation used shared draws in 48% of families for the group and a further 36% for its pairs. In the ancestry-independent case the probability of each constituent was 0.25 in all source classes. Strong patterns sometimes passed more often with less information because the shuffled control itself had to nominate an eligible comparison. For example, with exact carrier states 21 of 128 ancestry-independent trials lacked that control. With real gaps and mean dates, six lacked it. The full decision depends on this abstention rule as well as the strength of the association.

## What the five-period network recovered

The experimental search received twelve loci, including distractors, and no pattern membership or event labels. It searched all 66 pairs within each period, then joined sets whose members all showed replicated pairwise association. It allowed several loci on a chromosome and overlapping groups. Of the 128 initial four-part assignments, 70 spanned four chromosomes, 53 spanned three and five spanned two. The supplied-quartet test had an easier starting point because it knew which four loci to compare.

An exact history requires the right members at every date and every event with all its endpoints, without additional proposals. The table uses the current adjustment, sparse observations and recorded dates. The final column shows what the same network search could do with true carrier states and true dates.

| Simulated history | Initial pairing passed | Exact group found in at least one period | Exact history | Exact history with true carriers |
|---|---:|---:|---:|---:|
| Moderate persistence during replacement | 21 | 0 | 0 | 1 |
| Strong persistence during replacement | 116 | 69 | 0 | 123 |
| Strong persistence independent of ancestry | 110 | 128 | 84 | 128 |
| Disappearance and reassembly | 116 | 128 | 40 | 71 |
| Continuous survival with an unsampled middle period | 116 | 128 | 0 | 0 |
| Complete gradual turnover | 1 | 128 | 84 | 128 |
| Branching | 115 | 125 | 0 | 119 |
| Fusion | 114 | 128 | 0 | 123 |
| Equally associated parts | 0 | 128 | 127 | 128 |
| Higher-order reversal | 0 | 0 | 0 | 0 |

All entries count trials out of 128. For the last two rows the pairing column counts any accepted repetition because the generating process favored no pairing. In the two population-only controls the adjusted search proposed no groups. Under unadjusted scoring it proposed at least one group in two stable and seven replacement trials.

**Continuity through turnover.** At each transition one new constituent occupied an existing position. The original four became four entirely different parts through a chain of three-part overlaps. The search recovered 432 of 512 continuation links without extra links. Under biased site removal, only nine complete histories survived. The rule was designed to recognize three-part overlaps. Success under this favorable structure leaves faster turnover and coincidental bridges open.

**Reassembly and a gap in observation.** The original pairing passed in 116 of 128 trials both when the pattern dissolved and reformed and when it persisted through an unsampled interval. The network used observations in the middle period to identify the correct reassembly event in 43 trials and correctly reconstructed every event in 40. It never proposed reassembly through an unsampled middle period. Abstention there was appropriate even though a full reconstruction was impossible.

**Branching and fusion.** Two four-part groups shared a pair and together contained six parts. The search needed to find both groups simultaneously to recognize a split or merger. In a descriptive recount of the trial records, it found exactly the two daughters in the period immediately after the split in just one trial. It found exactly the two parents immediately before fusion in one trial. Across the branching trials only one of 14 proposed splits had the correct date and endpoints. Across the fusion trials none of 45 proposed mergers did. The strong repetition of a pairing inside these patterns cannot identify the event that produced it.

**A persistent group can lack a preferred pairing.** With equal associations, all three pairings have the same expected score. The network could still follow the group. In the higher-order experiment the fourth state depended on whether an odd or even number of the other three states was present. Reversing this rule preserved every pairwise probability. Both pair-based methods missed it even with true carriers. A direct four-way product on held-out families changed from +0.417 to −1.000 across the broad periods with true carriers, and from +0.034 to −0.038 under sparse observations and uncertain dates. The first broad period includes one horizon after the reversal. The product is a diagnostic on supplied constituents, without a discovery test.

The original empirical agreement rates of 65.6% before adjustment and 39.0% after adjustment came from different selections among 7,008 quartets. These simulations supply no correction factor for those rates. For pattern biographies, the most informative distinction is between continued association of particular parts, survival of a group as its parts change, and evidence naming its predecessors. Each requires its own check.

## What the simulation represents

The [design](CONCORDANCE_STRESS_DESIGN.md) treats a pattern as a set of local template states whose associations can persist as both the states and their carriers change. The simulated history specifies which sets persist, dissolve, split or combine. Individuals in different periods are separate draws from those distributions. The exercise measures recovery of that imposed structure. It cannot establish physical transmission, natural selection or a unique genealogy for an association across chromosomes.

For each history we used the same 8,273 discovery families and 1,853 separate evaluation families as [concordance](CONCORDANCE.md). The 2,069 people reserved for background estimation contributed no evaluation observations. We took the 517 reference profiles at each extreme of the first ancestry axis calculated outside the six tested chromosomes. These groups supplied two synthetic source frequency profiles. Two draws assigned each simulated family a fraction of 0, ½ or 1 from the first source. Each draw used the site's random value with probability 0.65 and an individual value otherwise. The biased sample retained a site with probability 0.85 minus 0.70 times the mean of its two uniform values. Removing a site dropped both discovery and evaluation families there.

The [simulator](concordance_stress.py) drew alleles for the background at 12,747 markers used across the ancestry models, using each family's actual single-draw observation mask. It kept this library fixed across seeds. It then inserted synthetic alleles at the twelve template loci. In each evaluation set, 17–20 of the 288 positions at those loci also contributed to one or more ancestry models. Reference axes stayed fixed. The [projection calculation](../pattern_atlas/research/overlay.py) updated each family's coordinates for every changed, observed marker used in its adjustment. Against a direct packed-genotype check after flipping target draws in 32 rows per model and set, the largest absolute coordinate difference was below 0.000000000001.

The six comparisons use the same simulated families, marker draws, site labels and shuffle orders. Technical variables comprise assay, background marker coverage and the fraction observed at each feature. The current model adds ten ancestry components computed outside that feature's chromosome. The exclusion model replaces those axes with ten calculated outside all six participating chromosomes. The known-source model instead uses the two nonbaseline source-class indicators. Its ancestry labels are exact. It still has to recognize carriers, nominate a pairing and demonstrate transfer. Technical coverage measures stay fixed across substitutions.

Each seed permuted the roles of the twelve loci. Four evaluation sets supplied 32 seeds apiece. We favored short templates with strong contrast against the reference in both contiguous 12-marker blocks. The recognition model assigned a prior probability of 0.12 to the template on each chromosome copy. The simulation planted at most one copy per carrier. The complete and sparse measurements use the same single draws, with a 0.5% error probability. The carrier comparison reveals the actual states at the twelve loci. The background estimation panel keeps its original gaps throughout. Panel interval bounds take precedence over date text. Each seed draws one true year within the resulting interval or intervals. Uncertainty intervals for recovery rates reflect seed variation conditional on these panels, schedules, template choices and simulation laws.

The archived trial records separate the initial supplied quartet from the [blind search](../pattern_atlas/models/association_graph.py) among all twelve loci. Each row gives the assignment of history positions to catalog loci. In each method's quartet record, 0 means the initial first two parts paired together and the other two together. Codes 1 and 2 are the alternatives. Codes −1, −2 and −3 mean a small margin, insufficient variation and too few families. A score for the fixed initial pairing uses all complete later observations even if nomination failed. The transfer decision additionally requires the original site and shuffle checks. The graph fields give memberships by period and proposed events with both endpoint sets. A single event can involve several parents. The [Atlas history graph](../HISTORY.md) checked every nonempty proposal in memory. The simulation wrote no proposed links to the public catalog.

## Verification and reproduction

The design commits `aedd356` and `c0992a0` precede scoring. The second specifies how to pool 16 shuffled searches when testing a single quartet. The numerical source and verifier are at `58ec302`. A separate calibration set used 16 seeds and twelve other loci. The thresholds stayed fixed. The original empirical comparison took 127 seconds to replay with eight workers after the adjustment code moved into the shared quartet module. Its summary and all 15,519 ledger records matched byte for byte.

The two evaluation runs on Python 3.13.18 and NumPy 2.5.5 with 14 and ten workers took 127 and 156 seconds. Their input records, summaries and compressed ledgers matched byte for byte. Each includes 1,664 histories scored under six observation regimes and six adjustments, or 59,904 comparisons. The independent units for any one contrast remain the 128 paired seeds.

The [evaluation summary](concordance_stress.json) has SHA-256 `1bda7cddabccaf5bf61c3e050e2e37200040d3e258633ec90c40642eaf91398a`. Its compressed trial ledger contains 1,430,318 bytes with SHA-256 `e7771109bafcc09b36745c8ba61e008c8b4b63fd46eb50b9361b3032e11034c0`. The calibration summary has SHA-256 `3e37081d13a1db118fec6404b294b5332366166699856e83f514eedc8b65bcba`. Its ledger has SHA-256 `8621319f760e63e700d73bc019901146cae5cd3f3eb781e068eeffb98a6a1576`.

Both archives retain the six files under `concordance-stress/<evaluation summary digest>/{calibration,evaluation}/`. We verified that the SHA-256 digests of all six files matched between archives. Restore a missing directory from the same relative location under `genetic-pattern-atlas/archives/` on the compute host to a fresh local location. Keep any failed copy for inspection. To verify an existing archive from the repository root, use the following commands.

```sh
set -eu
ARCHIVE=work/archives
DIR="$ARCHIVE/concordance-stress/1bda7cddabccaf5bf61c3e050e2e37200040d3e258633ec90c40642eaf91398a"
cmp audits/concordance_stress.json "$DIR/evaluation/summary.json"
python3 -BS -m audits.verify_concordance_stress "$DIR/evaluation"
CHECK=$(mktemp -d "$PWD/work/recount.XXXXXXXX")
python3 -BS -m audits.verify_concordance_stress "$DIR/calibration" --write "$CHECK/summary.json"
cmp "$DIR/calibration/summary.json" "$CHECK/summary.json"
sha256sum "$DIR/calibration/summary.json"
```

Use the [pinned compute environment](../OPERATIONS.md#numerical-environment). Set `REGISTRY` to the Genetic Networks repository and `ARCHIVE` to the Atlas archive root. Run in a fresh output directory on Linux. Each command recreates the ancestry panel and checks the public inputs. The compact recount requires only the standard library.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
STORE="$ARCHIVE/atlas-catalog/store"
RELEASE="$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
OUT=$(mktemp -d "$PWD/work/stress.XXXXXXXX")
run_stress_study() {
  nice -n 10 python3 -B -W error -m audits.concordance_stress \
    --store "$STORE" --release-dir "$RELEASE" --panel-dir "$PANEL" \
    --stage "$1" --workers "$2" --out-dir "$OUT/$3"
  python3 -BS -m audits.verify_concordance_stress "$OUT/$3" --write "$OUT/$3/summary.json"
}
run_stress_study calibration 8 calibration
run_stress_study evaluation 14 evaluation
run_stress_study evaluation 10 replay
diff -qr "$OUT/evaluation" "$OUT/replay"
cmp "$OUT/evaluation/summary.json" audits/concordance_stress.json
```

The [verifier](verify_concordance_stress.py) checks the design and input identities, trial digest, family and seed counts, pairings, eligibility decisions and graph endpoints. It rebuilds the summary and paired decision. The numerical replay also checks the underlying simulations, fitted values and site tests through their recorded outputs.
