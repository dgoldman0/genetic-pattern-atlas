# Recurring local patterns across 22 autosomes

Can we find longer patterns by looking directly at shorter ones, including combinations that disappear in every pairwise comparison? The [prespecified search](POPULATION_DESIGN.md) found ten three-part combinations in the descriptive catalog. In four of them, none of the three pairs qualified on its own. Each of the ten has its own vertex and links to all three parts. No extension to four parts passed.

On chromosome 12, between 88 and 89.5 centimorgans, 415 catalog representatives matched the middle template and had enough observations on both sides. Of these, 24 matched both flanks, compared with 12.12 expected after matching for assay, coverage and ancestry. In the two groups of sites the counts were 10 of 204 and 14 of 211, against expectations of 5.35 and 6.77. [Inspect the three parts and recount the observations](../GUIDE.md#query-local-patterns-and-their-evidence). This example was selected from the completed catalog to illustrate a combination whose three pairwise comparisons all missed the threshold.

## Catalog and evidence

The [second catalog](../OPERATIONS.md#verified-descriptive-catalog-atlas-catalog-v2) supplied 13,801 short templates in 3,660 windows and 14,766 fitted components across 13,025 longer segments. The new catalog preserves their identifiers and all 257,621 existing edges. The [marker correction](POPULATION_INPUTS.md) changed the profile references of the short templates. The search considered all eligible local windows, independently of the long segments and of any particular pair of people. It also searched 65,451 low-frequency transversion markers directly, including across the boundaries of template windows.

Reapplying the original identity, review and family rules to the public 45-panel bundle including Tàrrega recovered all 13,173 eligible people. Excluding 21 additional members of catalog components left 13,152 people with roles. The 8,273 catalog representatives supplied the observations for discovery. The 2,069 reference individuals supplied the allele frequencies and ancestry models. The 2,810 people assigned to longer segment fitting retained that role. All three groups have local observations.

Of 48,136,320 person-by-window comparisons, 32,926,418 met the six-marker minimum and 15,209,902 were unassessed, including 2,772,654 with no usable marker. Counting each competing template and each selected low-frequency pair separately gives 156,712,929 supported and 124,463,679 unassessed observations. Several scores can describe the same person and markers. The support count includes nonmatches.

### Search and control

The two site groups contained 4,064 and 4,209 catalog representatives. Their 359 strata per chromosome matched assay and coverage with the first four ancestry components from a ten-component analysis excluding that chromosome. The search required excess joint observations in both groups. The control repeated the search after shuffling observations within strata, preserving competitors and missingness together for each window. The [numerical audit](population.json) gives the full accounting by reason for stopping.

| Candidate | Selected / tested | Selected / tested after shuffling |
|---|---:|---:|
| Two low-frequency alleles | 7,578 / 769,254 | 0 / 769,254 |
| Two short templates | 909 / 128,144 | 2 / 128,144 |
| An admitted low-frequency pair and a separate short template | 16 / 139,261 | No pair qualified to enter |
| Three successive templates, conditional on the middle | 10 / 136,012 | 0 / 136,012 |
| Longer extensions of selected triples | 0 / 63 | No triple qualified to enter |

The search produced 7,578 observed allele pairs and 935 ordered combinations. Of the ten triples, four had one selected subpair and two had two, in addition to the four with none. Among 63 longer extensions, 25 lacked enough callable people, 21 lacked enough joint observations and 17 missed the excess thresholds. No search reached the 5% review threshold for shuffled selections. One shuffle cannot estimate a false discovery rate. In particular the two dependent searches had no shuffled entrants.

The resulting graph has **37,080 vertices and 275,769 edges**. The new edges include 925 direct co-occurrences, 1,880 links to component patterns and two links from shorter to longer combinations. A further 15,341 links identify exact marker reuse. Of the 7,578 observed pairs, 5,514 share at least one marker with another pair. All pairs together use 8,425 distinct marker columns. A shared column supplies no extra confirmation.

## Held-out recurrence

The separate [autosomal benchmark](AUTOSOMES.md) has its own template fit and stricter roster. The search used its 1,846 catalog representatives, then sealed the nominations before evaluating one person from each of 1,698 held-out family units. The comparison asks whether both ends occurred together more often than expected in those families. Positive means any excess, however small. All selected combinations had enough data for this check.

| Benchmark search | Selected / tested | Positive | Nonpositive | Unassessable |
|---|---:|---:|---:|---:|
| Two templates | 188 / 104,476 | 186 | 2 | 0 |
| Conditional triple | 1 / 107,322 | 1 | 0 | 0 |
| Longer extensions | 0 / 7 | 0 | 0 | 0 |
| Shuffled template pairs | 1 / 104,476 | 1 | 0 | 0 |
| Shuffled triples | 0 / 107,322 | 0 | 0 | 0 |

The two nonpositive pairs had 2 observed matches against 3.12 expected and 8 against 8.09. The single triple had 54 of 794 compared with 42.91 expected. The one pair selected by shuffling also showed a positive difference, 5 against 3.81. This is a corrected replay on a previously examined evaluation roster. It tests the direction of recurrence for the benchmark's own template combinations. It gives no held-out assessment of the descriptive catalog's low-frequency pairs or mixed combinations. The site groups share the original template fitting sample.

People can supply observations from either chromosome copy. These comparisons alone cannot establish phase, a common founder, regional ancestry or prediction of missing alleles. Predictive tests require separate withheld observations and explicit competing methods.

## Earlier numerical use of the archives

The old sequence lookup retrieved the wrong grid for 1,052 of 13,801 catalog templates in 818 windows and 614 of 12,347 benchmark templates in 542 windows. Both parent archives remain unchanged. In the corrected builds every grid matched its original evidence digest. Where the old writer reused a key, the recovered sequence is precise to the ten decimal places recorded by that key.

A separate [coordinate check](window_coverage.json) reproduced how the public diaspora comparison in `jewish-genetics/short_ld_atlas_benchmark` obtained the grid of a whole window from its first serialized template. Of 3,660 windows, 293 had an incorrect first grid. Applying the original physical overlap rule to both archives gives the following counts.

| Region set | Original windows | Original windows with wrong first grid | Lost from selection | Newly selected | Corrected windows |
|---|---:|---:|---:|---:|---:|
| 44 East Eurasian intervals | 319 | 30 | 30 | 14 | 303 |
| 20 Afro-Mediterranean intervals | 135 | 6 | 4 | 7 | 138 |

Two Afro-Mediterranean windows still overlap their target regions with different marker columns. The lookup affects comparisons that read saved profiles, including baselines using those same columns. The original atlas fits and predictions computed in memory used the original window arrays. The coordinate check does not rescore the diaspora comparisons or establish which method would win with corrected inputs.

## Verification

The [reproduction procedure](../OPERATIONS.md#local-pattern-catalog-atlas-catalog-v3) produced byte-identical catalog files with four and three workers and byte-identical benchmark files with three and two. The [audit](population.py) compared every parent block and edge, the complete person and incidence files, all fitted profiles and the corrected short-template sequence digests. It reconstructed all selected joint counts and callable denominators from the saved observations, checked the shared-marker links and verified the benchmark nominations against the pre-evaluation digests. The full command-line verification scanned all 281,176,608 projection cells. The original studies and their decision records remain separate.
