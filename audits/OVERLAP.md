# Can we recognize two patterns that share a core?

**Yes, when the two groups are equally common and each family participates in just one.** A joint search recovered both groups immediately after a split in 195 of 256 simulations and immediately before a merger in 198 of 256. The original search succeeded once after a split and twice before a merger. Both methods used the same sparse observations, dates and ancestry adjustment.

One pattern with variable membership can look much the same. When each of two pairs of constituents could join that pattern independently, the joint search reported two groups in 166 of 256 histories. This exceeded the [prespecified 5% error limit](OVERLAP_DESIGN.md). The first result therefore supports a restricted comparison. The [follow-up](#testing-one-variable-pattern) tests the distinction directly on fresh draws.

## Where the first search lost the groups

Consider a six-part pattern ABCDEF. At a split, one group retains ABCD and the other retains ABEF. They have a common pair AB and private pairs CD and EF. For fusion the order is reversed. The transition occurs between the second and third of five periods. When both groups occur in the same period, each family has an equal chance of participating in either. This is an imposed statistical relationship among local template states. It does not establish transmission of a physical copy across chromosomes.

The original network searches for groups in which every pair passes a correlation threshold in discovery families and a second threshold in separate families. For two overlapping groups it must recover the core, both private pairs and all eight links from the core to the private members. Each of those eight associations is present in the generating rule for only half the families on average. We counted the first failed check for each link at the transition in 256 branching histories and 256 fusion histories.

| Link | Required comparisons | Failed discovery | Passed discovery but failed replication | Passed both |
|---|---:|---:|---:|---:|
| Shared pair | 512 | 0 | 0 | 512 |
| Private pairs | 1,024 | 8 | 67 | 949 |
| Core to private member | 4,096 | 1,347 | 1,019 | 1,730 |

Every comparison had the required number of observations and effective carriers. Only 50 of the 512 periods passed all eleven discovery checks. Only 28 passed all eleven replication checks considered on their own. Just three passed both sets of requirements. All three yielded the two exact groups. **The core survived every test. The weaker links to its other members explain the loss.**

## Comparing both groups together

The new search considers 41,580 ways to choose three pairs among twelve loci and designate one pair as the core. It gives more weight to the core and the two private pairs because the balanced simulation makes their associations stronger. It nominates just one arrangement in discovery families. Separate families must show positive evidence for all three pairs, for the association of each private pair with the core and for a stronger average association with the core than between the two private pairs. All fifteen pairwise comparisons among the six members need at least 80 observations and eight effective positive deviations per member in both sets of families. The search operates within each period without access to true memberships.

Calibration used 128 independent draws at a separate set of twelve loci. In each of eight controls, we took each history's highest eligible score in any period. The second-highest value across histories in the disjoint-quartet control set the common cutoff of 4.772168. We froze this cutoff before evaluating 256 new draws. The network retained every original proposal and added both groups when the joint score exceeded the cutoff.

The search nominated the correct two groups in discovery families at all 512 transitions. It passed the joint check at 393. The average improvement in exact membership across the two directions was **76.2 percentage points**. The paired 95% bootstrap interval was 72.5 to 79.9 points. Each independent draw supplied both directions. The direction-specific Wilson intervals for the supplemented network were 70.6–81.0% after branching and 71.8–82.0% before fusion.

| What had to be correct, out of 256 | Original branching | Supplemented branching | Original fusion | Supplemented fusion |
|---|---:|---:|---:|---:|
| Both groups in the period next to the event, without extras | 1 | 195 | 2 | 198 |
| Single group in the neighboring period, without extras | 202 | 202 | 157 | 156 |
| Event with the right date and all endpoints | 1 | 155 | 1 | 119 |
| Entire five-period history, without extras | 0 | 111 | 0 | 86 |

Finding both groups in a period leaves the six-member group on the other side of the event to be recognized separately. Even a correct event can occur alongside incorrect proposals. In the branching histories the supplemented network proposed 74 extra splits or mergers. In the fusion histories it proposed 123. The original network had the same totals. These counts refer to events and can include several per history.

The [earlier simulations](CONCORDANCE_STRESS.md) supplied the sampling schedule and controls for observing carriers. The next table uses the new draws and shows how the supplemented search responded to each change. Each entry counts successes in 256 histories per direction.

| Observation or change | Both after split | Both before merger | Split identified | Merger identified |
|---|---:|---:|---:|---:|
| True carriers and dates | 255 | 256 | 256 | 256 |
| One allele per marker with complete coverage and true dates | 255 | 256 | 252 | 245 |
| Same draws with real coverage gaps and true dates | 199 | 190 | 155 | 118 |
| Coverage gaps and recorded dates | 195 | 198 | 155 | 119 |
| Also remove sites preferentially | 19 | 29 | 4 | 2 |
| All sites, one group in 80% of families and the other in 20% | 3 | 2 | 3 | 0 |
| All sites, equal associations within each group | 236 | 237 | 236 | 236 |

The event count can exceed exact period recovery when an extra group coexists with the correct endpoints. The last two rows change the generating law under sparse coverage and recorded dates. With unequal participation, discovery still nominated the right groups in 193 branching and 187 fusion trials. Almost all failed the subsequent check. With equal associations the high event counts came with incorrect joint proposals somewhere in 24 branching and 73 fusion histories. The balanced result depends on both the sampling scheme and how constituents associate.

## One pattern can look like two

The columns distinguish the new comparison from the entire network. Each counts histories with at least one such proposal in any of five periods, out of 256. A network overlap here means two four-part groups sharing a pair. The transition rule also considers other group sizes.

| Control | New joint proposal | Original network overlap | Supplemented network overlap | Any split or merger in supplemented network |
|---|---:|---:|---:|---:|
| Population replacement alone | 0 | 0 | 0 | 0 |
| One quartet | 0 | 0 | 0 | 0 |
| Quartet and independent pair | 0 | 0 | 0 | 0 |
| Three independent pairs | 0 | 0 | 0 | 0 |
| Two disjoint quartets | 2 | 0 | 2 | 0 |
| One stable six-part group | 2 | 23 | 25 | 155 |
| One less strongly associated six-part group | 0 | 69 | 69 | 24 |
| Successive quartets in different periods | 0 | 0 | 0 | 0 |
| One group with independently participating private pairs | 166 | 62 | 182 | 0 |

In the ordinary controls the new rule's largest error rate was 2 of 256 histories, or 0.8% with a 95% Wilson interval of 0.2–2.8%. The new rule made incorrect proposals in zero balanced branching histories and two balanced fusion histories. The much higher rate of false events in a stable six-part group was already present in the original network. Recovering additional simulated events leaves those inherited errors in place.

In the final control, each private pair participates half the time, independently of the other pair. Both can participate together in a quarter of families. The expected correlations within the three pairs and across the eight links to the core are identical to those in the two-group simulation. Only the four associations between opposite private members change, from zero to 0.12. The original joint comparison asks whether these associations are weaker than the links to the core. They are weaker in both histories. The resulting error rate of 64.8% (95% interval 58.8–70.4%) explains the restricted decision.

## Testing one variable pattern

We used the first failure to design [one further comparison](SEPARATION_DESIGN.md). When the two private pairs participate independently in one pattern, a member of one pair has half as much expected association with an opposite private member as with a core member. In the balanced simulation of two separate groups, the expected association across private members is zero. The extra test asks for a smaller association than that halfway mark in both sets of families. It also requires a combined score above three. It preserves the initial cutoff, all the network proposals and the distinction between a supported event and a tentative one.

In the [follow-up](separation.json), the first joint rule reported an overlap in 174 of 256 fresh histories of one pattern with independently participating pairs. The stricter comparison supported an overlap in **11 of 256**, a reduction of 63.7 percentage points with a paired 95% bootstrap interval of 57.8–69.5 points. The observed 4.3% error rate met the specified limit. Its 95% Wilson interval of 2.4–7.5% includes rates above 5%. Among the eight ordinary controls, four disjoint-quartet histories received erroneous support. The remaining seven controls received none.

| Quantity on the same fresh draws, out of 256 | First joint check | Stricter check |
|---|---:|---:|
| Both groups identified after branching | 195 | 142 |
| Both groups identified before fusion | 197 | 142 |
| Correct split supported | 143 | 101 |
| Correct merger supported | 124 | 88 |
| False overlap when the private pairs participate independently | 174 | 11 |
| False overlap when both private pairs participate in one eighth of families | 255 | 176 |

The first two rows require both memberships to be correct in the period next to the event. The support check applies to those groups and leaves other proposals in the network. Each recovery rate of 55.5% has a 95% Wilson interval of 49.3–61.4%. Neither balanced direction had any incorrect group pair supported in any period under the stricter check. The stricter rule met the specified recovery and error requirements for these models.

An event receives support only if the two groups in that proposed split or merger are precisely the two groups passing the check at the corresponding date. The stricter rule supported 39.5% of splits (95% interval 33.7–45.6%) and 34.4% of mergers (28.8–40.4%). No incorrect split or merger passed the stricter check in the simulated cases. This is a narrower question than full reconstruction. In particular the unfiltered network still proposed at least one split or merger in 160 of 256 histories of a stable six-part group. None received the extra support. The controls kept the variable group in place through all five periods. A transition from one variable group to a stable one remains untested.

**The distinction remains sensitive to how often the private parts occur together.** In the final row, a single variable group includes both private pairs in one eighth of families and neither in another eighth. Each pair still participates half the time. The expected association between opposite private members drops to 0.06. The stricter check supported two groups in 176 histories, or 68.8% (95% interval 62.8–74.1%). This descriptive challenge shows why the result cannot establish that two groups were mutually exclusive. A minority group is also easy to miss. At 80% versus 20% participation, the stricter check recovered both groups after only two splits and before three mergers. With equal associations among active members it recovered them after 235 splits and before 223 mergers.

## Implications for pattern histories

The change in recovery came from comparing links jointly within each period. The ancestry adjustment, family identities, recognition method and transition rule were fixed across the comparisons. Detecting a shared core can be much easier than establishing which other constituents belong with it. A credible history needs to preserve competing groupings, show which events have supporting observations on both sides, and leave the exact nature of participation open.

Two short phases inside one unresolved period can also supply the same observations as two groups present at the same time. If the dates cannot order the families within that period, assigning the first set of families to an earlier phase and the second set to a later one changes none of the measured associations. Inferring coexistence at a finer resolution would require additional evidence about their dates.

All conclusions here are conditional on a search among twelve supplied loci, including six distractors in the balanced cases. Calibration used a different set of loci from evaluation. Both evaluations reused the four preselected sets and family schedules from the previous stress test. The simulator assigned the sampling schedules and marker gaps of 8,273 discovery families and 1,853 separate replication families to synthetic observations. The two sets of families used different contiguous blocks of twelve markers from each locus. The reference panel of 2,069 people contributed to background estimation alone. No empirical split, merger or line of descent has been validated, and these experiments made no changes to the public catalog.

## Verification and reproduction

The [design](OVERLAP_DESIGN.md) is fixed at `daef1b9`. The simulator moved into [shared research code](../pattern_atlas/research/simulation.py) at `38335da`. A fresh run of all 1,664 histories from the [previous study](CONCORDANCE_STRESS.md) took 127 seconds on 14 workers. Its input record, summary and compressed trials matched the original archive byte for byte. Commit `ef5a323` freezes the [joint search](../pattern_atlas/models/overlap.py), [calibration rule](../pattern_atlas/research/overlap.py), [experiment](overlap.py) and [recount](verify_overlap.py) before evaluation.

The [first evaluation](overlap.json) contains 3,840 histories from 256 seeds, including sensitivity cases. Its two runs took 63.8 and 73.4 seconds with 14 and ten workers. The 1,024 calibration histories took 44.9 and 48.8 seconds with twelve and eight workers. The [independent-participation comparison](SEPARATION_DESIGN.md) was specified in `a0c1afb` and implemented in `2de9dd0` before scoring. Its 4,096 fresh histories took 60.8 and 69.2 seconds with 14 and ten workers. All three pairs of runs produced identical input records, compressed trials and summaries. Separate calculations from the ledgers checked the first joint scores in 29,440 periods and the stricter decisions in 20,480 periods. The same seed supplies the families and draws for several comparisons.

The archives contain each stage's input record, compressed trials and summary under `overlap/4f38d7f8485e7bffc6b0179d824430f7476a8394a9f212181b6d6d05df950ba6/`. We compared the SHA-256 digests of all nine files between machines. To restore a missing archive, copy the same relative directory from `genetic-pattern-atlas/archives/` on the compute host to a fresh local directory under `work/archives/`. Retain any failed copy. The [evaluation summary](overlap.json) and [follow-up summary](separation.json) record their own trial digests. The verifier pins the calibration digest.

To recount the evidence from the repository root, use the following commands.

```sh
set -eu
DIR=work/archives/overlap/4f38d7f8485e7bffc6b0179d824430f7476a8394a9f212181b6d6d05df950ba6
python3 -BS -m audits.verify_overlap "$DIR/calibration"
python3 -BS -m audits.verify_overlap "$DIR/evaluation"
python3 -BS -m audits.verify_overlap "$DIR/separation"
```

Use the [pinned compute environment](../OPERATIONS.md#numerical-environment) and the same verified public release and catalog as concordance stress. Set `ARCHIVE` to the Atlas archive root and `REGISTRY` to the Genetic Networks repository. Run from the Atlas root on Linux. Use fresh output directories, with each stage completing before the next begins.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
STORE="$ARCHIVE/atlas-catalog/store"
RELEASE="$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
OUT=$(mktemp -d "$PWD/work/overlap.XXXXXXXX")
run_overlap_study() {
  stage=$1
  workers=$2
  dest="$OUT/$3"
  shift 3
  nice -n 10 python3 -B -W error -m audits.overlap \
    --store "$STORE" --release-dir "$RELEASE" --panel-dir "$PANEL" \
    --stage "$stage" --workers "$workers" --out-dir "$dest" "$@"
  python3 -BS -m audits.verify_overlap "$dest" --write "$dest/summary.json"
}
run_overlap_study calibration 12 calibration
run_overlap_study evaluation 14 evaluation --calibration "$OUT/calibration/summary.json"
run_overlap_study evaluation 10 repeat --calibration "$OUT/calibration/summary.json"
diff -qr "$OUT/evaluation" "$OUT/repeat"
cmp audits/overlap.json "$OUT/evaluation/summary.json"
run_overlap_study calibration 8 second_calibration
diff -qr "$OUT/calibration" "$OUT/second_calibration"
run_overlap_study separation 14 separation --calibration "$OUT/calibration/summary.json"
run_overlap_study separation 10 second_separation --calibration "$OUT/calibration/summary.json"
diff -qr "$OUT/separation" "$OUT/second_separation"
cmp audits/separation.json "$OUT/separation/summary.json"
```

The compressed ledgers contain one row per case and seed. The assignment maps the hidden roles to twelve catalog loci. Each period stores the two sets of 66 correlation scores in lexicographic order of locus pairs, measured in millionths. A null score means insufficient support. The original decision flags use unrounded scores. The nomination lists the proposed core first and then the two private pairs. The remaining fields give its verification score and the memberships and dated events for each search. Calibration retains the original network and individual scores before applying any cutoff. The follow-up also stores the additional decision for every period.

The standard-library recount checks the pinned inputs, seed schedule, trial digests and assignments. It reconstructs the original groups from link decisions, reevaluates the nominated comparison, checks graph endpoints and recomputes the paired decision. Numerical replay also tests generation, nomination among all candidates, correlation calculations, transition selection and validation in the Atlas history graph.
