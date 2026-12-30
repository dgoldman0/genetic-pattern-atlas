# A smaller group within a sixteen-chromosome pattern

In the [worldwide biography](PATTERN_LIVES.md#fourteen-members-persist-in-the-fit-while-two-vary), the model kept fourteen members active across five periods. The states on chromosomes 7 and 12 joined them twice. The [history graph](../HISTORY.md) also places those two states in a smaller group with the states on chromosomes 5 and 6. This gave us a way to ask whether the two intermittent members were easier to predict within their smaller group.

**They were.** After adjustment for ancestry and technical differences, knowing the states on 5 and 6 reduced prediction error for 7 and 12 by **2.58%**. Using all four to predict the other twelve members increased error by **0.67%**. The first result held up when we removed the site contributing the most flagged families in each period. The second comparison lost predictive accuracy in every period.

The distinction matters for what we call persistence. The original model left 7 and 12 outside the larger group in years 0–999. In that same period, the states on 5 and 6 helped predict them in separate families. The evidence gives us reason to follow the smaller group separately. It leaves open whether the group ever separated from the larger pattern or shared a distinct origin.

## When did the smaller group help?

Each value is the percentage reduction in summed squared prediction error relative to the discovery sample mean for that period and target. A negative value means prediction got worse. The model fits one relationship per target per period. The main analysis adjusts for ancestry, assay, coverage and the fraction of observed markers. The tests use separate families and different marker halves for fitting and evaluation.

| Period | 5 and 6 predicting 7 and 12 | All four predicting the other twelve | All four flagged together in replication families |
|---|---:|---:|---:|
| Before −3000 | 1.22% | −2.03% | 3 |
| −3000 to −1001 | 0.73% | −1.40% | 0 |
| −1000 to −1 | 0.16% | −0.17% | 2 |
| 0 to 999 | 2.02% | −0.23% | 4 |
| 1000 to 2099 | 5.44% | −0.12% | 16 |

Only the last two periods exceeded all 99 matched exchanges for internal prediction. Omitting each period’s largest contributing site left gains of 1.84% and 2.55% in those periods. Both still exceeded their control ranges. The earlier periods leave the issue open. The estimates apply to the families sampled in each period, whose geographic composition changed considerably.

A constant relationship across periods already reduced internal error by 2.26% overall. Fitting it anew each period lowered the remaining error by another 0.33%, within the range of the exchanges. The data support internal predictability more strongly than they support a change in the strength of that relationship.

## Which early members participate in the West Eurasian concentration?

Before −3000 the earlier model grouped the states on chromosomes 8, 13 and 22. Four families had flags on two or more members of the full definition. All four had evidence on exactly two of these three early members. The [later concentration](PATTERN_LIVES.md#a-concentration-of-families-in-west-eurasia) in years 0–999 brings the early group into a much larger set of associations.

Of the 45 families flagged at two or more members during that later period, **36 had evidence for at least one of the early three**. Of those, 26 had one early member, eight had two, and two had all three. In 32 families an early member occurred alongside at least one of the other thirteen. Only four families had at least two flags on each side.

Chromosome 8 contributed most often. Its state was flagged in 28 of those 45 families. Removing that member alone would leave 33 families meeting the two-member rule. The next most frequent was the chromosome 3 state, in 15 families. The early members on chromosomes 22 and 13 appeared in eleven and nine families respectively. These counts overlap.

One site contributed 19 of the 45 families. After excluding it, **26 of 498 observable families** still met the rule. Seventeen of them had flags on both sides. The early three reduced adjusted prediction error for the remaining thirteen by 0.41% in that period, or 0.20% after site exclusion. Both reductions exceeded the largest matched control gain of about 0.13%. Across all five periods the adjusted advantage was smaller and fell inside the control range after site exclusion.

The early members participated in the later concentration, especially the state on chromosome 8. The intervening periods supply too little evidence to identify how they came together. The large difference between adjusted and unadjusted results also leaves population history central to the interpretation.

## Comparing the controls

The [prespecified comparisons](INTERNAL_PATTERNS_DESIGN.md) require a positive gain exceeding all 99 controls to describe an advantage. Within each country label, assay, period and family role, each control reassigns the entire predictor group together and refits both models. This preserves associations within each side. Variation between countries can still predict the target. In the primary analyses 1,806 of 1,853 worldwide replication families and 1,290 of 1,321 West Eurasian families had at least one exchange partner.

| Prediction | Adjusted gain | Adjusted controls | Adjusted gain after site exclusion | Controls after site exclusion | Unadjusted gain | Unadjusted controls |
|---|---:|---:|---:|---:|---:|---:|
| 5 and 6 → 7 and 12 | 2.584% | −0.421 to 1.112% | 1.643% | −0.518 to 0.590% | 17.351% | 13.305 to 16.297% |
| Four → other twelve | −0.666% | −0.395 to 0.068% | −0.919% | −0.647 to −0.068% | 4.066% | 3.027 to 4.741% |
| Early three → other thirteen | 0.195% | −0.301 to 0.152% | 0.101% | −0.262 to 0.149% | 1.577% | −0.438 to 0.234% |

The unadjusted gains after site exclusion were 18.48%, 4.77% and 0.45% respectively. The first and third exceeded their controls. Only the unadjusted West Eurasian comparison favored separate slopes over the constant slope beyond all exchanges, with and without the largest contributing sites. Each adjustment changes the target, so subtracting gains across adjustments cannot estimate how much genuine association was removed.

All 135 target and period combinations met the support requirements in each analysis. The three primary comparisons used 3,646, 21,674 and 16,126 predictions respectively. These totals count family and target combinations. Each family can contribute several predictions. Predictions concern estimated carrier probabilities from observed marker blocks. The full-marker flags in the counts include model estimates, and the template definitions previously used the complete discovery markers. These were selected examples from previously examined data. The controls describe the observed comparisons without supplying a discovery rate, a confidence interval or evidence of descent.

## Verification and reproduction

The [design](INTERNAL_PATTERNS_DESIGN.md) was fixed at `7fafd7f` and the [study code](internal_patterns.py) at `bbc951a`. The [numerical model](../pattern_atlas/models/group_prediction.py) fits the three forecasts on supplied arrays. Tests with known slopes check that changing held-out outcomes leaves fitted slopes unchanged. They also cover constant targets, missing predictors, single-period support and control permutations.

The [aggregate results](internal_patterns.json) give the prediction counts, sums of squared errors, control ranges and per-target gains needed for review. For each target, `losses` lists the baseline, constant and period-specific squared error sums, in that order. The individual target gains can be calculated as 100 times one minus the ratio to the baseline. Member counts follow the chromosome order specified for the full definition. No person or site identifier is required to recount these comparisons.

The runs at 12 and eight workers took 99.5 and 119.7 seconds. They reproduced the same result bytes. Recounting all 12 analysis settings reproduced their reported losses and comparisons. The two independent builds of the [extended history graph](../HISTORY.md#query-the-cumulative-biographies) also matched.

Use the [pinned numerical environment](../OPERATIONS.md#numerical-environment) and set `REGISTRY` and `ARCHIVE` to absolute paths for the read-only Genetic Networks checkout and the Atlas archives. Run from the project root. The history input is the graph **before** adding these predictions.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
HISTORY="$ARCHIVE/history/f77344056d877460301d2c17b28b0122cee5df5254a5ff83a65c8658a02c0f6f"
RELEASE="$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
mkdir -p work
OUT=$(mktemp -d "$PWD/work/internal.XXXXXXXX")
for workers in 12 8
do
  nice -n 10 python3 -B -W error -m audits.internal_patterns \
    --store "$STORE" --release-dir "$RELEASE" --panel-dir "$PANEL" --history "$HISTORY" \
    --reports audits --workers "$workers" --output "$OUT/$workers.json"
  cmp "$OUT/$workers.json" audits/internal_patterns.json
done
python3 -BS -m unittest discover -s tests -p test_biography_history.py
```
