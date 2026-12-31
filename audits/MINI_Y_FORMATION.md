# Do particular mini-Y triples recur more often than individual counts predict?

**The number of repeated triples was consistent with individual mini-Y abundance.** Among 93 regional mini-Ys qualified without evaluation families, we observed 80 distinct triples in both the discovery and evaluation samples. Matched chromosome exchanges that preserved each person's mini-Y count and each mini-Y's frequency predicted 80.53. The aggregate count provides no evidence that particular combinations formed preferentially under these conditions.

[Design](MINI_Y_FORMATION_DESIGN.md) · [Results](mini_y_formation.json) · [Previous study](MINI_Y.md) · [Reproduction](#reproduction)

## Why the comparison changed

A person with one mini-Y on each of eight chromosomes contributes 56 different triples. In the evaluation sample, one representative had evidence for ten mini-Ys on eight chromosomes and contributed 104 of the 284 triple observations. Several people can contribute the same triple. We counted each combination just once if it appeared in both samples.

The [previous control](MINI_Y.md#stronger-evidence-for-the-members-of-a-triple) exchanged whole chromosomes between matched representatives. Every mini-Y kept its frequency, but the two people could finish with different numbers of mini-Ys than they started with. In 199 exchanges, the median number of shared triples was 56 and the highest was 74. The observed 80 exceeded every control.

We kept the same matches and sampled uniformly from the exchanges that left each representative's total unchanged. A stricter comparison also kept the distribution of those totals over chromosomes. For example, a person with two mini-Ys on one chromosome and one on each of two others kept that arrangement, though the chromosome identities could change. This fixes each person's number of opportunities to contribute a triple.

| What each person kept | Shared triples observed | Exact expectation | Central 95% of controls | Upper tail |
|---|---:|---:|---:|---:|
| **Mini-Y count** | **80** | **80.53** | **70–92** | **0.5599** |
| Mini-Y count and distribution over chromosomes | 80 | 81.36 | 71–93 | 0.6132 |

We calculated the expectation by enumerating every eligible assignment within each matched pair. The ranges come from 19,999 independent draws of the whole sample per comparison. In the primary test, 11,197 draws had at least 80 shared triples. The one-sided tail includes the observed result among 20,000 outcomes. The threshold was 0.05. This reanalysis used the same observations that prompted the question.

## How much could the exchanges change?

At fixed counts, 204 distinct triples could each occur in both samples under some assignment. **Thirty had to recur in every assignment.** Of the other 174 possible triples, 50 recurred, compared with 50.53 expected. Among those 50, exchanges could remove the evidence in discovery alone for 31, in evaluation alone for seven and in either sample for 12. Only 19 of the 80 observed recurrences could therefore be lost by changing the evaluation sample alone.

Of 587 evaluation representatives, 43 had strict evidence on three or more chromosomes, including 18 on at least four. Of the 25 matched pairs containing at least one of the 43, 14 allowed the two people to exchange mini-Ys while keeping their totals, and 13 could change which triples appeared in the pair. Two further pairs could produce triples where neither representative originally had one, because the same number of mini-Ys could spread across more chromosomes. Matching limits the test's ability to distinguish associations shared by similar people.

| Catalog and control | Discovery pairs able to change triples | Evaluation pairs able to change triples | Individually possible shared triples | Guaranteed shared triples |
|---|---:|---:|---:|---:|
| 93, count | 243 | 15 | 204 | 30 |
| 93, count and distribution | 227 | 12 | 193 | 31 |
| Original 123, count | 314 | 20 | 588 | 238 |
| Original 123, count and distribution | 299 | 19 | 559 | 238 |

## Does one observation account for the result?

| Additional comparisons at fixed counts | Observed | Control median | Central 95% |
|---|---:|---:|---:|
| Shared triples when only evaluation changes | 80 | 79 | 74–84 |
| Shared triples when only discovery changes | 80 | 80 | 70–91 |
| Shared triples after removing the most influential representative | 58 | 58 | 50–66 |
| Evaluation representatives supporting any shared triple | 25 | 22 | 18–26 |
| Shared triples supported by at least two representatives in each sample | 2 | 1 | 0–3 |

We repeated the removal separately in each draw, choosing the person in either sample whose loss removed the most shared triples. A person can contribute to more triples than would disappear on removal because other representatives also support some of them. Under the stricter control the removal also left 58 shared triples, equal to the control median.

## Comparison with the original catalog

The original 123-state catalog used evaluation families for qualification, so its results are exploratory. It gave 330 shared triples, of which 238 were guaranteed at fixed counts. We expected 326.90 at fixed counts and 325.98 with the distribution over chromosomes fixed as well. One secondary result warrants caution. Three triples had multiple representatives in each sample, compared with a median of one. The upper tails were 0.0539 and 0.03985 respectively across the two controls. This comparison had no separate discovery threshold, and the 93-state catalog gave two such triples with upper tails of 0.3330 and 0.3549.

## Scope of the inference

We retained the [previous sampling and matching](MINI_Y_DESIGN.md#public-inputs-and-separation) of 7,999 discovery and 587 evaluation representatives. Each came from a separate connected group of recorded relationships. The 3,839 discovery pairs and 233 evaluation pairs matched within region, country, period and assay, using 20 ancestry coordinates and coverage. Unmatched representatives stayed fixed. We counted evidence for an exact fitted state when at least half the markers were measured, at least two minor alleles were observed and the fitted carrier probability reached 0.80. A missed threshold leaves carriage uncertain.

The test asks whether **more distinct combinations recur** than these constraints predict. It cannot rule out a particular association, explain why some people have more detectable mini-Ys or decide whether a combination persisted through time. Individual abundance can reflect ancestry, observation quality and the biology of the patterns themselves. The result removes the earlier excess of recurring triples as evidence for preferential formation. The [negative result for two-member fragments](MINI_Y.md) stands. Recognition from larger fragments remains untested.

## Reproduction

Use the [prior mini-Y archive](MINI_Y_REPRODUCE.md) and the formation archive. Each directory below is available under the same relative path in the local archive root and the durable compute copy under `genetic-pattern-atlas/archives`. Retrieve both complete directories if absent. The new directory contains `summary.json` and `matches.json.gz`. Each matched pair lists indices in the prior catalog's sparse observations, with −1 for a row without strict evidence. The files contain no new allele measurements.

From the repository root, set `ARCHIVE` to the archive root, normally `work/archives`. With Python and NumPy, replay the draws directly from the two compact archives.

```sh
set -eu
PRIOR="$ARCHIVE/mini-y/34553f9f2629b364a6ea5685066362e7cc782c89da945a60c675413bc49e9c21"
FORMATION="$ARCHIVE/mini-y-formation/093514be5f3bc9a3a8396ff0a529faaee80374c81a83edf82c298bd584bf0e83"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B -W error -m unittest discover -s tests -p test_formation.py
nice -n 10 python3 -B -W error -m audits.mini_y_formation --prior "$PRIOR" --verify "$FORMATION"
```

To regenerate the matches, use the [numerical preparation](MINI_Y_REPRODUCE.md#numerical-replay) with Python 3.13.18 and NumPy 2.5.5. Keep `PRIOR` and `FORMATION` as above and set `PREPARED` to the directory containing the verified `observations.npz`. Use a new output directory for each run.

```bash
set -eu
RUN=$(mktemp -d work/formation.XXXXXXXX)
nice -n 10 python3 -B -W error -m audits.mini_y_formation \
    --prior "$PRIOR" --inputs "$PREPARED" --out "$RUN/result"
diff -qr "$FORMATION" "$RUN/result"
```

The [runner](mini_y_formation.py) verifies the original census, repeats the 199 unrestricted exchanges for each catalog and checks every permitted assignment against its margins. The [conditional sampler](../pattern_atlas/models/formation.py) computes exact probabilities and scores the randomized assignments. The [tests](../tests/test_formation.py) include an exhaustive comparison, six planted shared triples, a fixed eight-chromosome observation and an example with several mini-Ys per chromosome. The two runs from independently prepared arrays took 8.9 and 8.8 seconds and produced identical files. Each result digest covers the full sequence of six statistics per draw.
