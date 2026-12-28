# Reproduce the historical pattern search

Run the commands from the atlas root in a checkout with the results. The [design](DESIGN.md), [source bindings](dependencies.tsv), [partition](selection.tsv) and original analysis were fixed in `0a7d0f844d4d8a2f940124eea970bca15829a2eb`. The [proposals](proposals.tsv) and [discovery seal](seal.tsv) were recorded in `bf6861659e27086536871f9d3891c2803ca70db8` before replication. The [study manifest](checksums.sha256) covers the design, programs, tests, input references, viewer template and compact tables.

## Explore the graph

Python 3.10 or later can build the standalone page from compact counts without loading genomes or installing packages.

```sh
mkdir -p work/empirical
python3 -B verify.py
python3 -B empirical/graph_review.py --html work/empirical/relationships.html
```

Open `work/empirical/relationships.html` in a browser. Select a branch to see its two partners, or a partner to see every branch that selected it. Each cell shows partner occurrences divided by complete observations in that combination. Expand the marker details for the positions, alleles and pattern codes. The node labels use interval starts in centimorgans.

In the tables, the high group is a sum of the codes 8, 4, 2 and 1 for the cells 00, 02, 20 and 22 respectively. For example, group 1 singles out the last cell. The [marker inventory](evidence/patterns.tsv) gives the more frequent reference codes in marker order. The branch fixes the middle marker at its more frequent code. Each partner requires the less frequent code at the first marker and the more frequent code at the second.

## Replay the stored tables

The [six primary files](evidence/archives.tsv) occupy 41,590 compressed bytes. The [two exploratory files](evidence/review_archives.tsv) occupy 1,951 compressed bytes. The verified local copy is under `work/archives/empirical-0a7d0f8/`. To retrieve another copy, use the `empirical-0a7d0f8/` directory under the Atlas compute root. Copy the contents of `primary/` into an empty directory and the contents of `review2/primary/` into its `review/` subdirectory, including both indexes named `archives.tsv`. The corresponding `repeat/` and `review2/repeat/` copies are identical. Set ARCHIVE to the resulting parent directory.

```sh
set -eu
ARCHIVE=${ARCHIVE:-work/archives/empirical-0a7d0f8}
python3 -B -W error empirical/audit.py --archive "$ARCHIVE"
python3 -B -W error empirical/decide_search.py "$ARCHIVE"
python3 -B -W error empirical/graph_review.py --archive "$ARCHIVE"
```

The [audit](audit.py) verifies all eight files against the compact indexes and recovers the four sealed discovery tables. It independently evaluates the 14 contrasts in both panels, the repeated scores, prediction losses and control probabilities. It obtains the additive fit by projecting the four rates onto the plane with zero diagonal interaction. The original code fits weighted least squares. The [decision program](decide_search.py) and [graph summary](graph_review.py) reconstruct the stored tables. Each archive lists aggregate measurements, with no individual genotype records. Repeating the entire selection on every permutation needs the original inputs.

## Regenerate from public inputs

Use the [pinned release and toolkit exports](../multilocus/REPRODUCE.md#verify-the-release-and-rebuild-the-plan) through the assignment of the shell variable `release`. Set NETWORKS and DISCOVERY to the two checkouts, WORK to a fresh absolute output path and PANEL45 to the Study 71 merged 45-panel directory. The [input inventory](../multilocus/inputs.tsv) identifies the public roster, matrix and Allen Ancient DNA Resource version 66.p1 compatibility map by size and SHA-256. The selection uses only the release and roster. Full regeneration requires the panel matrix and marker map. Keep all source data read-only.

```sh
set -eu
export PYTHONPATH="$WORK/toolkit"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B -W error -m unittest discover -s empirical
python3 -B -W error empirical/roster.py "$release" "$PANEL45/panel.tsv" "$WORK/roster"
plan="$WORK/roster/plan.json"
seal=0fe48baee670f9bc8fe9114ec2978542102540034a491f7e20d0d0253bc879de
for pass in primary repeat
do
    if [ "$pass" = primary ]; then jobs=7; else jobs=4; fi
    frozen="$WORK/frozen_$pass"
    out="$WORK/$pass"
    nice -n 10 python3 -B -W error empirical/measure.py lock "$PANEL45" "$plan" "$frozen"
    cmp empirical/proposals.tsv "$frozen/proposals.tsv"
    cmp empirical/seal.tsv "$frozen/seal.tsv"
    nice -n 10 python3 -B -W error empirical/measure.py test "$PANEL45" "$plan" "$out" \
        --workers "$jobs" --frozen "$frozen" --sha "$seal"
    python3 -B -W error empirical/decide_search.py "$out"
    nice -n 10 python3 -B -W error empirical/support_review.py "$PANEL45" "$plan" \
        "$out/review" --workers "$jobs"
    python3 -B -W error empirical/audit.py --archive "$out"
done
diff -qr "$WORK/frozen_primary" "$WORK/frozen_repeat"
diff -qr "$WORK/primary" "$WORK/repeat"
```

The original Linux runs used Python 3.11.18, NumPy 2.4.6 and one numerical thread per worker. Discovery took 19.73 and 19.41 seconds. Replication with the 398 shuffled searches took 27.25 seconds with seven workers and 28.57 seconds with four. The discovery tables, primary archives and summaries matched byte for byte. The local roster regeneration also reproduced the original partition and digest.

The initial summary used the same column name for the local probability and its decision flag. The flag overwrote the printed probability. The reporting correction gives both probabilities distinct names and preserves the decisions. All 22 original decisions and every other primary summary table agreed with the corrected output. The measured archives were unchanged.

The [support and graph review](support_review.py) followed scoring. It reads discovery observations and the two fitting samples, checks the original discovery seal and repeats discovery under the same shuffle seeds. Its first launch stopped during import because another study had a module with the same name. The corrected import order loads the empirical search first. Both complete diagnostic runs produced identical tables. Their graph summaries describe features selected after scoring and do not enter the primary decision.
