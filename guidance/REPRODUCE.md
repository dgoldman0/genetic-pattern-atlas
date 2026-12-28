# Inspect and reproduce the starting point experiment

Revision `798ad4106e350ca1259531fd4612b7359b92a301` fixes the [study design](DESIGN.md), [input bindings](dependencies.tsv), generation, nomination, scoring, decision rules and synthetic tests before the public inputs were scored. Use a checkout that includes the results for the independent recount, [manifest](checksums.sha256) and viewer. Run the commands from the atlas root.

## Restore and check the archive

The verified local copy is `work/archives/guidance-798ad41/`. The two complete copies under the Atlas compute storage root are `guidance-798ad41/primary/` and `guidance-798ad41/repeat/`. To restore, copy either directory's contents to a new local directory and set ARCHIVE to that directory. Keep the index `archives.tsv` and both compressed tables together. The [recorded archive index](evidence/archives.tsv) specifies their names, byte counts and SHA-256 digests.

The files total 8,535,785 compressed bytes. The 39,872 search records cover 224 replicates, two observation regimes and 89 combinations of simulation and starting information. The 323,604 candidate records give local sequence numbers, coordinates, membership-weighted counts in both panels, chosen grouping, contrasts and recovery checks. A search can have no supported candidates. Neither compressed table contains genotype arrays, personal identifiers or historical assay masks.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
ARCHIVE=${ARCHIVE:-work/archives/guidance-798ad41}
cmp "$ARCHIVE/archives.tsv" guidance/evidence/archives.tsv
python3 -B verify.py
python3 -B -W error guidance/audit.py --archive "$ARCHIVE"
python3 -B -W error guidance/results.py "$ARCHIVE"
```

The [audit](audit.py) uses the Python 3.10 or later standard library. It recomputes each allowed contrast from the four rates, checks the selected form, supplied positions, rank order and replication score, then rebuilds the cutoffs and recounts the decisions. The [numerical replay](results.py) uses NumPy to reproduce the seven compact tables, including the paired resampling. Both use the archived sequence alignment and membership checks. Independent recalculation of those values and of candidates outside the shortlists requires full regeneration.

## Explore the trials

```sh
mkdir -p work/guidance
python3 -B -W error guidance/explore.py "$ARCHIVE" work/guidance/starting-patterns.html
```

Choose a fresh destination for each export. Open the generated HTML file locally in a browser. It needs no server or network. The [exporter](explore.py) verifies the archive index and cutoffs and inserts anonymous results into the [viewer template](viewer.html). Keep the populated file outside Git. The exporter also reports the descriptive breakdown of mistakes in the two-location and supplied-sequence searches, and first-step losses in the two-step search.

The initial display shows the first held-out trial, CHB 0, and a fixed proposed diagonal with one exceptional combination hidden in the data. Select **All six sequences** to compare a search using the same observations that can choose any grouping. Select **Another partner on a third chromosome** to inspect the first candidate from Y and the best candidate reached from that branch. Change the evidence to **Historical gaps** for the matched sparse observations.

The rows summarize all 128 evaluation trials in the displayed world. The cards show the best replication score for the selected trial, even on abstention. In the two-step search the first card shows the discovery leader, which determines where to search next. The marker interval numbers are starts in centimorgans. A, B and C, D follow each fit's own order, which can swap between fits. Scoring aligns sequences to the simulation only after selection. The 14 subset codes in the archive use bits 8, 4, 2 and 1 in cell order. A zero in the aligned column means the positions differ from the proposed target.

## Regenerate the complete searches

Use the [public selection procedure](../multilocus/REPRODUCE.md#verify-the-release-and-rebuild-the-plan) and [source preparation](../structures/REPRODUCE.md#rebuild-the-inputs). Set WORK to the new absolute working directory with the toolkit export and selection plan. Set PANEL45 to the Study 71 merged 45-panel bundle and PHASED to the directory containing the [phased calibration arrays](../calibration/evidence/panel/arrays.tsv). The [source index](../structures/inputs.tsv) binds the matrix, marker map, roster, plan metadata, reference files and aligned array manifests. Only the plan's disjoint mask pools and matrix callability enter this simulation. The [generator](generate.py) excludes the last two centimorgans of each interval, including from supplied sequences.

Production used Linux fork workers, Python 3.11.18, NumPy 2.4.6 and the thread limits above. Run after checking available memory, disk space and processor load. Each pass requires a new output directory.

```sh
export PYTHONPATH="$WORK/toolkit"
plan="$WORK/selection/plan.json"
python3 -B -W error -m unittest discover -s guidance
for pass in primary repeat
do
    if [ "$pass" = primary ]; then jobs=7; else jobs=4; fi
    nice -n 10 python3 -B -W error guidance/measure.py "$plan" "$PANEL45" "$PHASED" \
        "$WORK/$pass" --workers "$jobs"
    nice -n 10 python3 -B -W error guidance/results.py "$WORK/$pass" --out "$WORK/${pass}_summary"
done
diff -qr "$WORK/primary" "$WORK/repeat"
diff -qr "$WORK/primary_summary" "$WORK/repeat_summary"
diff -qr "$WORK/primary_summary" guidance/evidence
python3 -B -W error guidance/audit.py --archive "$WORK/primary"
python3 -B -W error guidance/results.py "$WORK/primary"
```

Measurement took 24.2 seconds with seven workers and 38.3 seconds with four. Summarization took about 1.8 seconds per pass. The compressed archives and all seven summary tables matched byte for byte. The second execution checks computational reproducibility with identical seeds. Replication within a search uses a second simulated sample.
