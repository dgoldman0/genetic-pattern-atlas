# Reproduce the cross-chromosome comparisons

The [design](DESIGN.md), [input pins](inputs.tsv), [selection](evidence/selection.tsv), models and decisions were fixed at `bc2490ac7238fadc7579b33066492cd3c30675ec`. The first measurement stopped when the frequency estimator received an empty list of markers. Physical exclusions left no transversions in one paired window on chromosome 8 from 20 to 28 cM. Revision `4af2570c16bf245a139c1220db2d34835c81daa4` retained every candidate in that window with no support. The case list, simulation training and simulation test archives matched the interrupted run byte for byte. There was no historical archive or decision table from that attempt.

Use a checkout with the results. The [manifest](checksums.sha256) covers the frozen design, code, audit, inputs and tables. Run from the atlas root. Use a fresh output directory for each regeneration.

## Check the stored observations

The [four compressed tables](evidence/archives.tsv) total 4,115,133 bytes. The durable local copy is `work/archives/multilocus-4af2570/`. To restore from project compute storage, copy the contents of `multilocus-4af2570/primary/` or `multilocus-4af2570/repeat/` under the Atlas compute root to a new directory and set ARCHIVE to that directory. Keep each of the subdirectories `cases`, `train`, `test` and `historical`, including its own `archives.tsv` index.

The case table contains anonymous group labels, site candidate indices, counts of contacts and case descriptors for 287 historical queries. Each other table contains one row per locus and candidate or simulated version, with support, coordinates and the three local scores. Within a simulation the first three rows per locus are the same target with background, full and partial sharing. Within a historical search the first one or two rows are withheld targets. The next 20 rows in either setting are the cohort competitors. Additional historical rows complete the same-site pool. The archives contain no genotypes. The plan that maps case indices back to the pinned roster is regenerated separately.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
ARCHIVE=${ARCHIVE:-work/archives/multilocus-4af2570}
python3 -B verify.py
python3 -B -W error multilocus/audit.py --archive "$ARCHIVE"
python3 -B -W error multilocus/results.py "$ARCHIVE"
```

The compact check and [independent recount](audit.py) use Python 3.10 or later. The recount obtains the eleven-subset sum from coefficients of a polynomial and rechecks the two-copy assignments, ranks, controls and intersection counts. The [full replay](results.py) requires NumPy. It refits the calibration, recomputes the cutoffs and rebuilds the summaries and [decisions](evidence/decisions.tsv). The simulation table repeats the same removal search for each matched condition. Each row's `outside_any` and `outside_both` describe the same 20 outside candidates. Count that search once. The `flat` score is a single total copied into both columns for ranking. Its threshold crossings give no route assignment.

## Verify the release and rebuild the plan

Set NETWORKS and DISCOVERY to the public Git checkouts, PANEL45 to the Study 71 merged 45-panel bundle and WORK to a fresh absolute path. The input table identifies the exact panel, marker file and source digests. A copy of just the public `panel.tsv` roster suffices for selection. No genotype file is opened here.

```sh
mkdir -p "$WORK/toolkit"
rev=b9953f115f4c2719b0ad41454ac5ca1e5daded87
rel=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
tool=e01ce82b08ea845d57103420a6a15d8e45112898
git -C "$NETWORKS" archive "$rev" "releases/$rel" > "$WORK/registry.tar"
tar -xf "$WORK/registry.tar" -C "$WORK"
git -C "$DISCOVERY" archive "$tool" genetic_network genetic_kinship > "$WORK/toolkit.tar"
tar -xf "$WORK/toolkit.tar" -C "$WORK/toolkit"
export PYTHONPATH="$WORK/toolkit"
release="$WORK/releases/$rel"
python3 -B -W error -m unittest discover -s multilocus
python3 -B -W error multilocus/select_routes.py "$release" "$PANEL45/panel.tsv" "$WORK/selection"
plan="$WORK/selection/plan.json"
python3 -B -W error multilocus/audit.py --inputs "$plan" "$release" "$PANEL45/panel.tsv"
```

The toolkit tar digest identifies the export used for the run. Its Git tree is fixed by the revision and the two paths. The [selector](select_routes.py) requires agreement with the recorded byte count and SHA-256 digest of the plan. The input audit checks every recorded pedigree direction, chromosome allocation, site pairing, contributor interval and participant split. For offline verification of the entire release, run `python3 -B "$NETWORKS/catalog.py" --verify "$release"` with the catalog at the stated revision.

Compared with the earlier [45-panel input](../carriers/inputs.tsv), the updated release has the same merged graph, relationship table, held endpoints and retired-assay mappings. The regional file has a different digest. Comparing its 3,385 pair records in order found changes in the source references of 1,032 records. All interval lists agreed. The new study binds the updated collection.

## Regenerate and repeat

Use the full PANEL45 bundle and set PHASED to the directory of [aligned public arrays](../calibration/evidence/panel/arrays.tsv) from the [autosomal calibration](../calibration/REPRODUCE.md). The code verifies the matrix and its roster and marker order, then the digest of every phased input read. Linux workers share the matrix by fork. Production used Python 3.11.18 and NumPy 2.4.6.

```sh
for pass in primary repeat
do
    if [ "$pass" = primary ]; then jobs=4; else jobs=2; fi
    nice -n 10 python3 -B -W error multilocus/measure.py "$plan" "$PANEL45" "$PHASED" \
        "$WORK/$pass" --workers "$jobs"
    nice -n 10 python3 -B -W error multilocus/results.py "$WORK/$pass" --out "$WORK/${pass}_summary"
done
diff -qr "$WORK/primary" "$WORK/repeat"
diff -qr "$WORK/primary_summary" "$WORK/repeat_summary"
python3 -B -W error multilocus/results.py "$WORK/primary"
python3 -B -W error multilocus/audit.py --archive "$WORK/primary"
```

The four-worker measurement took 7.98 seconds and the two-worker repeat took 9.82 seconds. Summaries took 1.29 and 1.28 seconds respectively. All four archives, indexes and summary tables matched byte for byte. The separate local numerical replay used Python 3.13.7 and NumPy 2.3.3.
