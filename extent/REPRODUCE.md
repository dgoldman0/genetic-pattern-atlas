# Reproduce the neighboring-span study

The [design](DESIGN.md), model, tests and scoring programs were frozen at `c31c3eb67d98141e4f7ad55c053a7ec3463001d9`. The [study manifest](checksums.sha256) binds them to the compact evidence and audit. Use a checkout containing the results. Run commands from its root.

## Replay and recount

The [two anonymous archives](evidence/archives.tsv) total 235,856 compressed bytes. Recover the `historical/` and `simulation/` directories with their respective `archives.tsv` inventories and compressed tables from either `extent-c31c3eb/primary/` or `extent-c31c3eb/repeat/` under the project's compute storage root. A durable local copy is under `work/archives/`. Set ARCHIVE to use another copy. The independent recount uses only Python 3.10 or later. Replay also requires NumPy.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
ARCHIVE=${ARCHIVE:-work/archives/extent-c31c3eb}
python3 -B verify.py
python3 -B -W error extent/audit.py --archive "$ARCHIVE"
python3 -B -W error extent/results.py "$ARCHIVE"
```

Each of 286 historical rows contains a case and group index, subset indicators, side, coverage, call indicators and sums of squared prediction errors. The simulations give two ratios and a support flag for each of 1,056 paired trials, two sides and five conditions. The replay rebuilds the rates, intervals and decisions. The independent check reclassifies the ratios and recomputes prediction errors per child.

## Rebuild both runs

Follow the [carrier selection instructions](../copies/REPRODUCE.md#rebuild-the-selection) in a fresh WORK directory, preserving the toolkit imports and thread limits. Supply PANEL45 and the verified selection plan. Set SEARCH to the [original two-copy archive](../copies/evidence/archives.tsv) directory. PHASED points to the prepared [calibration panel](../calibration/REPRODUCE.md#public-inputs). The [input pins](../flanks/inputs.tsv) and [array inventory](../calibration/evidence/panel/arrays.tsv) identify the source files. Keep the calibration tables, carrier and two-copy sources, and flank study inputs and archive writer available in their original relative paths.

Historical predictions use the GRCh37 map and allele convention from the carrier search. Simulation uses alternate alleles and genetic positions from the phased arrays. We join missing positions by chromosome and physical position. No allele values cross between the two sources. We used Linux, Python 3.11.18 and NumPy 2.4.6. The scorer verifies both the requested inputs and the central searches before writing an archive.

```sh
python3 -B -W error -m unittest discover -s extent
for pass in primary repeat
do
    if [ "$pass" = primary ]; then jobs=4; else jobs=2; fi
    nice -n 10 python3 -B -W error extent/measure.py "$WORK/plan.json" "$PANEL45" \
        "$SEARCH" "$PHASED" "$WORK/$pass" --workers "$jobs"
    python3 -B -W error extent/results.py "$WORK/$pass" --out "$WORK/${pass}_summary"
done
diff -qr "$WORK/primary" "$WORK/repeat"
diff -qr "$WORK/primary_summary" "$WORK/repeat_summary"
python3 -B -W error extent/results.py "$WORK/primary"
```

Scoring took 6.02 seconds with four workers and 7.31 seconds with two. Each summary took 0.12 seconds. Both runs produced byte-identical archives and tables. The times exclude selection, transfer and independent local verification.
