# Reproduce the chromosome flank comparisons

The [frozen study](DESIGN.md) and scoring code are at atlas commit `013bdeeb4f681e1b8253adc8cc6e4662332bd0b2`. The study [manifest](checksums.sha256) also covers the compact results and their independent verifier. Run the following commands in a checkout containing the results. The compact check uses only Python 3.10 or later. The synthetic tests and numerical replay also need NumPy.

## Verify and replay

The [archive inventory](evidence/archives.tsv) lists two compressed tables totaling 606,937 bytes. The durable local copy is in `work/archives/flanks-013bdee/`. To restore it, copy `archives.tsv`, `families.tsv.gz` and `pairings.tsv.gz` from either `flanks-013bdee/primary/` or `flanks-013bdee/repeat/` under the project's compute storage root. A separate checkout can supply any directory with those three files as ARCHIVE. The study also supports full regeneration from the public inputs below. The original four-study ZIP is unchanged.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
ARCHIVE=${ARCHIVE:-work/archives/flanks-013bdee}
python3 -B verify.py
python3 -B -W error -m unittest discover -s flanks
python3 -B -W error flanks/summarize.py "$ARCHIVE" --replay
```

The 19,008 simulation rows are 2,112 trials viewed nine ways. Each row holds the simulated truth, the pairing probabilities under the three identity conditions and the fifth child's outcome and forecast. The 3,795 historical rows give an anonymous family index, group, cohort, chromosome, window, coverage and six sums of squared probability errors. A dot marks an abstention. Neither table contains genotypes. Replay checks the archive bytes, restores the paired group comparisons and bootstrap intervals, and compares all five result tables byte for byte.

## Prepare the public inputs

Use the [input pins](inputs.tsv) and an empty working directory WORK. Set NETWORKS and DISCOVERY to checkouts containing the specified commits. PANEL45 points to the 45-panel Study 71 bundle used in the [carrier study](../carriers/REPRODUCE.md). Its three files are `panel.tsv`, `markers.snp` and `panel.npz`. PHASED points to the prepared panel in the [calibration guide](../calibration/REPRODUCE.md#public-inputs). The [array inventory](../calibration/evidence/panel/arrays.tsv) provides sizes and hashes for all 88 phased population and chromosome arrays used here.

The historical matrix stores dosage of the first allele in the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) marker file, with 3 missing. The simulation uses alternate alleles and frequencies from the phased 1000 Genomes Phase 3 hapROH panel. Only the observation mask transfers between the two representations, by GRCh37 chromosome and physical position. For the historical calculation the genetic coordinates are the marker file's Morgans multiplied by 100. For simulation use the phased panel's genetic coordinates. Population codes CHB, FIN, GIH and LWK identify the four reference groups listed in the calibration files.

```sh
rev=70c55cbeae21a28edb5b0ffb96b4620944fdbb24
release=a836c695d7c894c16a7893174d265b37286dad636b4b9d9513a86b7bc6a9509c
tool=e01ce82b08ea845d57103420a6a15d8e45112898
mkdir -p "$WORK/toolkit"
git -C "$NETWORKS" archive "$rev" "releases/$release" > "$WORK/registry.tar"
tar -xf "$WORK/registry.tar" -C "$WORK"
git -C "$DISCOVERY" archive "$tool" genetic_network > "$WORK/toolkit.tar"
tar -xf "$WORK/toolkit.tar" -C "$WORK/toolkit"
export PYTHONPATH="$WORK/toolkit"
python3 -B -W error flanks/select_families.py "$WORK/releases/$release" \
    "$PANEL45/panel.tsv" "$WORK/selection"
cmp "$WORK/selection/selection.tsv" flanks/evidence/selection.tsv
```

The selection program checks the roster and registry identities before reading any marker values. The frozen plan hash binds all row numbers, including those used for references and masks. When running on separate machines, keep the plan in working storage and copy only that plan and the source files to the scoring environment. Preserve the relative paths of `calibration/inputs.tsv`, `calibration/evidence/panel/arrays.tsv` and `calibration/evidence/panel/alignment.tsv`.

## Rebuild both schedules

Production used Python 3.11.18 and NumPy 2.4.6 on Linux. Each invocation creates a fresh destination and verifies the panel data, marker order, array digests and plan. Use the thread limits above.

```sh
for run in primary repeat
do
    nice -n 15 python3 -B -W error flanks/run.py "$WORK/selection/plan.json" \
        "$PANEL45" "$PHASED" "$WORK/$run"
    nice -n 15 python3 -B -W error flanks/summarize.py "$WORK/$run" \
        --out "$WORK/${run}_summary"
done
diff -qr "$WORK/primary" "$WORK/repeat"
diff -qr "$WORK/primary_summary" "$WORK/repeat_summary"
python3 -B -W error flanks/summarize.py "$WORK/primary" --replay
```

Scoring took 14.32 and 13.73 seconds on one thread. Summaries took 0.14 and 0.16 seconds respectively. These timings exclude selection, transfer and the separate local replay. Both archives, their inventory and all five summary tables matched byte for byte.
