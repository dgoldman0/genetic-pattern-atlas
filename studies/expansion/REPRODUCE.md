# Reproducing the 45-panel rare-marker expansion

Run all commands from the Genetic Pattern Atlas root. Commit `abe1376` freezes [DESIGN.md](DESIGN.md), [inputs.tsv](inputs.tsv), the nomination and scoring scripts, unit tests and [roster.tsv](evidence/roster.tsv) before any historical scoring ran. The [binding](evidence/binding.tsv) records byte counts and SHA-256 digests for all frozen source files and the nominated `plan.json` (`aeb77e1788ed00a9e1a24bb9f459392010756c9e16a42da7bebb13ba08b07ec4`).

## Offline checks and archive replay

The compact check uses only the Python standard library. The unit tests and numerical archive replay also require NumPy, and the end-to-end tests and selection replay require pinned [Discovery 0.8.4 / Genetic Kinship 0.2.4](https://github.com/dgoldman0/genetic-network-discovery/tree/e01ce82b08ea845d57103420a6a15d8e45112898) (`e01ce82b08ea845d57103420a6a15d8e45112898`) on `PYTHONPATH`. Production ran on Linux with Python 3.11.18 and NumPy 2.4.6.

The four compressed row-level trial tables listed in [archives.tsv](evidence/archives.tsv) occupy `1,197,709` bytes in total and contain only anonymous track/case indices, coverage counts and summary losses (no genotypes or personal identifiers).

| File | Bytes | Contents |
|---|---:|---|
| `availability.tsv.gz` | 8,505 | Eligibility, band counts, cohort and anonymous family/group labels for all `100` / `123` / `110` cases |
| `historical.tsv.gz` | 89,324 | Per-child Brier and log-loss across all methods, `projected` and `pilot` for `eligible`, `common` and `rare` views (`666` rows) |
| `calibration.tsv.gz` | 191,499 | Per-child counts and sums of stated confidence and observed agreement in each reliability bin |
| `controls.tsv.gz` | 908,381 | Per-replicate draw and transmission losses (`eligible` and `rare`) and state masses for `3,816` simulated controls |

The local durable archive sits at `work/archives/expansion-abe1376/`. Matching compute copies sit at `expansion-abe1376/primary/` and `expansion-abe1376/repeat/` under the project's compute storage root.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 -B -W error expansion/audit.py
ARCHIVE=${ARCHIVE:-work/archives/expansion-abe1376}
python3 -B -W error expansion/audit.py --archive "$ARCHIVE"
```

To run the unit tests and rebuild the nomination plan, export `genetic_network` and `genetic_kinship` from Discovery commit `e01ce82b08ea845d57103420a6a15d8e45112898` into `$WORK/toolkit` and set `PYTHONPATH="$WORK/toolkit"`:

```sh
python3 -B -W error -m unittest discover -s expansion -v
```

## Rebuild nominations and regenerate scores

Set `NETWORKS` to a checkout of `genetic-networks` at commit `70c55cbeae21a28edb5b0ffb96b4620944fdbb24` (release `a836c695d7c894c16a7893174d265b37286dad636b4b9d9513a86b7bc6a9509c`), `DISCOVERY` to `genetic-network-discovery` at `e01ce82b08ea845d57103420a6a15d8e45112898`, `PANEL45` to the verified Study 71 `merged_45panel` directory pinned in [inputs.tsv](inputs.tsv), `PILOT_PLAN` to the frozen pilot `plan.json` (`f69f29fe...`), `PILOT_ROSTER` to Study 63 `target_32panel_dated/panel.tsv` (`57cb0940...`), and `WORK` to a fresh directory.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p "$WORK/toolkit"
git -C "$DISCOVERY" archive e01ce82b08ea845d57103420a6a15d8e45112898 genetic_network genetic_kinship \
    | tar -x -C "$WORK/toolkit"
export PYTHONPATH="$WORK/toolkit"

REL="$NETWORKS/releases/a836c695d7c894c16a7893174d265b37286dad636b4b9d9513a86b7bc6a9509c"
python3 -B -W error expansion/nominate.py \
    "$REL" "$PANEL45/panel.tsv" "$PILOT_PLAN" "$PILOT_ROSTER" "$WORK/selection"
cmp expansion/evidence/roster.tsv "$WORK/selection/roster.tsv"

nice -n 15 python3 -B -W error expansion/score.py \
    "$WORK/selection/plan.json" "$PANEL45" "$WORK/primary" --workers 6 --verify-npz
nice -n 15 python3 -B -W error expansion/score.py \
    "$WORK/selection/plan.json" "$PANEL45" "$WORK/repeat" --workers 4
diff -qr "$WORK/primary" "$WORK/repeat"
for result in "$WORK"/primary/*.tsv
do
    cmp "$result" "expansion/evidence/$(basename "$result")"
done
python3 -B -W error expansion/audit.py --archive "$WORK/primary" \
    --release "$REL" --roster "$PANEL45/panel.tsv" \
    --pilot-plan "$PILOT_PLAN" --pilot-roster "$PILOT_ROSTER"
```

The primary run (six workers, including full 4.5 GB `panel.npz` SHA-256 verification) took `7.278 s` of elapsed machine time; the repeat run (four workers) took `6.260 s`. Every retained archive and summary table matched byte for byte across both runs.
