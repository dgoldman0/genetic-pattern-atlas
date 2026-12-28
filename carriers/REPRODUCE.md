# Reproducing the multi-contributor carrier-search study

Run all commands from the Genetic Pattern Atlas root. Commit `1228b9c` freezes [DESIGN.md](DESIGN.md), [inputs.tsv](inputs.tsv), the nomination, model, scoring, summarization and audit scripts, unit tests, [roster.tsv](evidence/roster.tsv) and [pools.tsv](evidence/pools.tsv) before any historical scoring ran. The [binding](evidence/binding.tsv) records byte sizes and SHA-256 digests for all frozen source files and the nominated `plan.json` (`dbdac9cf51424b546fe64da327a0ac9af0a0b564529bff100dfb66042608a69c`).

## Offline checks and archive replay

The compact check uses only the Python standard library. The unit tests and numerical archive replay require NumPy, and nomination replay requires pinned [Discovery 0.8.4 / Genetic Kinship 0.2.4](https://github.com/dgoldman0/genetic-network-discovery/tree/e01ce82b08ea845d57103420a6a15d8e45112898) (`e01ce82b08ea845d57103420a6a15d8e45112898`) on `PYTHONPATH`. Production ran on Linux with Python 3.11.18 and NumPy 2.4.6.

The three compressed row-level trial tables listed in [archives.tsv](evidence/archives.tsv) occupy `237,769` bytes in total and contain public roster identifiers, marker counts, search pool counts, ranks and scores (no genotype arrays).

| File | Bytes | Contents |
|---|---:|---|
| `availability.tsv.gz` | 10,983 | Per-case marker counts, observation counts, pool sizes and support status across `743` trials (`150 × 4` clique + `143` parent-withheld) |
| `historical.tsv.gz` | 129,230 | Per-method scores, ranks, no-carrier decoy maxima, same-site maxima, partial-match scores and EM weight diagnostics (`3,715` rows) |
| `controls.tsv.gz` | 97,556 | Matched known-inheritance simulated controls across all four regimes (`3,000` rows, including opposite-copy and partial controls) |

The local durable archive sits at `work/archives/carriers-1228b9c/`. Matching compute copies sit at `carriers-1228b9c/primary/` and `carriers-1228b9c/repeat/` under the project's compute storage root.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 -B -W error carriers/audit.py
ARCHIVE=${ARCHIVE:-work/archives/carriers-1228b9c}
python3 -B -W error carriers/audit.py --archive "$ARCHIVE"
```

To run the unit tests, export `genetic_network` and `genetic_kinship` from Discovery commit `e01ce82b08ea845d57103420a6a15d8e45112898` into `$WORK/toolkit` and set `PYTHONPATH="$WORK/toolkit"`:

```sh
python3 -B -W error -m unittest discover -s carriers -v
```

## Rebuild nominations and regenerate scores

Set `NETWORKS` to a checkout of `genetic-networks` at commit `70c55cbeae21a28edb5b0ffb96b4620944fdbb24` (release `a836c695d7c894c16a7893174d265b37286dad636b4b9d9513a86b7bc6a9509c`), `DISCOVERY` to `genetic-network-discovery` at `e01ce82b08ea845d57103420a6a15d8e45112898`, `PANEL45` to the verified Study 71 `merged_45panel` directory pinned in [inputs.tsv](inputs.tsv), and `WORK` to a fresh directory.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p "$WORK/toolkit"
git -C "$DISCOVERY" archive e01ce82b08ea845d57103420a6a15d8e45112898 genetic_network genetic_kinship \
    | tar -x -C "$WORK/toolkit"
export PYTHONPATH="$WORK/toolkit:$PWD/carriers"

REL="$NETWORKS/releases/a836c695d7c894c16a7893174d265b37286dad636b4b9d9513a86b7bc6a9509c"
python3 -B -W error carriers/nominate.py \
    --release "$REL" --roster "$PANEL45/panel.tsv" --out "$WORK/plan.json"

nice -n 10 python3 -B -W error carriers/score.py \
    --plan "$WORK/plan.json" --panel-dir "$PANEL45" --out "$WORK/primary" --workers 6 --verify-npz
python3 -B -W error carriers/summarize.py --archive "$WORK/primary" --out "$WORK/primary_summary"

nice -n 10 python3 -B -W error carriers/score.py \
    --plan "$WORK/plan.json" --panel-dir "$PANEL45" --out "$WORK/repeat" --workers 4
python3 -B -W error carriers/summarize.py --archive "$WORK/repeat" --out "$WORK/repeat_summary"

diff -qr "$WORK/primary" "$WORK/repeat"
diff -qr "$WORK/primary_summary" "$WORK/repeat_summary"
for result in "$WORK"/primary_summary/*.tsv
do
    cmp "$result" "carriers/evidence/$(basename "$result")"
done
python3 -B -W error carriers/audit.py --archive "$WORK/primary" \
    --release "$REL" --roster "$PANEL45/panel.tsv"
```

The primary run (six workers, including full 4.5 GB `panel.npz` SHA-256 verification) took `7.04 s` of elapsed machine time (`4.55 GB` peak RSS); the repeat run (four workers) took `5.74 s`. Every compressed archive and summary table matched byte for byte across both runs.
