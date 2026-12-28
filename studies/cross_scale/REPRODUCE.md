# Reproduce the CrossScaleStore v2 and chr20–22 *cis* integration pilot

Run all commands from the repository root. The schema-v2 store, unified five-role split ([selection.tsv](selection.tsv)), copy-resolved `ibd_clade_v2` engine and prospective protocol ([DESIGN.md](DESIGN.md)) were frozen at `5e0650c` before reading any genotypes. The discovery calibrations ([calibration.tsv](calibration.tsv)), 60 B1 proposals ([b1_proposals.tsv](b1_proposals.tsv)) and seal ([seal.tsv](seal.tsv)) were locked at `fae8196` before accessing `evaluation`. The [first dual-builder pilot](../atlas/README.md) remains unmodified and read-only.

The [study manifest](checksums.sha256) covers the design, code, unit tests, dependency pins, locked discovery files, compact summaries and archive index.

## Verify compact records and unit tests

Compact verification uses Python 3.10 or later and the standard library only. Unit tests require NumPy and check schema-v2 cross-scale edges, nuclear-family and cross-view anti-leakage rejection, byte-deterministic round-trip serialization, machine-epsilon agreement with `copies/partition.py`, and LOO two-copy allele gains.

```sh
python3 -B verify.py
python3 -B -W error -m unittest discover -s cross_scale
```

## Replay the archived store v2 and ledger

The durable local archive lives outside Git at `work/archives/cross-scale-5e0650c/` (`18,039,682` bytes across `18` indexed files in `store/` and `ledger/`, recorded in [archives.tsv](evidence/archives.tsv)). To restore from compute storage, copy `primary/store` and `primary/ledger` from the `cross-scale-5e0650c/` run directory under the Atlas compute root into an empty directory and pass it to `--archive`. The `repeat/` directory matches `primary/` byte for byte.

```sh
set -eu
ARCHIVE=${ARCHIVE:-work/archives/cross-scale-5e0650c}
python3 -B -W error cross_scale/audit.py --archive "$ARCHIVE"
python3 -B -W error cross_scale/decide.py "$ARCHIVE"
```

The archive audit verifies every file size and SHA-256 digest in `archives.tsv`, reloads and validates `CrossScaleStore` (`1,147` blocks, `867` vertices, `302,611` incidences, `2,283` edges including `2,260` cross-scale edges, `860` profiles), reconciles store counts with `support_census.tsv.gz`, and checks byte-for-byte summary replay.

## Regenerate from pinned public inputs

Export the pinned `genetic-networks` release (`b9953f11...`, release `5b5f6c49...`) and Discovery toolkit (`e01ce82b...`) as documented in [multilocus/REPRODUCE.md](../multilocus/REPRODUCE.md#verify-the-release-and-rebuild-the-plan). Set `release`, `PANEL45` (Study 71 merged 45-panel bundle), and `WORK` to a fresh absolute output directory. Keep all source inputs read-only.

```sh
set -eu
export PYTHONPATH="$WORK/toolkit"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 -B -W error -m unittest discover -s cross_scale
python3 -B -W error cross_scale/roster.py "$release" "$PANEL45/panel.tsv" "$WORK/roster"
plan="$WORK/roster/plan.json"
seal=46be9e43707c5df43ed09720f7007ef982d1eb8fe5a9d6d8c6590246b1fc8095

for pass in primary repeat
do
    if [ "$pass" = primary ]; then jobs=6; else jobs=3; fi
    frozen="$WORK/frozen_$pass"
    out="$WORK/$pass"
    nice -n 10 python3 -B -W error cross_scale/measure.py lock "$PANEL45" "$plan" "$frozen"
    cmp cross_scale/seal.tsv "$frozen/seal.tsv"
    cmp cross_scale/calibration.tsv "$frozen/calibration.tsv"
    cmp cross_scale/b1_proposals.tsv "$frozen/b1_proposals.tsv"
    nice -n 10 python3 -B -W error cross_scale/measure.py test "$PANEL45" "$plan" "$out" \
        --workers "$jobs" --frozen "$frozen" --sha "$seal"
    python3 -B -W error cross_scale/decide.py "$out" --out "$WORK/${pass}_summary"
    python3 -B -W error cross_scale/audit.py --archive "$out"
done

diff -qr "$WORK/frozen_primary" "$WORK/frozen_repeat"
diff -qr "$WORK/primary" "$WORK/repeat"
diff -qr "$WORK/primary_summary" "$WORK/repeat_summary"
```

Production Linux runs used Python 3.11.18, NumPy 2.4.6, and single-threaded BLAS. Discovery lock took `52.06 s` and `52.55 s`; evaluation with `199` PC-stratified permutations took `89.21 s` with six workers and `95.67 s` with three. Store manifests (`500383f6...`), JSONL tables, deterministic `profiles.npz`, ledgers and summaries matched byte for byte.
