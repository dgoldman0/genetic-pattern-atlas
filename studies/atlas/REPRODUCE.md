# Reproduce the atlas store and chr20–22 dual-builder pilot

Run all commands from the repository root. The prospective design, schema, builders and metadata split ([selection.tsv](selection.tsv)) were frozen at `4d23205` before reading any genotypes. Two pre-evaluation fixes preceded the scored archive: `6db9371` scoped `EvidenceBlock` provenance to genomic windows and made `short_ld_v1` branch-edge support pairwise after the first lock run triggered the store's duplicate-block guard; `7ac894e` added an Armijo backtracking line search to `fit_logistic_ridge` after inspecting the first evaluation rows exposed Newton-step overshoot (`Brier > 0.94`) on rare quasi-separated targets without altering any design parameter, split or threshold.

The [study manifest](checksums.sha256) covers the design, code, unit tests, dependency pins, locked discovery tables, compact summaries and archive index.

## Verify compact records and unit tests

Compact verification uses Python 3.10 or later and the standard library only. Unit tests require NumPy and cover store invariants, low-coverage ridge PCA unbiasedness, rare-event logistic convergence, PC-stratified permutations, short-LD EM recovery and IBD core discovery.

```sh
python3 -B verify.py
python3 -B -W error -m unittest discover -s atlas
```

## Replay the archived store and ledger

The durable local archive is stored outside Git at `work/archives/atlas-7ac894e/` (`63,120,565` bytes across `17` indexed files in `store/` and `ledger/`, recorded in [archives.tsv](evidence/archives.tsv)). To restore from compute storage, copy `primary/store` and `primary/ledger` from the `atlas-7ac894e/` run directory under the Atlas compute root into an empty directory and pass its path to `--archive`. The `repeat/` directory matches `primary/` byte for byte.

```sh
set -eu
ARCHIVE=${ARCHIVE:-work/archives/atlas-7ac894e}
python3 -B -W error atlas/audit.py --archive "$ARCHIVE"
python3 -B -W error atlas/decide.py "$ARCHIVE"
```

The archive audit checks every indexed file size and SHA-256 digest, reloads and validates `AtlasStore` (`870` blocks, `1,136` vertices, `1,433,510` incidences, `751` edges, `834` profiles), reconciles store counts with `support_census.tsv.gz`, and verifies that `decide.py` reproduces every committed summary table byte for byte.

## Regenerate from pinned public inputs

Export the pinned `genetic-networks` release (`b9953f11...`, release `5b5f6c49...`) and Discovery toolkit (`e01ce82b...`) as documented in [multilocus/REPRODUCE.md](../multilocus/REPRODUCE.md#verify-the-release-and-rebuild-the-plan). Set `release` to the verified release directory, `PANEL45` to the Study 71 merged 45-panel directory, and `WORK` to a fresh absolute output path. Keep all public inputs read-only.

```sh
set -eu
export PYTHONPATH="$WORK/toolkit"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 -B -W error -m unittest discover -s atlas
python3 -B -W error atlas/roster.py "$release" "$PANEL45/panel.tsv" "$WORK/roster"
plan="$WORK/roster/plan.json"
seal=94b8536b2a5818a81b74b87a3c2dc2fbc703848e30c8f5064e9508a9038b673c

for pass in primary repeat
do
    if [ "$pass" = primary ]; then jobs=6; else jobs=3; fi
    frozen="$WORK/frozen_$pass"
    out="$WORK/$pass"
    nice -n 10 python3 -B -W error atlas/measure.py lock "$PANEL45" "$plan" "$frozen"
    cmp atlas/seal.tsv "$frozen/seal.tsv"
    cmp atlas/ibd_cores.tsv "$frozen/ibd_cores.tsv"
    cmp atlas/short_ld_proposals.tsv "$frozen/short_ld_proposals.tsv"
    nice -n 10 python3 -B -W error atlas/measure.py test "$PANEL45" "$plan" "$out" \
        --workers "$jobs" --frozen "$frozen" --sha "$seal"
    python3 -B -W error atlas/decide.py "$out" --out "$WORK/${pass}_summary"
    python3 -B -W error atlas/audit.py --archive "$out"
done

diff -qr "$WORK/frozen_primary" "$WORK/frozen_repeat"
diff -qr "$WORK/primary" "$WORK/repeat"
diff -qr "$WORK/primary_summary" "$WORK/repeat_summary"
```

The production Linux runs used Python 3.11.18, NumPy 2.4.6, and single-threaded BLAS. Discovery lock took `46.79 s` and `46.16 s`; evaluation with `199` PC-stratified permutations took `132.03 s` with six workers and `155.03 s` with three. Store manifests (`9a820be6...`), compressed JSONL tables, deterministic `profiles.npz`, ledgers and summaries matched byte for byte.
