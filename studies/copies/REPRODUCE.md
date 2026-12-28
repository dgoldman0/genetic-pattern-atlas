# Reproduce the two-copy carrier search

The [design](DESIGN.md) and scoring code were frozen at `4301542fd0a2e2b1ed20a16a26f4cb5d907c9e43`. The [manifest](checksums.sha256) binds those files, the audit and the compact results. Start at the repository root in a checkout with the results.

## Replay

The [archive](evidence/archives.tsv) contains 4,053 rows with case numbers, group labels, scores, ranks, counts and control maxima. Restore `archives.tsv` and `search.tsv.gz` from either `copies-4301542/primary/` or `copies-4301542/repeat/` under the project's compute storage root. The durable local copy is under `work/archives/`. The cross-study comparison also needs the [original archive](../carriers/REPRODUCE.md). Set ARCHIVE and ORIGINAL to select other locations. Replay requires NumPy. The compact check needs only Python 3.10 or later.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
ARCHIVE=${ARCHIVE:-work/archives/copies-4301542}
ORIGINAL=${ORIGINAL:-work/archives/carriers-1228b9c}
python3 -B verify.py
python3 -B -W error copies/summary.py "$ARCHIVE"
python3 -B -W error copies/audit.py --compare "$ARCHIVE" "$ORIGINAL"
```

## Rebuild the selection

Use a fresh directory WORK. PANEL45 is the Study 71 merged panel, NETWORKS and DISCOVERY are the public source checkouts. The [original input pins](../carriers/inputs.tsv) identify the registry, toolkit, Allen Ancient DNA Resource v66.p1 marker map and genotype files. The GRCh37 coordinates in Morgans are multiplied by 100. The original nomination script also writes its own compact tables, so run it from the exported study in working storage. The new scorer checks the resulting plan against the [original binding](../carriers/evidence/binding.tsv).

```sh
rev=70c55cbeae21a28edb5b0ffb96b4620944fdbb24
rel=a836c695d7c894c16a7893174d265b37286dad636b4b9d9513a86b7bc6a9509c
tool=e01ce82b08ea845d57103420a6a15d8e45112898
mkdir -p "$WORK/toolkit"
git -C "$DISCOVERY" archive "$tool" genetic_network genetic_kinship > "$WORK/tools.tar"
tar -xf "$WORK/tools.tar" -C "$WORK/toolkit"
git -C "$NETWORKS" archive "$rev" "releases/$rel" > "$WORK/registry.tar"
tar -xf "$WORK/registry.tar" -C "$WORK"
git archive 01e883250c5310b2181f666ecea9fe463cc77fe5 carriers > "$WORK/carriers.tar"
tar -xf "$WORK/carriers.tar" -C "$WORK"
export PYTHONPATH="$WORK/toolkit:$PWD/carriers:$PWD/copies"
python3 -B -W error "$WORK/carriers/nominate.py" --release "$WORK/releases/$rel" \
    --roster "$PANEL45/panel.tsv" --out "$WORK/plan.json"
cmp "$WORK/carriers/evidence/binding.tsv" carriers/evidence/binding.tsv
python3 -B -W error -m unittest discover -s copies
```

## Score twice

Production used Linux, Python 3.11.18 and NumPy 2.4.6. Keep the original `carriers/` code and `flanks/evidence_io.py` available beside `copies/`. Each invocation checks the 4.5 GB matrix digest, marker and roster order and source pins. Workers share the read-only matrix using fork.

```sh
for pass in primary repeat
do
    if [ "$pass" = primary ]; then jobs=4; else jobs=2; fi
    nice -n 10 python3 -B -W error copies/search.py "$WORK/plan.json" "$PANEL45" \
        "$WORK/$pass" --workers "$jobs"
    python3 -B -W error copies/summary.py "$WORK/$pass" --out "$WORK/${pass}_summary"
done
diff -qr "$WORK/primary" "$WORK/repeat"
diff -qr "$WORK/primary_summary" "$WORK/repeat_summary"
python3 -B -W error copies/summary.py "$WORK/primary"
```

Scoring took 7.34 seconds with four workers and 9.59 seconds with two. Summaries took 0.16 and 0.15 seconds. Both archives and all tables matched byte for byte. The regenerated selection matched the pinned plan. The historical comparison checked all 1,465 original observed method and case combinations, including the outside, same-site and partial scores.
