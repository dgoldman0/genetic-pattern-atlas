# Reproducing the parental reconstruction pilot

Run from the Genetic Pattern Atlas root. The [design](DESIGN.md) at revision `e57916403715f42518305bbfbb447c40253f67e0` includes the pre-scoring census correction. The [binding](evidence/binding.tsv) identifies the design, scoring files and temporary nomination plan by byte count and SHA-256. Revision `3ec19a14baeee7f9e6a19f270c3a3574e3b7e329` preserves the implementation, audit and compact results.

## Check the records

The compact check uses the Python standard library. The tests and numerical replay also require NumPy. Production used Linux, Python 3.11.18 and NumPy 2.4.6. The replay reads the four compressed tables listed in the [archive index](evidence/archives.tsv). Together they occupy 185,375 bytes. Each table uses case numbers, without genome arrays, individual marker calls or personal identifiers.

| File | Contents |
|---|---|
| `availability.tsv.gz` | Eligibility, coverage, cohort and anonymous family and connected group for all 83 cases |
| `historical.tsv.gz` | Per-child prediction losses for all six methods |
| `calibration.tsv.gz` | Per-child counts and sums of confidence and agreement in each bin |
| `controls.tsv.gz` | Per-replicate losses for the simulated draw and transmission, with mean configuration probabilities over the central blocks |

The local archive is `work/archives/reconstruction-e579164/`. The retained compute copies are `reconstruction-e579164/primary/` and `reconstruction-e579164/repeat/` relative to the project's compute storage root. To recover the archive, copy the four indexed files from either run to an empty directory and set ARCHIVE to that directory. Access to those copies is separate from Git. If neither is available, the public-input procedure below recreates them. The earlier [published ZIP](../EVIDENCE.md) supplies the original question indices and cohort labels.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 -B reconstruction/audit.py
python3 -B -W error -m unittest discover -s reconstruction
ARCHIVE=${ARCHIVE:-work/archives/reconstruction-e579164}
python3 -B -W error reconstruction/audit.py --archive "$ARCHIVE"
```

The audit checks file sizes and digests, recounts the supported children, verifies every scenario and replicate, checks the per-child means independently and rebuilds five result tables. The intervals in [comparisons.tsv](evidence/comparisons.tsv) use paired resampling of connected groups. A dot indicates an inapplicable or unsupported field. Error reductions are fractions. In [confidence.tsv](evidence/confidence.tsv), the lower limit of each bin is a percentage. In [simulated.tsv](evidence/simulated.tsv), the two endpoints use the same fitted configurations. The preference counts compare the mean probability of a star with that of a triangle over the hidden blocks, even in scenarios in which neither is true.

## Rebuild the nominations

Set NETWORKS to a checkout containing the [regional release commit](https://github.com/dgoldman0/genetic-networks/commit/54269ddeeae25526fe0505a2d7bea7450c0b0098), WORK to a fresh working directory and ZIP to the verified four-study ZIP. The release identifier is the SHA-256 of its inventory. The graph digest is identical to that of the [earlier historical searches](../tracking/REPRODUCE.md). The candidate collection has its own digest. The [selection code](nominate.py) verifies the pinned graph, relationships, pedigree holds, candidates, validation records and blind question table. It uses only the question number and cohort from the latter.

```sh
mkdir -p "$WORK"
rev=54269ddeeae25526fe0505a2d7bea7450c0b0098
release=81238c086aa9522981d22c516322e27394250057fdc1b8e86fb78487de1954c4
R="$WORK/releases/$release"
git -C "$NETWORKS" archive "$rev" "releases/$release/checksums.tsv" \
    "releases/$release/merged.jsonl" "releases/$release/context/merged" > "$WORK/input.tar"
tar -xf "$WORK/input.tar" -C "$WORK"
python3 -B reconstruction/audit.py --release "$R" --bundle "$ZIP"
python3 -B reconstruction/nominate.py "$R" "$ZIP" "$WORK/selection"
cmp reconstruction/evidence/intervals.tsv "$WORK/selection/intervals.tsv"
```

The audit repeats the group census using both endpoints of every pair and tests possible common starts independently of the interval intersections. It checks the complete plan against its recorded digest. Keep the resulting `plan.json` outside Git. It contains the selected public identifiers, coordinates and exclusions required for regeneration.

## Regenerate scores

Set PANEL to the original `target_32panel_dated` directory from [Study 63](https://github.com/dgoldman0/adna-cross-site-kinship/blob/5fd37651af0f31e6a72d08db3818f42a8eefda2a/63_karasuk3_consensus_snowball/asparn_schletz/outputs/inputs.tsv). The [public input manifest](../calibration/inputs.tsv) pins the three files by size and SHA-256. Use the [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW) GRCh37 marker order and genetic distances in Morgans. The first allele column is counted. Two-bit dosages 0, 1 and 2 yield first-allele draw probabilities of 0, 0.5 and 1. Code 3 is missing. This convention permits a single observed allele from an unphased person. The pilot uses the public marker observations in addition to availability.

Keep the thread limits above. Each invocation creates a new output directory and reads the original public bundle without modifying it.

```sh
nice -n 15 python3 -B -W error reconstruction/score.py \
    "$WORK/selection/plan.json" "$PANEL" "$WORK/primary" --workers 6
nice -n 15 python3 -B -W error reconstruction/score.py \
    "$WORK/selection/plan.json" "$PANEL" "$WORK/repeat" --workers 4
diff -qr "$WORK/primary" "$WORK/repeat"
for result in "$WORK"/primary/*.tsv
do
    cmp "$result" "reconstruction/evidence/$(basename "$result")"
done
python3 -B -W error reconstruction/audit.py --archive "$WORK/primary" --release "$R" --bundle "$ZIP"
```

The two runs took 4.344 and 4.620 seconds of elapsed machine time, respectively, including input verification, scoring, simulations and summaries. Every retained file agreed byte for byte. These times exclude the earlier coverage checks, group enumeration, transfers, tests and offline audits.
