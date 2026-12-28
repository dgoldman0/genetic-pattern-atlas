# Reproduce the search for compound patterns

The [design](DESIGN.md), [input pins](inputs.tsv), simulator, search, calibration, tests and decision code were fixed in local revision `5c949d15e224f36125862c82806d822ff1475d08` before the public arrays were scored. Use a checkout with the reported results for the [manifest](checksums.sha256), independent audit and inspection tool. Run from the atlas root.

## Restore and check the archive

The durable checkout copy is `work/archives/structures-5c949d1/`. Under the Atlas compute storage root the two verified copies are `structures-5c949d1/primary/` and `structures-5c949d1/repeat/`. To recover a missing local copy, copy either directory's contents to a fresh folder and set ARCHIVE to that folder. Keep the index `archives.tsv` and both compressed tables together. Compare the index with the [recorded file sizes and SHA-256 digests](evidence/archives.tsv).

The two compressed files total 2,050,830 bytes. The 6,720 search records cover seven source populations, 32 replicates each, three observation regimes, five worlds and two methods. The 80,640 candidate records retain the 12 shortlisted relationships per search. Each record gives anonymous local indices and genetic map positions, weighted counts and denominators for each combination in both samples, scores and recovery checks. The archives contain no genomes, personal identifiers or assay masks.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
ARCHIVE=${ARCHIVE:-work/archives/structures-5c949d1}
cmp "$ARCHIVE/archives.tsv" structures/evidence/archives.tsv
python3 -B verify.py
python3 -B -W error structures/audit.py --archive "$ARCHIVE"
python3 -B -W error structures/results.py "$ARCHIVE"
```

The [audit](audit.py) uses the Python 3.10 or later standard library. It independently recomputes the contrasts from the four cells, checks support, order, replication scores, null thresholds and outcomes, and compares every unphased copy control with its original. It also recounts the post-test breakdown of sparse errors. The [numerical replay](results.py) needs NumPy and rebuilds all six summary tables including the paired intervals. Reconstructing the sequences, verifying their membership estimates and repeating the search outside the shortlist require full regeneration.

## Inspect one search

```sh
python3 -B structures/review.py "$ARCHIVE" --world positive negative balanced
python3 -B structures/review.py "$ARCHIVE" --mode sparse --world negative --all
```

The [viewer](review.py) defaults to the first evaluation replicate, CHB 0, the phased data and joint search. It shows the leading discovery candidate if displaced, the candidate that won on replication, and whether it cleared the threshold. Use `--all` for every shortlisted relationship. Options include `--pop`, `--rep`, `--mode`, `--method` and `--world`. The numbers for the alternatives are local sequence indices. Their order can change when a different observation regime learns the sequences again. The display uses the learned order. The recovery check aligns the sequences against the planted ones only after ranking.

A centimorgan (cM) is the unit of genetic map distance. Positions are interval starts. The four frequencies use both phased copies when available, counting each synthetic diploid at most once per combination. For single draws the display gives membership-weighted frequencies. The replication score is the weaker of the absolute discovery difference and the second-panel difference measured in the discovery direction. A reversal gives a negative score.

## Rebuild the inputs

Follow [Verify the release and rebuild the plan](../multilocus/REPRODUCE.md#verify-the-release-and-rebuild-the-plan) with the pinned public registry and Discovery exports. Keep WORK as a fresh absolute path, PANEL45 as the Study 71 merged 45-panel directory, and PHASED as the [public aligned array directory](../calibration/evidence/panel/arrays.tsv) from the [autosomal calibration](../calibration/REPRODUCE.md). The plan provides only its two disjoint sets of mask indices to the simulator. The registry and family connections play no role in scoring. The historical matrix contributes a Boolean callability indicator per site.

The [source reader](material.py) verifies the plan, public panel digests, roster, marker order and each 1000 Genomes array. The calibration input manifest identifies the Phase 3 hapROH 1240K GRCh37 source. Retain its aligned allele coding, transversion filter and map. For each source population, the first 40 eligible reference donors supply the allele counts. The other donors supply simulated sequences. The two masked regions and the observation process are specified in the [design](DESIGN.md).

## Regenerate and repeat

The full runs used Linux fork workers, Python 3.11.18 and NumPy 2.4.6. Use the thread limits above and an independent new output directory for each run.

```sh
export PYTHONPATH="$WORK/toolkit"
plan="$WORK/selection/plan.json"
python3 -B -W error -m unittest discover -s structures
for pass in primary repeat
do
    if [ "$pass" = primary ]; then jobs=4; else jobs=2; fi
    nice -n 10 python3 -B -W error structures/experiment.py "$plan" "$PANEL45" "$PHASED" \
        "$WORK/$pass" --workers "$jobs"
    nice -n 10 python3 -B -W error structures/results.py "$WORK/$pass" --out "$WORK/${pass}_summary"
done
diff -qr "$WORK/primary" "$WORK/repeat"
diff -qr "$WORK/primary_summary" "$WORK/repeat_summary"
diff -qr "$WORK/primary_summary" structures/evidence
python3 -B -W error structures/audit.py --archive "$WORK/primary"
python3 -B -W error structures/results.py "$WORK/primary"
```

Measurement took 42.8 seconds with four workers and 77.4 seconds with two. Each summary took about 0.6 seconds. Both archives and both sets of summary tables matched byte for byte. The independent local replay used the verified compressed copy. This repetition checks computation with the same seeds. The second panel within each trial supplies the separate observations for replication.
