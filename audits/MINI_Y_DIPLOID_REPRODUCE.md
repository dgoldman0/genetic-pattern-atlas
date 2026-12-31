# Reproducing the diploid mini-Y comparison

[Report](MINI_Y_DIPLOID.md) · [Design at 6116618](MINI_Y_DIPLOID_DESIGN.md) · [Original survey at ba968e3](MINI_Y_SURVEY_REPRODUCE.md) · [Query examples](../GUIDE.md#query-the-mini-y-survey)

Run from the Atlas root. The compact checks below require only the Python standard library. The first verifies the frozen survey. The second binds this supplement to its design, summary, survey, observation manifest and three table digests.

```sh
python3 -BS -W error -m audits.verify_mini_y_survey
python3 -BS -W error -m audits.verify_mini_y_diploid
python3 -BS -W error -m unittest discover -s tests -p test_diploid_supplement.py
```

## Recover the observations

Set `ARCHIVE` to the local archive root, usually `$PWD/work/archives`. The durable compute archive preserves the same paths under `genetic-pattern-atlas/archives/`. Recover the original survey with its [archive instructions](MINI_Y_SURVEY_REPRODUCE.md#recover-the-detailed-evidence). For a missing diploid copy, set `COMPUTE_ARCHIVE` to the mounted archive root or its remote copy source. Copy into a fresh directory.

```sh
set -eu
HASH=ce98b23347eddff61595aebd1727c27612c1b2ea314ebb7d739cb04657f52dd2
DIPLOID="$ARCHIVE/mini-y-diploid/$HASH"
EVIDENCE="$ARCHIVE/mini-y-survey/cd1452c8d8ee4a642397ec66f9266dadbddac9768e7181c57f5142b6c1e65e3f"
if [ ! -e "$DIPLOID" ]
then
  mkdir -p "$DIPLOID"
  rsync -a "$COMPUTE_ARCHIVE/mini-y-diploid/$HASH/" "$DIPLOID/"
fi
printf '%s  %s\n' "$HASH" "$DIPLOID/manifest.json" | sha256sum -c -
```

The manifest binds 22 compressed chromosome ledgers, about 11 MiB together. They contain positional observation masks, corrected and archived tests, controls and counts. People occupy bits in manifest order, first the 68 direct diploid records sorted by individual identifier and then the 33 retained Study 83 records in source order. For inferred copies, bits `2i` and `2i+1` refer to the two copies of retained person `i`, starting at zero. The family masks use those bit pairs for I3949 and I6714 in that order, paternal first. The source genotypes and identity crosswalk stay with the public inputs.

### Recount without access to genotypes

This verifies each observation ledger and the corresponding real candidate and tree ledgers. It rejoins the frozen marker definitions, checks the phase bounds and sample partitions, recomputes the Holm adjustments and historical decisions, and regenerates the compact results. The original survey's shuffled discovery ledgers belong to its own [full recount](MINI_Y_SURVEY_REPRODUCE.md#recount-without-genotype-access).

```sh
mkdir -p work
OUT=$(mktemp -d "$PWD/work/diploid.XXXXXXXX")
nice -n 15 python3 -BS -W error -m audits.verify_mini_y_diploid \
  --diploid "$DIPLOID" --survey "$EVIDENCE" --out "$OUT/tables"
for f in mini_y_diploid.json mini_y_diploid_cores.tsv mini_y_diploid_branches.tsv mini_y_diploid_pairs.tsv
do
  cmp "audits/$f" "$OUT/tables/$f"
done
```

The core table contains 47 admissions and the 33 other definitions with supported modern branches. The branch table contains the 35 primary comparisons, 51 comparisons on admitted or joint cores (two also primary), and two additional comparisons with both concordant states directly observed. The pair table covers all 271 regional leads. In that table `forced` counts extensions required on one copy by direct genotypes and `forced_phase` counts the subset with independent modern linkage. In the summary, `possible` includes `forced`. Counts of definitions and counts of person–definition observations have separate keys. The branch arrays use 00, 01, 10, 11. A certain combined string can occur alongside another possible state. The single-state test also requires homozygous tags.

## Replay from the public measurements

Use the [survey runtime and input procedure](MINI_Y_SURVEY_REPRODUCE.md#full-numerical-replay) with the same `REGISTRY`, `RELEASE`, verified `PANEL`, `STORE`, `PUBLIC`, `PHASE_PYTHON` and exported toolkit path. The frozen historical and modern inputs are the survey's `inputs` and `phase` directories. Set `INPUTS` and `PHASE` to these directories. Their manifests must equal the records in `$EVIDENCE/manifest.json`. The phased reader used Python 3.11.18, NumPy 2.4.6 and h5py 3.16.0. The main run used Python 3.13.18 and NumPy 2.5.5 on Linux. The matrix reader also requires `zstd`.

Set `ADNA` to the read-only ancient DNA project with the public pileups and checkpoints referenced by Study 83. Set `AADR` to the directory containing the first four files of [Study 63's input inventory](../../adna-cross-site-kinship/63_karasuk3_consensus_snowball/outputs/inputs.tsv). They are the v66.p1 annotation, 2M compatibility marker and individual files, and compressed transposed genotype matrix. Use the following pinned study tables. Their hashes are in the [input reader](../pattern_atlas/research/diploid_inputs.py). The evidence manifest records the original sizes and SHA-256 digests for the matrix files and the 66 retained products.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p work
OUT=$(mktemp -d "$PWD/work/diploid-replay.XXXXXXXX")
mkdir "$OUT/meta"
git -C "$ADNA" archive 03f9b961c5929e5609daf9df852874be4d634275 \
  63_karasuk3_consensus_snowball/outputs/inputs.tsv \
  63_karasuk3_consensus_snowball/outputs/karasuk3_diploid_qc.tsv \
  73_regional_lineage_markers/outputs/all_rare_haplotypes.tsv \
  83_imputed_regional_affinity/outputs/archive.tsv \
  83_imputed_regional_affinity/outputs/archive_sample.tsv \
  83_imputed_regional_affinity/outputs/archive_panel.tsv \
  89_mini_y_demographic_profiles/outputs/states.tsv > "$OUT/meta.tar"
tar -xf "$OUT/meta.tar" -C "$OUT/meta" --strip-components=2
nice -n 15 "$PHASE_PYTHON" -B -W error -m unittest discover -s tests -p test_diploid_patterns.py
nice -n 15 python3 -B -W error -m unittest discover -s tests -p test_core_survey.py
nice -n 15 "$PHASE_PYTHON" -B -W error -m audits.mini_y_diploid_inputs \
  --meta "$OUT/meta" --aadr "$AADR" --adna "$ADNA" --public "$PUBLIC" \
  --inputs "$INPUTS" --evidence "$EVIDENCE" --out "$OUT/prepared"
nice -n 15 python3 -B -W error -m audits.mini_y_diploid_panel \
  --meta "$OUT/meta" --prepared "$OUT/prepared" --release-dir "$RELEASE" \
  --store "$STORE" --panel-dir "$PANEL" --evidence "$EVIDENCE" --out "$OUT/screened"
```

The inventory and family screen are pinned by digest. The reader verifies all four Karasuk-3 genotype totals. It also reproduces the 681 discrepancies in 2,205,146 earlier single-allele calls compared to imputed homozygotes in Study 83. Of 208,139 survey positions, 110,477 align uniquely to the read products with matching A/C or G/T alleles in either order. A direct read call requires depth at least eight and normalized likelihood at least 0.99 under the [specified error model](MINI_Y_DIPLOID_DESIGN.md#evidence-and-controls). The imputed dosage requires posterior probability at least 0.99 and agreement with the two stored alleles. Of 232,787 read calls and 3,326,961 inferred genotypes, 232,067 were comparable and 196 differed. Both methods use the same underlying reads. Correlated errors, damage and mapping bias can survive the screens.

Check [compute capacity](../OPERATIONS.md#compute-execution-discipline) first. The study used eight low-priority workers, followed by serial comparisons of chromosomes 21 and 22. The control permutes genotypes with their missingness independently at each marker within source and period, using seed 50,000 plus the chromosome number. It keeps the two imputed alleles together. The program checks the original historical counts before converting the phased route to assay coding. The frozen survey runner explicitly replays its original coding.

```sh
nice -n 15 python3 -B -W error -m audits.mini_y_diploid \
  --meta "$OUT/meta" --prepared "$OUT/prepared" --screen "$OUT/screened" \
  --inputs "$INPUTS" --phase "$PHASE" --evidence "$EVIDENCE" --out "$OUT/measured" --workers 8
diff -qr "$DIPLOID" "$OUT/measured"
nice -n 15 "$PHASE_PYTHON" -B -W error -m audits.mini_y_diploid_cases \
  --aadr "$AADR" --diploid "$OUT/measured" --survey "$EVIDENCE"
```

The final check independently unpacks the public matrix and enumerates possible chromosome assignments and trio transmissions. It verified 22,440 person–string comparisons, including all admissions, the four strings per primary or admitted split, both additional two-state comparisons and the reported wider search examples. To regenerate the tables, set `DIPLOID="$OUT/measured"` and run the recount above. Keep the raw matrix, prepared inputs, person records and compressed ledgers outside version control.
