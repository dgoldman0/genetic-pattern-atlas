# Reproducing the mini-Y survey

[Report](MINI_Y_SURVEY.md) · [Pre-scoring design](MINI_Y_SURVEY_DESIGN.md) · [Post-result diagnostic](MINI_Y_DIAGNOSTIC.md) · [Queries](../GUIDE.md#query-the-mini-y-survey)

Run the commands from the Atlas root. The design at `5eac86d` supersedes the initial plan at `5011b02`. The [sweep study](SWEEPS.md) at `00523589a2f32559661b178db484faaf637bc946` supplied a motivation for the dense search. The survey reads no sweep scores. The [frozen catalog](../OPERATIONS.md#local-pattern-catalog) comes from Atlas source `66d36809d738dd8242b968e36300d8153ad9a26f`.

## Compact checks

```sh
python3 -BS -W error -m audits.verify_mini_y_survey
python3 -BS -W error -m unittest discover -s tests -p test_core_supplement.py
```

These standard-library checks verify table digests, design identity, counts, thresholds and the selected-set connectivity calculation. They exercise the query index and history graph without loading genomes. The [summary](mini_y_survey.json) binds the [admissions](mini_y_cores.tsv), [all pair attempts](mini_y_pairs.tsv), [supported modern splits](mini_y_branches.tsv) and [sequence and frequency diagnostic](mini_y_diagnostic.json).

## Recover the detailed evidence

Set `ARCHIVE` to the local archive root, normally `$PWD/work/archives`. The same relative directory is preserved under the durable compute archive `genetic-pattern-atlas/archives/`. The directory name is the SHA-256 digest of its manifest.

```sh
set -eu
HASH=cd1452c8d8ee4a642397ec66f9266dadbddac9768e7181c57f5142b6c1e65e3f
EVIDENCE="$ARCHIVE/mini-y-survey/$HASH"
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
```

If the local evidence is absent, set `COMPUTE_ARCHIVE` to the mounted archive root or its remote copy source. Copy into a new location and check it before use.

```sh
test ! -e "$EVIDENCE"
mkdir -p "$EVIDENCE"
rsync -a "$COMPUTE_ARCHIVE/mini-y-survey/$HASH/" "$EVIDENCE/"
```

The manifest covers 88 compressed files, about 52 MiB altogether. Each chromosome has a candidate ledger and a tree ledger for observed and shuffled data. The candidate ledger includes proposals, unadjusted and adjusted tests, structural flags, failed comparisons, the chosen pair extensions and competing block nominations. The tree ledger retains the compatible runs, unresolved splits and raw oriented comparisons. The recount applies branch corrections across chromosomes. Marker columns and within-core offsets are zero based. Positions are GRCh37 base pairs. The first assay allele has code 1. The third element of a tag pair is 1 when both tags use the same polarity.

### Recount without genotype access

Use Python with NumPy, the verified store and a read-only checkout of adna-cross-site-kinship in `ADNA`. The recount used Python 3.13.7 and NumPy 2.3.3. Run the following setup for either the recount or a new numerical replay.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p work
OUT=$(mktemp -d "$PWD/work/mini-y-survey.XXXXXXXX")
PRIOR="$OUT/prior"
mkdir "$PRIOR"
git -C "$ADNA" archive 03f9b961c5929e5609daf9df852874be4d634275 \
  73_regional_lineage_markers/outputs/all_rare_haplotypes.tsv \
  87_mini_y_time_depth/outputs/patterns.tsv \
  89_mini_y_demographic_profiles/outputs/states.tsv \
  90_minor_ancestry_fragments/outputs/chromosomes.tsv \
  90_minor_ancestry_fragments/outputs/donors.tsv \
  90_minor_ancestry_fragments/outputs/events.tsv \
  90_minor_ancestry_fragments/outputs/placements.tsv > "$OUT/prior.tar"
tar -xf "$OUT/prior.tar" -C "$PRIOR" --strip-components=2
nice -n 10 python3 -B -W error -m audits.mini_y_placements "$PRIOR" > "$PRIOR/placements.json"
```

For an offline recount use the saved diagnostic below. For a full replay, skip this copy and run the numerical steps in the next section first.

```sh
cp audits/mini_y_diagnostic.json "$PRIOR/"
```

Rebuild the tables in the new directory. The checker verifies the 88 digests, reconstructs both catalog comparisons, checks candidate adjustments and decisions, recomputes branch decisions and simulated power, and compares the placements and diagnostic with their pins. The placement replay checks the original two panels donor by donor before adding the intermediate panel.

```sh
nice -n 10 python3 -B -W error -m audits.verify_mini_y_survey \
  --evidence "$EVIDENCE" --store "$STORE" --prior "$PRIOR" --out "$OUT/tables"
for f in mini_y_survey.json mini_y_cores.tsv mini_y_pairs.tsv mini_y_branches.tsv mini_y_diagnostic.json
do
  cmp "audits/$f" "$OUT/tables/$f"
done
```

## Full numerical replay

Use the setup above with a fresh `OUT`. Supply `REGISTRY` for Genetic Networks, `DISCOVERY` for Genetic Network Discovery, `PUBLIC` for the [calibration inputs](../studies/calibration/inputs.tsv), and `PHASE_PYTHON` for the phased reader. The reader checks the population and pedigree files and 22 Phase 3 hapROH files by size and digest. The eligibility and map checks use the public 45-panel Tàrrega-inclusive collection and the frozen catalog. Leave the original grids, collection and inputs read-only.

The historical calculations used Linux with fork support, Python 3.13.18, NumPy 2.5.5, SciPy and the pinned toolkit below. The toolkit supplies Genetic Network Discovery 0.9.0, Genetic Kinship 0.2.6 and Adaptive Kinship 0.5.0. The phased reader used Python 3.11.18, NumPy 2.4.6 and h5py 3.16.0. The environment versions enter the manifests. Use the same runtime for a byte comparison.

```sh
TOOLKIT="$OUT/toolkit"
mkdir "$TOOLKIT"
git -C "$DISCOVERY" archive ffe1594e551a1f5f306ce1114f6decdd2987febe > "$OUT/toolkit.tar"
tar -xf "$OUT/toolkit.tar" -C "$TOOLKIT"
export PYTHONPATH="$TOOLKIT:$TOOLKIT/genetic_kinship:$TOOLKIT/adaptive_kinship"
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(nice -n 10 python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
python3 -B -W error -m unittest discover -s tests -p test_mini_y_survey.py
python3 -B -W error -m unittest discover -s tests -p test_core_survey.py
```

Check capacity under the [compute procedure](../OPERATIONS.md#compute-execution-discipline). The runs used eight and seven input workers, then twelve and seven workers for nominations, testing and reconstruction. Each directory must be new.

```sh
for RUN in primary repeat
do
  D="$OUT/$RUN"
  mkdir "$D"
  N=7
  INPUT_WORKERS=7
  if [ "$RUN" = primary ]
  then
    N=12
    INPUT_WORKERS=8
  fi
  nice -n 10 "$PHASE_PYTHON" -B -W error -m audits.mini_y_phase \
    --marker-file "$PANEL/markers.snp" --public "$PUBLIC" --output "$D/phase"
  nice -n 10 python3 -B -W error -m audits.mini_y_inputs \
    --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" --public "$PUBLIC" \
    --out "$D/inputs" --workers "$INPUT_WORKERS"
  nice -n 10 python3 -B -W error -m audits.mini_y_blocks \
    --inputs "$D/inputs" --workers "$N" --out "$D/blocks"
  nice -n 10 python3 -B -W error -m audits.mini_y_survey \
    --inputs "$D/inputs" --phase "$D/phase" --blocks "$D/blocks" --prior "$PRIOR" \
    --workers "$N" --out "$D/results"
  nice -n 10 python3 -B -W error -m audits.mini_y_diagnostic \
    --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
    --cores audits/mini_y_cores.tsv --out "$D/check.json"
done
for FILE in phase/phase.json inputs/inputs.json blocks/blocks.json check.json
do
  cmp "$OUT/primary/$FILE" "$OUT/repeat/$FILE"
done
diff -qr "$OUT/primary/results" "$OUT/repeat/results"
cp "$OUT/primary/check.json" "$PRIOR/mini_y_diagnostic.json"
EVIDENCE="$OUT/primary/results"
```

Finish with the table rebuild above. The diagnostic checks only the frozen admissions and reads their allele strings and counts again. It cannot change a nomination. The input, phase and block manifests bind every derived file. The two runs matched byte for byte, including the 44 temporary candidate files retained during scoring. The durable archive needs only the final 88 ledgers and their manifest. The paired input, block and survey runs took about 136 and 175 seconds respectively, excluding phased alignment, the diagnostic and table verification.
