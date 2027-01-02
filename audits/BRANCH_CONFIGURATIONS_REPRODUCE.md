# Reproduce the five-region configuration counts

## Check the aggregate evidence

Run from the Atlas root. The first check uses only the [compact record](branch_configurations.json), the tables and the frozen study inputs in Git. The second also reconstructs these files from four aggregate records under `branch-configurations/` in either Atlas research archive. Supply that archive root as `ARCHIVE`. Each file's byte count and SHA-256 digest appear in the compact record's `archive` field.

```sh
python3 -BS audits/verify_branch_configurations.py
python3 -BS audits/verify_branch_configurations.py --archive "$ARCHIVE/branch-configurations"
```

The [verifier](verify_branch_configurations.py) checks the original marker sets and allele orientation, nomination agreement, hidden neighbors, scored and missing counts, permutation probabilities and both Holm corrections. It decodes the copy labels again, checks recurrence and the number of modern copies projecting back to each original string, and compares the regenerated tables byte for byte. The primary run wrote `nominations.json`, `evaluation.json` and `copies.json`. The descriptive follow-up supplied `pairs.json`. It tested coexistence after inspection of overlapping forms with the same sample dates. It made no new marker nominations.

## Repeat the numerical study

Use the [previous chronology inputs](BRANCH_HISTORIES.md#evidence-and-replay) and [verified catalog, capture panel and runtime](AKBARI_BRANCHES.md#verification-and-replay). Retain the original store manifest `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` and the verified 45-panel bundle. Use the pinned Genetic Network Discovery source at `c8ce6a219d297095e39413d5c6535008dccb0912`. Set `GENO` and `IND` to the original public version 4.0 TGENO matrix and individual file that accompany `MAP`. The [source inventory](https://github.com/dgoldman0/adna-cross-site-kinship/blob/9e0a2e854baa138a42095259e7b50ec96aa81638/akbari_1240k/outputs/inputs.tsv) identifies the accessions, sizes and digests. The runner checks both the assay roster and all 222 shared regional markers against the packed calls.

Set `PUBLIC` and `PHASE_PYTHON` as in the [phased survey](MINI_Y_SURVEY_REPRODUCE.md). The alignment uses Python 3.11.18, NumPy 2.4.6 and h5py 3.16.0. The numerical run uses Python 3.13.18, NumPy 2.5.5 and SciPy 1.18.1. Use an empty working directory for `WORK`. Keep the temporary donor matrices there. Only the aggregate files belong in the study archive.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=".:$DISCOVERY"
RELEASE="$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
    --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
SURVEY="$ARCHIVE/mini-y-survey/cd1452c8d8ee4a642397ec66f9266dadbddac9768e7181c57f5142b6c1e65e3f/manifest.json"
PEOPLE="$ARCHIVE/mini-y-diploid/ce98b23347eddff61595aebd1727c27612c1b2ea314ebb7d739cb04657f52dd2/manifest.json"
nice -n 15 "$PHASE_PYTHON" -B -W error -m audits.configuration_phase \
    --public "$PUBLIC" --native-map "$MAP" --out "$WORK/phase"
nice -n 15 python3 -B -W error -m audits.branch_configurations \
    --store "$STORE" --release-dir "$RELEASE" --panel-dir "$PANEL" \
    --source "$SOURCE" --native-map "$MAP" --native-geno "$GENO" --native-ind "$IND" \
    --capture-panel "$CAPTURE" --partition "$ARCHIVE/akbari-branches/partition.tsv" \
    --phase-dir "$PHASE" --added-phase "$WORK/phase" --survey "$SURVEY" \
    --annotation "$ANNOTATION" --diploid-dir "$DIPLOID" --diploid-manifest "$PEOPLE" \
    --out "$WORK/results" --workers 5
nice -n 15 python3 -B -W error -m audits.configuration_pairs \
    --archive "$WORK/results" --survey "$SURVEY" --phase-dir "$PHASE" \
    --diploid-dir "$DIPLOID" --diploid-manifest "$PEOPLE" --out "$WORK/results/pairs.json"
python3 -BS audits/verify_branch_configurations.py --archive "$WORK/results"
```

The [design](BRANCH_CONFIGURATIONS_DESIGN.md) was fixed at `2b281ec`. The five-worker study at `c3f33d9` took 66 seconds, including serial comparisons of chromosomes 7 and 16 at all three stages. The paired check at `275ab79` took less than a second. A three-worker replay at `3ca7265` with the shared research reader reproduced all four files byte for byte. The [results](BRANCH_CONFIGURATIONS.md) distinguish the association tests from the donor model comparison that also passed on shuffled data.
