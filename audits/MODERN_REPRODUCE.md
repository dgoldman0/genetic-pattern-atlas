# Reproducing the modern backward pilot

Read the [original design](MODERN_BACKWARD_DESIGN.md) at `2c9b925` and the [second placement](MODERN_PLACEMENT.md) at `92a0822`. The first program at `35099f9` stopped for lack of eligible chromosomes. The two-placement program at `d244d70` exported the final group's carrier counts a second time in the field for template counts. The correction at `61327fc` restored the chromosome counts. Comparing both runs showed identical windows, allele definitions, groups, validation scores and controls. The [original placement](modern_first.json) and [modern definitions](modern_patterns.json) were frozen together at `3f45f02`, before the [historical comparison](backward_patterns.py) at `d1132e9`.

## Inputs and checks

Use a fresh working directory for output and run the commands from the repository root. Use only the public inputs. Supply absolute directories for the Atlas archive root in `ARCHIVE`, the Genetic Networks repository in `REGISTRY`, the public calibration input directory in `PUBLIC` and the Jewish Genetics checkout in `JEWISH`. The latter can be on a separate system. In that case, extract the two committed tables there and supply their directory as `PRIOR`.

* The [Phase 3 reader](../pattern_atlas/adapters/phase3.py) verifies all 22 autosomes, population assignments and the PRJEB55077 pedigree against the [calibration manifest](../studies/calibration/inputs.tsv). The phased hapROH files provide the genetic map in Morgans. Exact GRCh37 positions and allele pairs establish correspondence with the AADR v66.p1 assay. Only A/C and G/T pairs in either allele order qualify. The definitions store 1 for the first assay allele and 0 for the second.
* Set `PHASE_PYTHON` to the interpreter for modern discovery. The two repeated runs used Python 3.11.18, NumPy 2.4.6 and h5py 3.16.0. Historical scoring used Python 3.13.18, NumPy 2.5.5 and the [pinned toolkit](../OPERATIONS.md#numerical-environment). Use the same environment for each repeat.
* Both historical roles use the existing [catalog and biography inputs](PATTERN_LIVES.md#numerical-replay). The program checks all 2,504 modern identifiers against the 13,152 dated people, including assay suffixes. No identifier overlapped. Exact identifier screening alone cannot exclude all possible relatedness.
* The [historical result](backward_patterns.json) records the catalog, marker grid, source collection, modern definitions and both regional table digests. Window numbers in the files start at zero. Group ranks start at one. Control limits give minimum, median and maximum over evaluable controls. An empty range means no control supplied a score.

## Run both stages

Prepare the two public tables for the regional comparison. The script checks their byte counts and digests before reading them.

```sh
set -eu
mkdir -p work
OUT=$(mktemp -d "$PWD/work/modern.XXXXXXXX")
PRIOR="$OUT/prior"
mkdir "$PRIOR"
git -C "$JEWISH" archive 8f9b19d947c823b72f008344a082aa55c1532f56 \
  modern_placement/04_backward/outputs/seeds.tsv \
  modern_placement/04_backward/outputs/hits.tsv > "$OUT/prior.tar"
tar -xf "$OUT/prior.tar" -C "$PRIOR" --strip-components=3
```

Use one numerical thread. The first placement took 16–18 seconds per run, and the adjacent placement took 16–17 seconds. Historical runs took 24.1 and 22.9 seconds. Each pair produced identical output bytes. Stop on any difference.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
RELEASE="$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
OBS="$ARCHIVE/pattern-lives/c741fd49bbc06e897d87bde45ece96a08e1e58ff03691c0e6dbf7ba759bd4a59/observations.json"
for layout in first adjacent; do
  for repeat in 1 2; do
    nice -n 10 "$PHASE_PYTHON" -B -W error -m audits.modern_patterns \
      --placement "$layout" --manifest studies/calibration/inputs.tsv \
      --public "$PUBLIC" --marker-file "$PANEL/markers.snp" \
      --output "$OUT/$layout.$repeat.json"
  done
  cmp "$OUT/$layout.1.json" "$OUT/$layout.2.json"
done
cmp audits/modern_first.json "$OUT/first.1.json"
cmp audits/modern_patterns.json "$OUT/adjacent.1.json"
for repeat in 1 2; do
  nice -n 10 python3 -B -W error -m audits.backward_patterns \
    --modern "$OUT/adjacent.1.json" --manifest studies/calibration/inputs.tsv \
    --public "$PUBLIC" --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
    --prior "$PRIOR" --observations "$OBS" --output "$OUT/history.$repeat.json"
  cmp audits/backward_patterns.json "$OUT/history.$repeat.json"
done
python3 -B -W error -m unittest discover -s tests -p test_modern_patterns.py
```

## Inspect the one overlapping catalog span

This exploratory inspection followed the primary comparison. The sole intersection under `regional.selected.west_intersections` identifies modern window 0 and the historical local combination `lc:vtx_3940a3d768122f4b`. Use assay columns for the intersection, since the two studies used different genetic maps. Print the assay column, physical position, modern first-allele indicator and estimated probability of the first allele in the catalog template. This checks the fitted profiles and cannot confirm carriage in a particular person.

```sh
nice -n 10 python3 -B - "$STORE" audits/modern_patterns.json <<'PY'
import json, sys
from pathlib import Path
from pattern_atlas import AtlasStore
from pattern_atlas.adapters.phase3 import digest
folder, path = map(Path, sys.argv[1:])
assert digest(folder / "manifest.json") == "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
assert digest(path) == "e365314593a7c16ebb6ec2c1a710c2c8f854a8fe919356d47b9d559ca304c065"
store = AtlasStore.load(folder, load_profiles=True, load_incidences=False)
w = json.loads(path.read_text())["windows"][0]
current = dict(zip(w["cols"], zip(w["positions"], w["first_allele"])))
for part in store.vertices["vtx_3940a3d768122f4b"].metadata["parts"]:
    p = store.profiles[store.vertices[part].profile_digest]
    shared = [(int(c), *current[c], float(x)) for c, x in zip(p["cols"], p["seq"]) if c in current]
    print(part, len(p["cols"]), shared)
PY
```

The first part has 20 markers and shares columns 16511, 16539 and 16545. All three modern values are 1. The fitted probabilities are 1, approximately 2.67 × 10⁻²⁶⁹ and 1. The second part has 15 markers and shares none. The stored [report](MODERN_BACKWARD.md) gives the corresponding positions and interpretation.
