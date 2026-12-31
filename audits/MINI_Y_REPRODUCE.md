# Reproducing the mini-Y constellation comparison

[Report](MINI_Y.md) · [Primary design](MINI_Y_DESIGN.md) · [Exploratory support check](MINI_Y_SUPPORT.md)

## Offline verification

The [main summary](mini_y.json) identifies the external directory. Both the local archive and the durable compute archive under `genetic-pattern-atlas/archives` contain the same two files. Retrieve the complete relative directory below from the second copy if needed. From the repository root, set `ARCHIVE` to the archive root, normally `work/archives`.

```sh
set -eu
EVIDENCE="$ARCHIVE/mini-y/34553f9f2629b364a6ea5685066362e7cc782c89da945a60c675413bc49e9c21"
cmp "$EVIDENCE/summary.json" audits/mini_y.json
python3 -BS -m audits.verify_mini_y "$EVIDENCE"
python3 -B -W error -m audits.mini_y --verify "$EVIDENCE"
```

The [standard-library check](verify_mini_y.py) verifies both digests and counts distinct contributors, repeated comparisons and the four-member example from the archived observations. Each observation records a role (1 discovery, 0 evaluation), site index, period index and sorted state indices. Each site index refers to the original catalog partition. Use `build_catalog_partition` with all chromosomes, the verified release, panel roster, marker map and `catalog_with_udg_damage` review policy to resolve sites. Site 2311 is Shum Laka. The grouping in [preparation](mini_y_prepare.py) places its two evaluation family representatives in one component. The Mtwapa representative identified by Study 73 is connected to catalog and reference members. The name of a site or a link does not establish a route between places.

The [numerical recount](mini_y.py) needs NumPy. It verifies the frozen code, counts both censuses, checks the nominations and recomputes the advantages, control tails, site omissions and primary decision. The compressed ledger contains trial scores for the controls. Regenerating their individual assignments and the [support results](mini_y_support.json) requires numerical replay. The original ledger SHA-256 is `2bc7e44f9ebcb068ea9bd57efef00114eb38d7c6e3bcc111f6eb6c2d5150acfe`.

## Numerical replay

Use the study source tree, Linux with fork support, Python 3.13.18, NumPy 2.5.5 and SciPy. Set `REGISTRY`, `DISCOVERY` and `KINSHIP` to absolute paths to Genetic Networks, Genetic Network Discovery and adna-cross-site-kinship respectively. Use the pinned source exports below. This study uses the newer pedigree component helper in Discovery 0.9.0, Genetic Kinship 0.2.6 and Adaptive Kinship 0.5.0. Study 73's classifier (48,824 bytes) and regional table (268,736 bytes) are checked before import. The classifier's old frequency helper uses the current public equivalent in memory. The original 123 identities and regions must reproduce in full.

The [catalog inputs](../OPERATIONS.md#replaying-catalog-studies) and the registered bundle preserve the public sample, allele and map provenance. The 45-panel input has 14,478 roster rows and 1,243,531 marker columns. Checks cover the compressed panel (4,502,760,488 bytes), roster (3,451,523 bytes), marker map (78,342,453 bytes), merge record (1,014 bytes), registry and store. The summary gives the input digests and partition counts. The analysis uses single unambiguous draws at transversions on the GRCh37 map. Heterozygous and missing calls supply no draw. The two-copy model allows alternative assignments at the same interval.

```bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p work
OUT=$(mktemp -d "$PWD/work/mini-y.XXXXXXXX")
mkdir "$OUT/discovery" "$OUT/study"
git -C "$DISCOVERY" archive ffe1594e551a1f5f306ce1114f6decdd2987febe \
    adaptive_kinship genetic_kinship genetic_network | tar -xf - -C "$OUT/discovery"
git -C "$KINSHIP" archive b5aae6d98ca12680de9205e24335572dd330abaf \
    73_regional_lineage_markers | tar -xf - -C "$OUT/study"
export PYTHONPATH="$OUT/discovery"
STUDY="$OUT/study/73_regional_lineage_markers"
python3 -B "$STUDY/verify.py"
python3 -B -W error -m unittest discover -s tests -p test_fragment.py
RELEASE="$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
PANEL=$(nice -n 10 python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
    --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
replay_mini_y() {
    run="$OUT/$1"
    mkdir "$run"
    nice -n 10 python3 -B -W error -m audits.mini_y_prepare \
        --store "$STORE" --release-dir "$RELEASE" --panel-dir "$PANEL" \
        --study "$STUDY" --workers "$2" --out "$run/prepared"
    nice -n 10 python3 -B -W error -m audits.mini_y \
        --inputs "$run/prepared" --out "$run/results" --workers "$2"
    python3 -B -W error -m audits.mini_y --verify "$run/results"
    nice -n 10 python3 -B -W error -m audits.mini_y_support \
        --inputs "$run/prepared" --evidence "$run/results" \
        --workers "$3" --out "$run/support.json"
    cmp "$run/support.json" audits/mini_y_support.json
}
replay_mini_y primary 12 10
replay_mini_y repeat 8 6
diff -qr "$OUT/primary" "$OUT/repeat"
```

The preparation runs took 95.7 and 125.3 seconds, the primary searches 31.5 and 45.4 seconds and the support checks 4.1 and 6.0 seconds. The two runs produced identical prepared arrays, summaries, compressed evidence and supplementary results. The [support program](mini_y_support.py) requires exact recovery of the original full-marker predictions and matched observations before applying the stricter rule.

## Synthetic resolution

The [synthetic tests](../tests/test_fragment.py) recover two planted triples, reverse the advantage on exchanged partners, preserve whole chromosomes and missingness during swaps, and abstain on missing targets. Ten joint examples per planted triple gave perfect recognition, yet 23 of 199 full shuffled searches found no eligible comparison. Counting those controls against the prediction gave an upper tail of 0.12. With 40 examples per triple all controls were measurable and the tail was 0.005. These idealized examples check behavior and attainable resolution. They cannot estimate power on ancient data.
