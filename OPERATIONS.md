# Operations, Release Storage, and Verification

This document covers compute execution discipline, deterministic build verification, off-repository archive storage, and numerical replay of the 16 frozen validation studies.

## Numerical environment

The seven read-only commands need only the core package. For new builds use Discovery revision `c8ce6a219d297095e39413d5c6535008dccb0912`. It supplies Genetic Network Discovery 0.10.0, Genetic Kinship 0.2.7 and Adaptive Kinship 0.6.0. The compute extra pins those packages and pulls in NumPy and SciPy. Historical studies retain their own software pins.

Set `DISCOVERY` to a local copy of the Discovery repository containing that revision. From the atlas root, in a fresh Python environment, export the source to an empty working directory and install the three projects together.

```sh
mkdir -p work
TOOLKIT=$(mktemp -d "$PWD/work/toolkit.XXXXXXXX")
git -C "$DISCOVERY" archive c8ce6a219d297095e39413d5c6535008dccb0912 | tar -xf - -C "$TOOLKIT"
python3 -m pip install "$TOOLKIT" "$TOOLKIT/genetic_kinship" "$TOOLKIT/adaptive_kinship" '.[compute]'
python3 -m pip check
```

To install from wheels, set `WHEELS` to the directory containing the four project wheels. Supply NumPy 2.5.5 and SciPy 1.18.1 for the archived tests on CPython 3.13.18. With all six wheels in the same directory, run the following from outside the source trees in a fresh environment. The earlier `0.1.1rc1` candidate wheel (`b6628b1`) predates the refit loader and builder interfaces; use `0.1.1rc2` (or source revision `73a09d0` and later) for the current catalog.

```sh
python3 -m pip install --no-index --find-links "$WHEELS" \
  'genetic-pattern-atlas[compute]==0.1.1rc2' numpy==2.5.5 scipy==1.18.1
python3 -m pip check
```

For the December test suite, Atlas `b90b90377d4677712d65879408fa621631518c24` and Discovery `ffe1594e551a1f5f306ce1114f6decdd2987febe` work together on that runtime. The older Discovery 0.9.0 wheel lacks the component and regression functions used by those tests. Python 3.11.18 also sums some archived prediction losses differently, even with third-party packages disabled. Keep the original totals for exact comparisons.

The source tree also works on `PYTHONPATH` in an existing numerical environment. Use a fresh Adaptive Kinship background checkpoint with this revision. The toolkit's implementation digest changed. The atlas uses Genetic Kinship's integrated reference model for every build.

## Compute execution discipline

Run multi-chromosome builds on a compute host with sufficient RAM and local NVMe scratch space, supplying all input and output paths explicitly as arguments. Never hardcode hostnames or local paths in scripts or documentation.

- **Pin numerical threads and scheduling priority** so repeated runs stay deterministic and share host resources fairly:
  ```sh
  export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
  nice -n 10 python3 -B -m pattern_atlas.builders.run_build ...
  ```
- **Keep large inputs read-only.** Treat `genetic-networks` releases, `genetic-network-discovery` checkouts, and packed AADR genotype bundles (`panel.npz`) as immutable read-only inputs verified by SHA-256 digest before use.
- **Isolate output directories.** Write each build into a fresh, gitignored directory under `work/` (or an external compute cache) and never overwrite an existing store directory (`AtlasStore.save` enforces `exist_ok=False`).
- **Verify byte-for-byte determinism before sealing a release.** Run the same build twice into separate output directories (`primary/` and `repeat/`) and verify every store artifact matches identically:
  ```sh
  diff -qr "$PRIMARY/store" "$REPEAT/store"
  pattern-atlas verify "$PRIMARY/store"
  ```

### Timing the shared Atlas calculations

The [branch census and scan](audits/AUTOSOMAL_BRANCHES_DESIGN.md) use the [verified catalog inputs](#replaying-catalog-studies). The comparison below measures the shared calculations introduced in `269b01d` against Atlas revision `a762865`, using Python 3.13.18, NumPy 2.5.5 and an AMD Ryzen AI Max+ 395. Both versions ran concurrently with one worker each and one numerical thread per worker. Other jobs shared the host. Each pair of reports matched byte for byte. The timings cover one paired run per check. They do not establish the runtime of a full 22-chromosome search.

| Check in `audits.autosomal_branches_scan` | Baseline | Shared calculations | Reduction in elapsed time |
| --- | ---: | ---: | ---: |
| Chromosome 22 pilot (`--chroms 22`) | 178.29 s | 172.41 s | 3.3% |
| Cross-chromosome comparison (`--scale3-only`) | 135.92 s | 90.07 s | 33.7% |

To repeat a pair, use the same catalog, panel and release for both source trees. Set `STORE`, `PANEL` and `RELEASE` to the verified directories and `OUT` to a fresh JSON file for each run. For the second check replace `--chroms 22` with `--scale3-only`. Compare the JSON files with `cmp` and use the elapsed seconds printed by each command. The time per worker excludes the preparation shared by workers.

```sh
nice -n 10 python3 -B -m audits.autosomal_branches_scan \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --biographies-json audits/biographies.json --hierarchical-json audits/hierarchical.json \
  --workers 1 --chroms 22 --out "$OUT"
```

The 22-chromosome schedule divides the local work into 69 pieces. The baseline projects ancestry once per piece and repeats 11 projections in each of three periods at the end. Sharing the scores and coverage takes 24.3 MiB for 13,152 people and reduces 102 single-chromosome projections to 22. The separate model that excludes all tested chromosomes together still requires its own fit and projection. A comparison of preparation alone across all 69 pieces found identical covariates, marker frequencies, interval assignments and required draws. Selecting columns before unpacking reduced the total from 562,932 to 311,485 columns across workers, counting repeats.

The shared two-copy fitter reuses observation masks across iterations. In four alternating runs on one CPU thread, the median time for 126 synthetic fits fell from 324 to 281 milliseconds. The branch search already reused masks. Its median time for 252 synthetic searches fell from 2.71 to 2.59 seconds with identical results, including 68 nominations.

The synthetic comparison used `simulate_synthetic_interval` with seeds 755400 through 755483. It cycled through all seven scenarios, changing the marker count after each cycle through 15, 24, 27 and 36 markers. Each branch had frequency 0.15 and the background minor allele frequency was 0.02. For zero-based interval index `i`, the three rotations of discovery fold `i % 5` each retained 10 to 24 visible markers for 310 people. The fitter comparison used every other rotation in the resulting sequence, starting with the first.

### Accelerator measurements

The CPU remains the default for the visible-marker screen. A Radeon 8060S test timed the three matrix products used to count observed and minor calls on synthetic 310-person by 24-marker intervals. Both devices received the same single-precision binary masks and returned identical counts. The GPU times include both transfers. The medians below cover nine rounds per batch size, with eight repetitions per round.

| Intervals per batch | One CPU thread | GPU |
| ---: | ---: | ---: |
| 1 | 12.52 µs | 80.74 µs |
| 16 | 154.52 µs | 195.37 µs |
| 128 | 1,259.23 µs | 450.46 µs |
| 512 | 4,055.37 µs | 1,681.43 µs |

The scan currently screens one interval at a time using double precision. The batch measurement excludes gathering intervals, constructing masks, fitting and scoring. A separate double-precision test with 820 rows and 2,048 columns produced differences up to 2.39 × 10⁻¹² between CPU and GPU products. Any change to that path needs a check of downstream rankings and decisions. There is no Atlas timing for the neural processing unit.

## Release and archive layout

Large row-level stores, `profiles.npz` arrays, and compressed study trial tables stay outside Git history. Git tracks code, schemas, documentation, manifests, input pins, and compact summary tables.

- **Local validated cache:** Keep verified store bundles and study archives under gitignored `work/archives/<release-or-study-id>/` alongside durable off-repo archival storage.
- **Self-verifying release bundles:** Every production store directory contains `manifest.json` pinning exact byte sizes, row counts, and SHA-256 digests for `person_registry.jsonl.gz`, `evidence_blocks.jsonl.gz`, `pattern_vertices.jsonl.gz`, `person_pattern_incidences.jsonl.gz`, `pattern_edges.jsonl.gz`, and any `profiles.npz` and `projections.zip` archives.
- **Check before retiring working files:** Always run `pattern-atlas verify` (for stores) or the study's `audit.py` (for historical archives) on the archived copy before deleting temporary compute directories.

### Local pattern catalog

Use `work/archives/atlas-catalog/store` for the [current catalog](audits/akbari_catalog.json). The directory `atlas-catalog` is a relative link to `by-manifest/<sha256>` under the archive root. The compute archive uses the same layout under `genetic-pattern-atlas/archives/`. The digest identifies a snapshot even when the working link moves. Pin the digest and source commit when recording a study.

#### Reproduce the current catalog

The 46-panel catalog covers 19,987 ancient genomes (`13,725` `catalog`, `3,422` `reference`, `2,840` `fit`), combining the `13,153` site-dated genomes from the 45-panel release with `6,834` strictly unrelated Akbari captures. Its eight store files total 900,999,340 bytes. The SHA-256 of `store/manifest.json` is `74c8c74594177f413afd70e47ac53ba3e5755202ae3fe35fd608e9556ca2ea84`. With `population.json` and `seal.json`, the snapshot totals 901,035,571 bytes. Verify the [three outer digests](audits/akbari_catalog.json) and the seven entries in the store manifest. All four local-pattern categories (`9,897` `rare_pair`, `1,819` `template_pair`, `79` `mixed_pair`, and `9` three-part `local_combination` vertices) clear the `5%` shuffled-control screen (`review: []`, with `0` shuffled `rare_pair` and `0` shuffled triples).

When `akbari` profiles are present, the builder reads checksum-verified `context/akbari/people.tsv` and `context/akbari/shared.tsv` from the release, excludes all `unrelated_set == 0` Akbari relatives (`1,118` captures) before partitioning, and merges all `1,456` recorded `shared.tsv` close-kin pairs into atomic family units so no related pair can cross roles or enter `catalog` twice. Because the Akbari captures carry broad regional labels rather than burial-site names, site-less Akbari units receive unique `component:<id>` grouping keys distributed evenly across the two replication halves while all burial-site units stay atomic. Every local pattern records `metadata.support.replication_provenance` (`burial_site_replicated`, `component_assisted`, or `component_only`) alongside its site-dated half counts so callers can filter for site-dated replication without rebuilding.

Use Genetic Networks `c09704b954793307e78cfbc6e8ccda822700a024` and the [numerical environment](#numerical-environment) above. The merged graph has SHA-256 `c38845632b6e1512d5f2c9354e95ae052fae34410be8ad1d6563acba1987e51e`. Set `REGISTRY` to the Genetic Networks checkout. Choose fresh directories for the fitted profiles (`PARENT`) and the complete catalog (`OUT`). Both stages use the 46-panel Akbari-inclusive bundle (`5f8bfa54...`) and the same screened families.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
COLLECTION=d20b8508e4cd7c275687addc163d3ffb5c54dc7c85ce0468b5ac94862fc35039
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 5f8bfa548075b5e17a92cc4aafa375a34389f81cca8d86093fbe05bff6039e3f)
nice -n 15 python3 -B -W error -m pattern_atlas.builders.run_build \
  --release-dir "$RELEASE" --expected-collection "$COLLECTION" --panel-dir "$PANEL" \
  --mode catalog --review-policy catalog_with_udg_damage --chroms 1-22 \
  --source-panel merged_46panel_akbari --name atlas-catalog --out-dir "$PARENT"
nice -n 15 python3 -B -W error -m pattern_atlas.builders.populate \
  --mode catalog --release-dir "$RELEASE" --expected-collection "$COLLECTION" \
  --panel-dir "$PANEL" --parent "$PARENT/store" --out-dir "$OUT" --workers 6
nice -n 15 python3 -BS -m pattern_atlas.cli verify "$OUT/store" --json
nice -n 15 python3 -B -W error -m audits.population \
  --parent "$PARENT/store" --catalog "$OUT" > "$OUT.audit.json"
cmp audits/akbari_catalog.json "$OUT.audit.json"
```

The parent manifest has SHA-256 `513ddb9fc7a42b6db0bf18c5d671adce89c48edf222a55f6c95edeab900c52d3`. When `--workers > 1`, `builders.populate` re-scores chromosome 22 serially in-process against the loaded arrays and asserts byte-identical canonical JSON and binary outputs before assembling the store. Archive the parent and catalog separately under `by-manifest/`, each by its own manifest digest, while preserving earlier snapshots (`fd031e7b...`, `91f503e7...`) intact for historical replays.

For numerical work on this catalog, import `AKBARI_COLLECTION` from `pattern_atlas.builders.inputs` and pass `collection=AKBARI_COLLECTION` to `pattern_atlas.research.inputs.load_catalog`. The default selects the original study inputs. For a person with a reviewed burial range, read `Member.reviewed_burial`. Accessing `mean_ce` raises an error because the review supplies bounds only.

#### 45-panel refit catalog

The preceding 45-panel refit covers 13,153 people (`8,272` `catalog`, `2,069` `reference`, `2,812` `fit`). Its eight store files total 676,126,392 bytes, and `store/manifest.json` has SHA-256 `fd031e7bc1c416fba612071a060f975095002a2dfe4db0067aabb4101e44d60f` (parent manifest `49cb8adf07ded3829083b4cec941d9f2fc775d8873289ade61a6634e84edd115`). With `population.json` and `seal.json`, the snapshot totals 676,157,145 bytes; verify the [three outer digests](audits/refit.json) and the seven entries in the store manifest. All eight three-part `local_combination` vertices in this fit carry `"status": "review"` because the single shuffled control selected one triple (`1/8 = 12.5%`, exceeding the `5%` review threshold; one shuffle cannot estimate a false discovery rate). The archived `population.json` inside the snapshot records the build-time `"0.1.1rc1"` source label from commit `73a09d0`; package `0.1.1rc2` distributes those refit interfaces explicitly.

Use Genetic Networks `e94e82bdb5f268b61c661db5cef2d8f4b3ff31a5` (merged graph `66c2e6fa6791ca7244814783ac76ebdd4cca0c81e6a85e9c5dface320fafef7e`) and the Tàrrega-inclusive bundle (`8baa81f0...`), passing `REFIT_COLLECTION` (`5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2`) to `load_catalog` or `builders.run_build` / `builders.populate` (`--source-panel merged_45panel_tarrega`), then compare `audits.population` output against `audits/refit.json`. The [original catalog and linked studies](#original-catalog-and-linked-studies) retain their own inputs, including the family benchmark.

#### Original catalog and linked studies

For the [original population study](audits/POPULATION.md), the mini-Y survey and the history graphs, set `ARCHIVE` to the archive root. In older commands that use the working link, substitute the following store and use the [corresponding release and panel](#reproduce-the-local-graph-and-family-check).

```sh
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
```

The SHA-256 of `store/manifest.json` is `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`. The eight store files total 675,527,724 bytes. The full snapshot includes `population.json`, `seal.json` and the three files in `benchmark/`, for a total of 675,712,837 bytes. When restoring the snapshot, verify all [six outer digests](audits/population.json) and the seven file entries in the manifest.

The catalog uses the Tàrrega-inclusive bundle and the `catalog_with_udg_damage` review policy. Older commands using `catalog_v2` select the same review classes. The family benchmark uses its own original bundle. The builder checks the marker, panel, roster, merge and parent digests, then reconstructs each roster and split. All workers use the same read-only inputs.

The [marker recovery procedure](audits/POPULATION_INPUTS.md) in `builders.populate` reconstructs the grids in the historical inputs. Standard numerical loads check each grid against its evidence block. Fresh fits include the grid in the profile key.

The [modern backward pilot](audits/MODERN_REPRODUCE.md) uses the same assay grid and adds public Phase 3 inputs for modern discovery. Verify the two modern placement files before loading historical genotypes. The three frozen modern groups and their candidate expansions retain their own marker definitions in the companion history graph. The catalog stays unchanged.

The [mini-Y survey replay](audits/MINI_Y_SURVEY_REPRODUCE.md) specifies its own Discovery revision, the supplemental tables and the archive of masked predictions and overlapping local trees. The `cores` command checks the supplement against this catalog.

#### Reproduce the local graph and family check

For a byte comparison with the archived reports, use Atlas `9b93941c295798e10fd91605eccc40fdbedc81c2` and [Discovery `cf2993e`](https://github.com/dgoldman0/genetic-network-discovery/tree/cf2993e9baef8b4f8733fd94149068c3627b5eda) on a Linux compute host. That checkout pins Discovery 0.8.5, Genetic Kinship 0.2.5 and Adaptive Kinship 0.4.1. The verified builds used Python 3.13.18 and NumPy 2.5.5. New builds record their own software versions. Set `REGISTRY` to the Genetic Networks checkout and `ARCHIVE` to a directory containing the original `atlas-catalog-v2/store` and `atlas-autosomes-v1/store`. Both remain read-only. Set `OUT` to a fresh output directory. The builder requires a new directory for each run.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
BENCH_PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id c8691e68fa17d422c22fa9d8fb837d7513ba1277d013c2606e8c0263f2624d76)
nice -n 15 python3 -B -W error -m pattern_atlas.builders.populate \
  --mode catalog --release-dir "$RELEASE" --panel-dir "$PANEL" \
  --parent "$ARCHIVE/atlas-catalog-v2/store" --out-dir "$OUT" --workers 4
nice -n 15 python3 -B -W error -m pattern_atlas.builders.populate \
  --mode benchmark --release-dir "$RELEASE" --panel-dir "$BENCH_PANEL" \
  --parent "$ARCHIVE/atlas-autosomes-v1/store" --out-dir "$OUT/benchmark" --workers 3
nice -n 15 python3 -BS -m pattern_atlas.cli verify "$OUT/store" --json
nice -n 15 python3 -B -W error -m audits.population \
  --parent "$ARCHIVE/atlas-catalog-v2/store" --catalog "$OUT" \
  --benchmark "$OUT/benchmark" > "$OUT.audit.json"
cmp audits/population.json "$OUT.audit.json"
```

Repeat in a second fresh directory with three catalog workers and two benchmark workers. Compare the complete output directories with `diff -qr`. The audit compares the original graph and profiles, recounts support from the compact observations and verifies the held-out nominations and outcomes. Each build records per-chromosome coverage, exclusions, software versions, input digests and selection digests.

After verification, archive the complete output under `$ARCHIVE/by-manifest/<sha256>`, using the full digest of `$OUT/store/manifest.json`. If the directory already exists, compare its contents with the output and reuse it only on an exact match. To make a verified snapshot current, point the relative link `$ARCHIVE/atlas-catalog` at that directory. Keep every snapshot used by an existing study available at its recorded path.

#### Replaying catalog studies

Build the [companion history graph](HISTORY.md#build-and-query) from the verified catalog and the three pinned reports. Keep each graph under `$ARCHIVE/history/<graph_sha256>/`. Compare its manifest byte for byte with [the expected manifest](audits/history_manifest.json). The graph contains the dated observations and hypotheses used in subsequent comparisons.

The [comparison of pattern associations across time](audits/CONCORDANCE.md#verification-and-reproduction) uses that graph, the Tàrrega-inclusive panel and the catalog. Its compact summary identifies the external quartet ledger. The standard-library verifier recounts comparisons and resolves their pattern references. The numerical replay also verifies the site scores and controls.

The [simulation of pattern persistence](audits/CONCORDANCE_STRESS.md#verification-and-reproduction) uses the same verified catalog and panel. It generates synthetic observations and validates proposed networks in memory. Archive its calibration and evaluation folders together under `concordance-stress/<evaluation summary SHA-256>/`. The [recount](audits/verify_concordance_stress.py) reads the compressed simulation records without loading genomes.

The [overlap experiment and follow-up](audits/OVERLAP.md#verification-and-reproduction) share that sampling frame. The two evaluations use independent draws and a common calibration. Keep the three directories together under `overlap/<separation summary SHA-256>/`. The [overlap verifier](audits/verify_overlap.py) checks each evaluation against the original calibration digest.

The [28 pattern biographies](audits/PATTERN_LIVES.md#verification-and-reproduction) use the history graph and the overlap calibration. Keep the observations, compressed network ledger, compressed pair counts and summary together under `pattern-lives/<summary SHA-256>/`. The [recount](audits/verify_pattern_lives.py) compares both summaries and the data embedded in the [offline viewer](audits/pattern_lives.html) without loading genomes.

The [cumulative history graph](HISTORY.md#query-the-cumulative-biographies) incorporates these observations in a separate digest directory under `history/`. Use the [candidate history manifest](audits/candidate_history_manifest.json) for current queries. The [prediction study manifest](audits/prediction_history_manifest.json) identifies the graph before the new subgroup and modern definitions. The [biography manifest](audits/biography_history_manifest.json) identifies the input required to [reproduce the prediction study](audits/INTERNAL_PATTERNS.md#verification-and-reproduction). The original [three-study manifest](audits/history_manifest.json) remains the input to the census and earlier studies.

Use the catalog manifest and the verified `PANEL` and `RELEASE` above. The reports for [recognition](audits/RECOGNITION.md#verification-and-reproduction), [biographies](audits/BIOGRAPHIES.md#verification-and-reproduction), [evolution](audits/EVOLUTION.md#verification-and-reproduction), [hierarchy](audits/HIERARCHICAL.md#verification-and-reproduction), and [autosomal branches](audits/AUTOSOMAL_BRANCHES.md#verification-and-reproduction) give the commands and expected files. Run each study in fresh output paths and compare its JSON output byte for byte with the archived report.

Hierarchy starts with 16 previously selected candidates in [hierarchical_seeds.json](audits/hierarchical_seeds.json). Two enter both pattern pools, giving 18 placements. These candidates retain their original selection history. The runner checks the digest of the ordered definitions before loading the catalog and rejects missing or ineligible patterns. It can run without the evolution report. Pass `--evo-json audits/evolution.json` to check the source digest as well. The [provenance test](tests/test_research.py) compares the pattern lists with the original selections and their placements with the completed hierarchy.

The [evolution simulations](audits/EVOLUTION_BENCHMARK.md#verification-and-reproduction) evaluated successive classifiers. The original benchmark searched five sets of thresholds. The next searched nine and added tests for changes in correlation across periods. The command options select experiments using the classifier in the running code. For a historical replay, use the source revision that produced the report. For a regression check, compare the same command, data and numerical environment before and after the software change.

| Archived report in `audits/` | Source commit | Mode for `audits.evolution_benchmark` |
| --- | --- | --- |
| `evolution_benchmark.json` | `79d7120` | Default |
| `evolution_benchmark_patch.json` | `d54ee53` | `--patch-eval` |
| `evolution_calibration.json` | `51beb05` | `--calibrate-evidence` |

To replay the original classifier without changing the checkout, export that revision from the repository root.

```sh
set -eu
mkdir -p work
SOURCE=$(mktemp -d "$PWD/work/evolution.XXXXXXXX")
git archive 79d7120 pattern_atlas audits | tar -xf - -C "$SOURCE"
```

On the compute host, set `SOURCE` to the exported directory and `ARCHIVE` to the archive root. Use the [archived catalog environment](#reproduce-the-local-graph-and-family-check) with absolute paths for all inputs. Compare the output with the report in the same export.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
cd "$SOURCE"
nice -n 15 python3 -B -W error -m audits.evolution_benchmark \
  --store "$STORE" --release-dir "$RELEASE" --panel-dir "$PANEL" \
  --out original.json --workers 12
cmp audits/evolution_benchmark.json original.json
```

#### Optional check of earlier window selection

For the [coordinate check](audits/window_coverage.json), use the same `PANEL`, `ARCHIVE` and `OUT`. Set `STUDIES` to the public `medieval_jewish_diaspora` directory in the Jewish Genetics repository. The command checks both region tables and reads only marker positions, window definitions and saved profile column indices. It counts overlaps using the first template in each window in file order.

```sh
python3 -B -W error -m audits.window_coverage \
  --parent "$ARCHIVE/atlas-catalog-v2/store" --catalog "$OUT/store" \
  --markers "$PANEL/markers.snp" \
  --pockets "$STUDIES/10_afro_med_ancient_origins/outputs/exp1_pockets_founder_archaic.tsv" \
  --windows "$STUDIES/11_east_eurasian_affinities/outputs/windows.tsv" > "$OUT.windows.json"
cmp audits/window_coverage.json "$OUT.windows.json"
```

### Replaying archived builds

The numbered paths below identify inputs cited by completed analyses. For a byte replay, use the original source revision and its recorded software environment.

The diaspora benchmarks used the snapshot at `work/archives/atlas-catalog-v3/` and its compute copy at `genetic-pattern-atlas/catalog-v3/primary/`. Its store manifest has SHA-256 `7cec8bea271176793488efa9dfb39d8e43d7aad95f869697644735a158b71b3c`. Commit `a5f86e8` records the original audit, package label `0.2.0` and replay instructions. The [original catalog](#original-catalog-and-linked-studies) preserves all seven store payloads, both nomination records and the evaluation ledger byte for byte.

### Verified autosomal store (`atlas-autosomes-v1`)

The full 22-autosome `schema: 1` build (`--chroms 1-22 --include-evaluation`, pinned against `genetic-networks` collection `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` and the Study 71 `merged_45panel` bundle) is cached outside Git at `work/archives/atlas-autosomes-v1/` (`63,107,213` bytes across the 7 store files) and matched a concurrent repeat build byte for byte.

- **Store census:** `18,629` evidence blocks, `15,063` pattern vertices (`2,716` `ibd_clade:core_segment` across `2,152` cores; `12,347` `short_ld:local_haplotype` across `3,389` windows), `10,821` person incidences (`10,817` supported), `44,009` edges (`43,190` cross-scale), and `14,449` allele profiles.
- **Manifest pin (`store/manifest.json`):** `1,783` bytes, SHA-256 `caed6da65274db685350b4c4fc249fb5df8c9a285abb53b2c208adc7d3434aa1`.
- **Evaluation ledger** (`eval_cores.tsv`) has 230 rows with SHA-256 `786cd5522b9666af204e85eae24e3cf7c4b00dd493e8ac9ab6e27009b2e317cf`.
- The original `build_report.json` records the component counts and calibration weights. Its SHA-256 is `0d7dd060249ca971ff4108f8a1204324c2b159d171f8960b8b61f7fa3e1b9825`, including the original timings.

### Verified descriptive catalog (`atlas-catalog-v1`)

The separate 22-autosome descriptive catalog (`--mode catalog --review-policy catalog --chroms 1-22`) was built at commit `d948a4e` against `genetic-networks` collection `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`, Discovery `cf2993e`, and the Study 71 `merged_45panel` bundle. It is cached outside Git at `work/archives/atlas-catalog-v1/` (`281,262,671` bytes across the 7 store files) and matched a concurrent repeat build byte for byte.

- **Store census:** `23,644` evidence blocks, `28,199` pattern vertices, `43,550` person incidences (`43,534` supported across `2,669` individuals and `42 / 45` networks), `252,429` edges (`249,958` cross-scale), and `27,164` allele profiles.
- **Pattern breakdown:** `14,311` `ibd_clade:core_segment` vertices span `12,613` cores (`6,504` `multi_ge3`, `6,109` measured `pair_2`, `1,118` multi-copy, and `4,872` matching `--strict-standard`); `13,888` `short_ld:local_haplotype` vertices span `3,677` windows fit on `8,106` non-IBD genomes.
- **Map and projection coverage:** `9,831` `grch37_1240k_std`, `2,323` `grch37_pacific_offset`, `293` `grch37_armenia_offset`, `145` `grch37_jewish_imputed` (`63` from `jewish-exploratory`), and `21` `grch37_mediterranean_legacy` cores, with `0` dropped physical-`bp` projections.
- **Manifest pin (`store/manifest.json`):** `2,051` bytes, SHA-256 `006471138d345298aa66dd66017410b30bb26d9c62dd786606aea6766c5a0c77`.
- **Profiles archive (`store/profiles.npz`):** SHA-256 `97e54ddd0fa82593e8927d9d8ee7572041ba3fa6404d858e419f73223e0d4236`.
- **Build report (`build_report.json`):** SHA-256 `9866c4825c8bc2e57334452648cd6e104eca37d4cfb844214a4576fac7d3fc5a`. Two concurrent single-threaded builds finished in `11m 51s` and `11m 50s` with `6.45 GiB` peak memory each and produced byte-identical store files.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
nice -n 15 python3 -B -W error -m pattern_atlas.builders.run_build \
  --release-dir "$RELEASE" --expected-collection "$COLLECTION" --panel-dir "$PANEL" \
  --mode catalog --review-policy catalog --chroms 1-22 \
  --name atlas-catalog-v1 --out-dir "$OUT"
pattern-atlas verify "$OUT/store"
diff -qr work/archives/atlas-catalog-v1/store "$OUT/store"
```

### Verified descriptive catalog (`atlas-catalog-v2`)

The expanded 22-autosome descriptive catalog from commit `5232b65` (`--mode catalog --review-policy catalog_v2 --chroms 1-22 --source-panel merged_45panel_tarrega`) builds against `genetic-networks` collection `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` using the complete `14,478`-row Tàrrega-inclusive bundle (`--bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`, covering `14,475 / 14,475` canonical profiles) and the `catalog_v2` review policy, which adds the `damage_recorded` tier exclusively for primary profiles whose checksummed `context/merged/lineages.jsonl` flags record only passing UDG terminal damage (`damage.ds.half` / `damage.ss.USER >= 0.01`, excluding contamination warnings, untreated `minus` damage warnings, and identity holds). It is cached outside Git at `work/archives/atlas-catalog-v2/` (`288,908,380` bytes across the 7 store files) and matched a concurrent repeat build byte for byte.

- **Store census:** `24,005` evidence blocks, `28,567` pattern vertices, `44,955` person incidences (`44,938` supported across `13,173` eligible / `2,810` fit individuals), `257,621` edges (`255,082` cross-scale), and `27,515` allele profiles.
- **Pattern breakdown:** `14,766` `ibd_clade:core_segment` vertices span `13,025` cores (`6,717` `multi_ge3`, `6,308` measured `pair_2`, `1,142` multi-copy, `506` with `max_review_tier=damage_recorded`, and `4,818` matching `--strict-standard`); `13,801` `short_ld:local_haplotype` vertices span `3,660` windows fit on `8,273` non-IBD genomes.
- **Map and Jewish coverage:** `10,111` `grch37_1240k_std`, `2,323` `grch37_pacific_offset`, `293` `grch37_armenia_offset`, `277` `grch37_jewish_imputed` (`130` from `jewish-exploratory`, `51` `multi_ge3` cores, all `7` registered Tàrrega and `7` UDG-repaired Erfurt profiles admitted while contamination-flagged `I14852.AG.TW` remains excluded), and `21` `grch37_mediterranean_legacy` cores, with `0` dropped physical-`bp` projections.
- **Manifest pin (`store/manifest.json`):** `2,072` bytes, SHA-256 `5763ba50159e509afbb05b06bdb8907b73e14f7e8d13509e118ccf2d7992292c`.
- **Profiles archive (`store/profiles.npz`):** `262,788,195` bytes, SHA-256 `75dab57d078edeb3b83a273a0e59df33fad9ccc03d1701d816b8cd2eeb461784`.
- **Build report (`build_report.json`):** `3,262` bytes, SHA-256 `baae9c5486817ad22a54c0dda569706d76faf84e2e66ada1812025fd877ac4cf`. Two concurrent single-threaded builds finished in `12m 03s` and `12m 05s` with `6.49 GiB` peak memory each and produced byte-identical store files.

```sh
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
  --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
nice -n 15 python3 -B -W error -m pattern_atlas.builders.run_build \
  --release-dir "$RELEASE" --expected-collection "$COLLECTION" --panel-dir "$PANEL" \
  --mode catalog --review-policy catalog_v2 --chroms 1-22 \
  --source-panel merged_45panel_tarrega --name atlas-catalog-v2 --out-dir "$OUT"
pattern-atlas verify "$OUT/store"
diff -qr work/archives/atlas-catalog-v2/store "$OUT/store"
```

### Reproduce the autosomal benchmark

Set `REGISTRY` to the Genetic Networks checkout and `OUT` to a fresh directory. Genetic Networks maintains the [four-file genotype bundle](https://github.com/dgoldman0/genetic-networks/blob/main/GENOTYPES.md) separately from the portable registry. Its verifier selects the bundle by collection digest and checks the release and bundle files against their pins. To check an external copy, add `--bundle DIR` to the verifier command.

The registered files reproduce Study 71's original merge. The second check below compares the three builder inputs against the [historical ledger](studies/multilocus/inputs.tsv). The builder checks the collection digest, marker digest, row order and matrix shape.

```sh
set -eu
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE")
python3 -B - "$PANEL" <<'PY'
from pathlib import Path
import sys
from pattern_atlas.adapters.discovery import file_sha256, read_tsv

pins = {Path(r["file"]).name: r for r in read_tsv(Path("studies/multilocus/inputs.tsv"))
        if r["file"].startswith("merged_45panel/")}
for name in ("panel.tsv", "markers.snp", "panel.npz"):
    path, pin = Path(sys.argv[1]) / name, pins[name]
    if path.stat().st_size != int(pin["bytes"]) or file_sha256(path) != pin["sha256"]:
        raise SystemExit(f"Wrong input {name}")
PY
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
nice -n 15 python3 -B -W error -m pattern_atlas.builders.run_build \
  --release-dir "$RELEASE" --expected-collection "$COLLECTION" --panel-dir "$PANEL" \
  --chroms 1-22 --name atlas-autosomes-v1 --include-evaluation --out-dir "$OUT"
ARCHIVE=work/archives/atlas-autosomes-v1
pattern-atlas verify "$OUT/store"
diff -qr "$ARCHIVE/store" "$OUT/store"
cmp "$ARCHIVE/eval_cores.tsv" "$OUT/eval_cores.tsv"
```

The original builder was at `63cc847e0d8e1d7e7b48735a7e6ebd51347e9fa0`. Two single-threaded replays during extraction, including one with the final toolkit and atlas modules, reproduced all seven archived files and the evaluation ledger byte for byte with Python 3.11.18 and NumPy 2.4.6. The JSON reports agreed after excluding `timings_sec`. The two builds took 12 minutes 27 seconds and 12 minutes 22 seconds with peak memory below 8 GiB each. These checks establish numerical continuity for these inputs and environment.

For the [input and outcome audit](audits/AUTOSOMES.md) only the roster, registry, archived store and evaluation ledger are needed. The script checks the pinned inputs, reconstructs the original allocation, counts alternate interval sets and summarizes existing scores. It does not fit genotypes.

```sh
python3 -B -W error -m audits.autosomes --release-dir "$RELEASE" \
  --roster "$PANEL/panel.tsv" --archive work/archives/atlas-autosomes-v1 > work/autosomes.json
cmp audits/autosomes.json work/autosomes.json
```

## Verifying the repository and historical studies

Choose the verification level matching what you need to establish. Run commands from the repository root.

| Check | What it checks | Requirements |
|---|---|---|
| `python3 -B verify.py` | All 16 historical study manifests, compact tables, archive indexes, and selected totals reconcile. | Python 3.10+, standard library only |
| `python3 -B -W error -m unittest discover -s tests` | Core, CLI, standard-library isolation, default screening, numerical models and archive handling | Python 3.10+, Git, compute extra for all tests |
| `pattern-atlas verify <store_dir>` | File digests, record table counts, split boundaries, graph invariants and all local projection scores when present. Profile arrays remain unloaded. | Python 3.10+, standard library only |
| `python3 -B verify.py --replay <study>` | Full numerical replay of one or all four published baseline studies (`benchmark`, `sparse_anchors`, `calibration`, `tracking`, `all`). | Python 3.10+, NumPy, archived bundle |
| Study-specific `audit.py` / `results.py` | Full ledger replay for post-snapshot studies archived outside the `933d405` ZIP (table below). | Python 3.10+, NumPy, matching archive |

### Published four-study evidence snapshot (`933d405`)

The published Git snapshot `933d405171fe5ac0945f4e6b500593dd6803f2e1` preserves 107 compressed tab-separated tables (`~74.6 MiB`, zero genotype arrays) plus three original reproduction guides for the first four studies (`benchmark`, `sparse_anchors`, `calibration`, `tracking`).

Export a portable verified ZIP or run an isolated temporary replay from local Git history:

```sh
python3 -B verify.py --export work/archives/atlas-evidence-933d405.zip
python3 -B verify.py --replay benchmark
python3 -B verify.py --replay calibration
```

On a shallow clone with `origin` pointing to Genetic Pattern Atlas, fetch the single snapshot commit first:

```sh
git fetch --depth=1 origin 933d405171fe5ac0945f4e6b500593dd6803f2e1
```

On an offline machine or source archive, pass the portable ZIP explicitly:

```sh
python3 -B verify.py --bundle "$ZIP"
python3 -B verify.py --bundle "$ZIP" --replay sparse_anchors
```

To inspect an assembled replay tree without deleting it, restore to a new directory:

```sh
python3 -B verify.py --restore work/replay
```

For `tracking` (or `all`), supply the pinned Discovery imports on `PYTHONPATH` using absolute paths and pass `--release "$WORK/merged.jsonl"` as documented in [studies/tracking/REPRODUCE.md](studies/tracking/REPRODUCE.md).

### Independent archives for post-snapshot studies

The twelve subsequent historical studies keep independent archives outside Git under `work/archives/`. Run their study verifiers from the repository root:

| Study | Archive verification command | Reproduction guide |
|---|---|---|
| `cross_scale` | `python3 -B -W error studies/cross_scale/audit.py --archive work/archives/cross-scale-5e0650c` | [studies/cross_scale/REPRODUCE.md](studies/cross_scale/REPRODUCE.md) |
| `atlas` | `python3 -B studies/atlas/audit.py --archive work/archives/atlas-7ac894e` | [studies/atlas/REPRODUCE.md](studies/atlas/REPRODUCE.md) |
| `empirical` | `python3 -B studies/empirical/audit.py --archive work/archives/empirical-0a7d0f8` | [studies/empirical/REPRODUCE.md](studies/empirical/REPRODUCE.md) |
| `guidance` | `python3 -B studies/guidance/results.py work/archives/guidance-798ad41` | [studies/guidance/REPRODUCE.md](studies/guidance/REPRODUCE.md) |
| `structures` | `python3 -B studies/structures/results.py work/archives/structures-5c949d1` | [studies/structures/REPRODUCE.md](studies/structures/REPRODUCE.md) |
| `multilocus` | `python3 -B studies/multilocus/results.py work/archives/multilocus-4af2570` | [studies/multilocus/REPRODUCE.md](studies/multilocus/REPRODUCE.md) |
| `copies` | `python3 -B studies/copies/summary.py work/archives/copies-4301542` | [studies/copies/REPRODUCE.md](studies/copies/REPRODUCE.md) |
| `extent` | `python3 -B studies/extent/results.py work/archives/extent-c31c3eb` | [studies/extent/REPRODUCE.md](studies/extent/REPRODUCE.md) |
| `flanks` | `python3 -B studies/flanks/summarize.py work/archives/flanks-013bdee --replay` | [studies/flanks/REPRODUCE.md](studies/flanks/REPRODUCE.md) |
| `carriers` | `python3 -B studies/carriers/audit.py --archive work/archives/carriers-1228b9c` | [studies/carriers/REPRODUCE.md](studies/carriers/REPRODUCE.md) |
| `expansion` | `python3 -B studies/expansion/audit.py --archive work/archives/expansion-abe1376` | [studies/expansion/REPRODUCE.md](studies/expansion/REPRODUCE.md) |
| `reconstruction` | `python3 -B studies/reconstruction/audit.py --archive work/archives/reconstruction-e579164` | [studies/reconstruction/REPRODUCE.md](studies/reconstruction/REPRODUCE.md) |

All 16 study directories under `studies/` are frozen; never reseal a historical manifest when updating top-level documentation or production code under `pattern_atlas/`.
