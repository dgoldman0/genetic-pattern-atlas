# Contributing to Genetic Pattern Atlas

This repository separates a small, zero-dependency core format and query CLI from numerical builders and frozen historical validation studies. Every change must keep those boundaries intact.

## Architectural boundaries

1. **Keep the core strictly standard-library only.**
   - `pattern_atlas/__init__.py`, `pattern_atlas/format.py`, `pattern_atlas/store.py`, and `pattern_atlas/cli.py` must import only Python 3.10+ standard library modules at module load time and during read-only operations (`load_profiles=False`).
   - Any optional NumPy import inside `store.py` stays confined to binary `profiles.npz` save/load branches.
2. **Keep external dependencies behind one narrow adapter.**
   - Import the three Discovery packages and read registry collections and packed panels through `pattern_atlas/adapters/discovery.py`. Numerical builds require the pinned toolkit. Do not substitute a local frequency model when imports fail.
   - Never mutate upstream releases, queues, registers, or code, and never add `sys.path` hacks importing from `studies/`.
3. **Keep `studies/` frozen.**
   - The 16 directories under `studies/` preserve completed pre-production validations and their SHA-256 manifests. Do not edit study files or reseal historical manifests.
   - New production functionality goes into `pattern_atlas/` with unit tests under `tests/`.
4. **Separate reusable toolkit primitives from atlas builders.**
   - Code that operates on pattern vertices, competing sets, cross-scale edges, or `AtlasStore` records belongs in `pattern_atlas/`.
   - Discovery owns interval and identity checks, packed genotype access, general haplotype mixtures, masked prediction and ancestry controls. Keep the choice of review classes, split rules, short templates and cross-scale calibration here.
5. **Keep each audit independently runnable.**
   - An audit owns its question, candidate selection, controls, stopping rules and report. Put shared catalog analyses in `pattern_atlas/research/` and numerical operations on supplied arrays in `pattern_atlas/models/`.
   - Import public functions from the library. Keep imports between audits out of study code. Models, builders and adapters must remain usable without the research layer.

## Using the descriptive catalog in a study

Pass the three verified input directories as `Path` objects. Load the catalog once before starting workers. Studies that inspect individual incidences also pass `load_incidences=True`.

```python
from pattern_atlas.research.inputs import load_catalog
from pattern_atlas.research.patterns import index_patterns

data = load_catalog(store_dir, panel_dir, release_dir)
cohort = data.cohort
reference_panel_rows = cohort.panel_rows[cohort.reference]
patterns = index_patterns(data.store)
```

The loader checks the catalog manifest, toolkit versions, registry collection and panel files. It screens the roster returned with the packed genotypes and checks each person's role and family against the store. The chromosome index preserves template rank within each window, marker order and the constituents of local combinations.

**Keep the two row orders distinct.** The role arrays index `cohort.members` in catalog, reference and fit order. Use `cohort.panel_rows` to translate those indices before reading genotypes. A study that orders people by panel row can use `cohort.panel_rows.argsort()` and apply that permutation to every aligned array.

The `held_all` indices select one representative per reference family followed by one per fit family. The `fit_only` indices select the latter group. To reproduce a combined list ordered across both roles, sort the selected members by `master_id`.

Each member retains the screened registry and panel records in `member.registry` and `member.roster`. Use these records for date text and interval bounds. Biographies uses the panel country with `member.region(prefer_registry=False)`. Evolution requests the registry country first with `prefer_registry=True`. The eight biography eras and five evolution horizons have separate functions in `research.chronology`.

Evolution and hierarchy call `research.evolution.build_evolution_state(data, patterns, workers=workers)` to fit pattern observations and project ancestry covariates. The functions in `research.controls` fit residual models on discovery rows, then apply them to held-out rows. Pass the study's explicit split and penalty choices through the analysis. Keep inherited pattern selections in [verified study inputs](OPERATIONS.md#replaying-catalog-studies).

For named constituents, use `research.measurements.member_flags` for observed, flagged and minor-call masks. To compare disjoint marker blocks, retain the requested local combinations with `retain_chains` when building the state, then call `research.measurements.measure_members`. The underlying `models.recognition.masked_carrier_posterior` and `models.observations.pair_counts` operate on supplied arrays. The shared archive readers in `research.lives` and the history importer in `research.biographies` work with the standard library. Keep study selection, control schedules and scoring decisions in the study that defines them.

### Sharing operations across studies

Use `HistoryGraph.members` to resolve constituents in a biography. It combines the verified catalog with exact marker states stored in that graph. Use `components.MarkerState` and `HistoryGraph.add_marker_state` for a frozen physical sequence with a source and allele coding. Keep its assay coordinates distinct from catalog vertices. The [candidate importer](pattern_atlas/research/candidates.py) shows how to reuse an identity across periods, preserve control failures and link a strict subset to its enclosing group.

For phased modern inputs, `adapters.phase3` verifies the calibration source manifest, aligns the public donors and converts allele order. Only its chromosome reader requires h5py. Use `models.constellations` for phased blocks, chromosome exchanges and comparisons of expanded groups on supplied arrays. For historical scores, `research.measurements.measure_states` translates the family rows to panel rows and checks the frozen marker coordinates. `models.group_prediction` fits and evaluates the period-specific and pooled slopes used for comparisons among ancient constituents. The study scripts choose the samples, marker halves, thresholds and control schedule.

The branch census and scan use `research.branch_inputs.load_branch_inputs` to verify inherited reports and build the same dated partition in panel order. To reuse parts of this calculation, `models.dating` parses calendar bounds and date ranges. The function `models.sampling.build_site_family_folds` uses every member to connect sites and families, then balances the folds using one representative per family. Each study supplies its own split and time comparisons.

Use `research.chromosomes.reference_markers` to determine eligibility and allele orientation from reference rows. `models.markers` supplies the shared exclusion regions, interval tiling and visible-marker counts. The census reads only callability outside the reference group. The scan selects intervals before it unpacks their draws. Workers can share the read-only output of `research.chromosomes.project_chromosomes` while the panel, row order and fitted exclusion models stay fixed. A model excluding several chromosomes together needs its own projection.

The two-copy fitter and hidden-marker predictions are in `models.recognition`. Choose the regression in `models.logistic` according to the comparison. The evolution model takes soft responses and a diagonal penalty. The branch model uses binary targets and shrinks the intercept toward a reference frequency.

The [dependency tests](tests/test_architecture.py) check every audit and library module for imports between audits, use of private library functions and direct reads of named registry and panel files. Route those reads through the Discovery adapter.

## Catalog and package naming

Use `atlas-catalog` for the working catalog. Identify a build by the SHA-256 of its store manifest and record the source commit for replay. Keep snapshots cited by completed studies intact. Routine builds, changes to eligibility and local development keep the package version unchanged. Change it when preparing an agreed software release.

## Schema stability rule

- `SCHEMA_VERSION` in `pattern_atlas/format.py` and `FORMAT.md` is **`1`**.
- **Do not bump the schema version before a formal `1.0.0` release.** Before `1.0.0`, settle format refinements directly inside `schema: 1` and update `FORMAT.md`, `format.py`, `store.py`, and `tests/test_pattern_atlas.py` together in one commit.
- Post-`1.0.0`, additive optional fields in `metadata` or `metrics` remain backward-compatible within `schema: 1`; breaking structural changes require a written design proposal, migration note, and explicit release decision.

## Data, reproducibility, and hygiene rules

- **Public data only.** Never commit genomes, raw genotype matrices, intermediate caches, personal data, hostnames, or machine-specific filesystem paths. Supply input and output paths as explicit CLI arguments and place scratch outputs under gitignored `work/`.
- **Deterministic builds.** Any new builder or serializer must produce byte-identical store files (`manifest.json`, `.jsonl.gz`, `profiles.npz`) across repeated runs and worker counts. Sort keys, set gzip `mtime=0`, and use deterministic SHA-256 seeds rather than process-dependent RNG states.
- **Anti-leakage first.** Never allow `evaluation` observations into vertex fits, hyperparameter calibration, or `fit`/`discovery` edges. Preserve atomic nuclear-family units across splits and keep abstentions/unsupported calls explicit.
- **Calibrated reporting.** Report raw counts (`k/n`), held-out vs. in-sample scope, baselines (including LOCO ancestry PCs), and both gains and losses.

## Pre-commit verification checklist

Install the [pinned compute environment](OPERATIONS.md#numerical-environment) before running the complete suite. A core-only installation skips numerical integration tests. Run these checks from the repository root.

```sh
# 1. Verify all 16 historical study manifests and archive invariants (stdlib only)
python3 -B verify.py

# 2. Run the full unit test suite with warnings as errors
python3 -B -W error -m unittest discover -s tests -v

# 3. Verify stdlib-only core isolation without NumPy
python3 -BS -c "import pattern_atlas, pattern_atlas.cli"

# 4. Check that no machine-specific paths entered tracked files
git grep -n -E '/home/|/Users/|/mnt/|/Volumes/' -- ':!AGENTS.md' || true
```

When changing `pyproject.toml` or package structure, also check installation into a throwaway target directory (`pip install --no-build-isolation --no-deps --target <tmp> .`) and run `pattern-atlas --help`.

## Git workflow

- Commit completed, verified work locally with clear, scoped forward commits.
- Leave history rewrites (`--amend`, `rebase`, `reset`) unused on shared or published history, and leave publication pushes to the repository maintainer.
