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
