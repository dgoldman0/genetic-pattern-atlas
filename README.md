# Genetic Pattern Atlas

Genetic Pattern Atlas reconstructs local allele patterns from sparse ancient DNA observations, links patterns across biological scales, and stores them in a verifiable, inference-agnostic graph.

A short stretch of DNA can occur inside several longer haplotypes. People who share the middle may carry different copies or diverge on either flank. Rather than collapsing matches into pairwise edges, the atlas represents patterns themselves as versioned vertices—preserving competing chromosome copies, boundary uncertainty, flanking continuations, and biological-person provenance so predictions can be tested on held-out individuals.

## Package architecture

The repository provides one installable Python package (`pattern_atlas`) with a strict boundary between read-only verification/querying and numerical model building:

- **Core (`pattern_atlas`, Python 3.10+ standard library only):** Canonical `schema: 1` record format (`format.py`), invariant-checked `AtlasStore` persistence and query layer (`store.py`), and the read-only `pattern-atlas` CLI (`cli.py`).
- **Compute extra (`pattern_atlas[compute]`, NumPy):** Narrow read-only adapter to pinned `genetic-networks` releases and 2-bit genotype panels (`adapters/discovery.py`), multi-copy quadrature haplotype models, 0.5 cM short-LD models, and leave-one-chromosome-out (LOCO) ridge PCA baselines (`models/`), plus nuclear-family-isolated multi-scale builders (`builders/`).
- **Historical validation studies (`studies/`):** Sixteen self-contained, digest-sealed validation studies documenting how the multi-scale model and store invariants were tested prior to production packaging. See [STUDIES.md](STUDIES.md).

## Installation

Install the zero-dependency core for verifying and querying built stores:

```sh
pip install .
```

Install the optional compute extra to run local model builders and evaluations:

```sh
pip install '.[compute]'
```

Building against pinned historical releases also requires read-only access to the `genetic-network-discovery` toolkit modules on `PYTHONPATH` and a verified release directory and packed genotype panel passed as explicit CLI paths. See [GUIDE.md](GUIDE.md) and [SCOPE.md](SCOPE.md).

## Quickstart

Verify a built `schema: 1` store directory (SHA-256 digests, row counts, split isolation, and reference integrity) without NumPy:

```sh
pattern-atlas verify path/to/store
pattern-atlas verify path/to/store --json
```

Search pattern vertices by chromosome, genetic interval, builder, or kind:

```sh
pattern-atlas find path/to/store --chrom 20 --start-cm 10 --end-cm 30 --builder ibd_clade
```

Inspect one vertex alongside its competing copies and incident same-scale or cross-scale edges:

```sh
pattern-atlas inspect path/to/store --vertex vtx_...
```

List supported pattern incidences for a biological individual (`master_id`):

```sh
pattern-atlas person path/to/store --person-id M...
```

## Build a multi-scale store

With `.[compute]` installed and pinned read-only inputs prepared:

```sh
python3 -m pattern_atlas.builders.run_build \
  --release-dir /path/to/genetic-networks/release \
  --panel-dir /path/to/packed_panel \
  --chroms 20-22 \
  --out-dir work/build_chr20_22
```

Add `--include-evaluation` only when executing a pre-registered held-out evaluation pass. See [GUIDE.md](GUIDE.md) for partition rules and interpretation.

## Repository layout

```text
pattern_atlas/
  format.py          Canonical schema: 1 dataclasses and deterministic IDs (stdlib)
  store.py           AtlasStore validation, anti-leakage checks, deterministic I/O (stdlib)
  cli.py             Read-only `pattern-atlas` CLI: verify, find, inspect, person (stdlib)
  adapters/          Single narrow read-only boundary to Discovery, Registry, and panels
  models/            C-copy haplotype EM, 0.5 cM short-LD EM, LOCO ridge PCA, Armijo logistic
  builders/          Nuclear-family-atomic partitioner and multi-scale store builder
studies/             16 digest-sealed historical validation studies (frozen)
tests/               Unit tests for pattern_atlas and archive verification
verify.py            Compact manifest verifier and published-study replay tool
```

## Documentation map

| Document | Purpose |
|---|---|
| [SCOPE.md](SCOPE.md) | Project boundaries across `genetic-network-discovery`, `genetic-networks`, and this repository |
| [DESIGN.md](DESIGN.md) | Scientific questions, haplotype ambiguities, and multi-scale graph architecture |
| [FORMAT.md](FORMAT.md) | Canonical `schema: 1` store specification, record definitions, and invariants |
| [GUIDE.md](GUIDE.md) | Workflow guide for querying stores, interpreting outputs, and running builds |
| [OPERATIONS.md](OPERATIONS.md) | Release layout, compute discipline, archive storage, and study replay procedures |
| [CONTRIBUTING.md](CONTRIBUTING.md) | Architecture rules, pre-1.0 schema discipline, and verification checklist |
| [STUDIES.md](STUDIES.md) | Thematic index of the 16 historical validation studies under `studies/` |

## Verification

From the repository root, run the stdlib-only historical manifest verifier and the unit test suite:

```sh
python3 -B verify.py
python3 -B -W error -m unittest discover -s tests
```

See [OPERATIONS.md](OPERATIONS.md) for full numerical replay of archived study bundles.
