# Genetic Pattern Atlas

Genetic Pattern Atlas asks which local patterns we can reconstruct from sparse ancient DNA and how well they predict alleles withheld from the reconstruction.

A short stretch of DNA can occur inside several longer haplotypes. People who share the middle may differ on either flank. The atlas represents each proposed pattern as a vertex and records its alternatives, boundaries, supporting observations and links to shorter patterns. A fitted component describes a possible chromosome copy. Its phase and history can remain uncertain.

The [22-autosome benchmark](audits/AUTOSOMES.md) contains 2,152 long cores and 3,389 short windows. On 230 evaluated cores, combining the two scales lowered mean masked allele error by about 2.9% against a single consensus and 0.1% against the strongest individual donor. The blend beat that donor on 109 cores. These results concern prediction within previously screened regions. Coverage varies by locus, and the benchmark supplies no independent confirmation of transmission. A separate descriptive catalog build (`--mode catalog`, `atlas-catalog-v1`) expands pattern coverage to 12,613 cores across 42 of 45 networks and all five GRCh37 source maps while recording per-pattern strictness metadata for query-time filtering.

## Package architecture

The repository separates queries, numerical builds and the historical validation record.

- **Core** (`pattern_atlas`). The `AtlasStore` class and the four read-only commands verify and query the records with the Python 3.10+ standard library.
- **Compute extra** (`genetic-pattern-atlas[compute]`). The three Discovery packages read public inputs, fit local mixtures and estimate ancestry controls. The atlas chooses the sample and intervals, fits short templates, links patterns across scales and evaluates predictions.
- **Historical validation.** [Sixteen studies](STUDIES.md) document the development and tests of these methods. Each retains its own input pins and decisions.

## Installation

Install the zero-dependency core for verifying and querying built stores:

```sh
pip install .
```

For numerical builds, set `TOOLKIT` to the [pinned Discovery source tree](OPERATIONS.md#numerical-environment) and install all three packages with the compute extra.

```sh
python3 -m pip install "$TOOLKIT" "$TOOLKIT/genetic_kinship" "$TOOLKIT/adaptive_kinship" '.[compute]'
```

Supply the verified public release and packed genotype panel as read-only inputs. See [GUIDE.md](GUIDE.md) and [SCOPE.md](SCOPE.md).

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

With `.[compute]` installed, set `REGISTRY` to the Genetic Networks checkout and `COLLECTION` to the [pinned collection digest](OPERATIONS.md#reproduce-the-autosomal-benchmark). The registry maintains a separate genotype bundle for numerical work.

```sh
set -eu
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE")
python3 -m pattern_atlas.builders.run_build \
  --release-dir "$RELEASE" \
  --panel-dir "$PANEL" \
  --expected-collection "$COLLECTION" \
  --chroms 20-22 \
  --out-dir work/build_chr20_22
```

Reserve `--include-evaluation` for a prespecified evaluation or an exact replay. See [GUIDE.md](GUIDE.md) for partition rules and interpretation.

## Repository layout

```text
pattern_atlas/
  format.py          Canonical schema: 1 dataclasses and deterministic IDs (stdlib)
  store.py           AtlasStore validation, anti-leakage checks, deterministic I/O (stdlib)
  cli.py             Read-only `pattern-atlas` CLI: verify, find, inspect, person (stdlib)
  adapters/          Single narrow read-only boundary to Discovery, Registry, and panels
  models/            Short templates, interior prediction and compatibility imports
  builders/          Nuclear-family-atomic partitioner and multi-scale store builder
audits/              Exploratory analyses of archived production results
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

From the repository root, run the standard-library manifest verifier and the unit tests. Install the compute extra for the numerical tests.

```sh
python3 -B verify.py
python3 -B -W error -m unittest discover -s tests
```

See [OPERATIONS.md](OPERATIONS.md) for full numerical replay of archived study bundles.
