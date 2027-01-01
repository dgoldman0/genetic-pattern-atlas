# Genetic Pattern Atlas

Genetic Pattern Atlas asks which local allele patterns recur across sparse ancient DNA, how well they predict withheld genotypes, and at what biological or social scale they persist through time.

A short stretch of DNA can appear inside several longer haplotypes, so people who match across a core may diverge on either flank. Rather than starting from pairwise kinship calls, the atlas searches directly for allele combinations whose flanks co-occur conditional on matching the middle, promoting each qualifying combination into a first-class graph vertex linked to its components, competing copies, and supporting observations.

## Catalog scope, empirical findings, and limits

Built read-only on `13,152` dated ancient genomes from [Genetic Networks](https://github.com/dgoldman0/genetic-networks), the [descriptive catalog](audits/POPULATION.md) covers all `22` autosomes with `37,080` vertices (`13,801` `0.5 cM` `short_ld` templates, `7,578` low-frequency `rare_pair` vertices, `935` mesoscale `local_combination` chains, and `14,766` fitted `ibd_clade` components). Across the atlas audits (indexed by topic in [audits/INDEX.md](audits/INDEX.md)), physical linkage separates autosomal patterns into two distinct regimes:

- **Single-chromosome (`cis`) copy persistence and local prediction:** Tightly linked patterns (`47` predictive mini-Y cores—including `46` newly admitted across `34` intervals by the [genome-wide survey](audits/MINI_Y_SURVEY.md), with `21` supported on phased modern chromosomes and `10` placed directly on individual ancient copies in the [diploid audit](audits/MINI_Y_DIPLOID.md)—alongside `123` regional rare clusters and `919` `local_combination` chains) localize to single physical chromosome copies (`S0_copy`), maintaining `3.6×–6.0×` stronger adjusted cross-half coherence among relatives buried at different sites than among unrelated cemetery neighbors ([persistence scale audit](audits/PERSISTENCE_SCALE.md)). Across held-out evaluations, competing-copy blending lowers withheld-allele error ([autosomal benchmark](audits/AUTOSOMES.md)), while recombination- and density-matched [sweep controls](audits/SWEEPS.md) show that multi-millennial linkage broadly tracks finite recombination and low-recombination cold spots rather than selective sweeps by default.
- **Multi-chromosome (`trans`) constellations and population scale:** Unlinked combinations across separate chromosomes assort independently every generation and show no nuclear or kin-network excess above local community background, persisting instead across broad regional populations (`S5_population`) or marriage-bounded communities (`S4_community`, collapsing under `LOCO PC1..PC10` ancestry adjustment). Pooling a parent's multiple children raises recovery of carried parts over a single child (`61/142` cases across `38` parents in `10` components, matching simulated Mendelian transmission when family groups receive equal weight), while `3+`-generation reassembly remains underpowered (`9.7%` max synthetic power across `5` components). Explore the [28 empirical pattern biographies](audits/pattern_lives.html), the [topology viewer](audits/topology.html), and the [cumulative history graph](HISTORY.md) to trace constituent turnover, nested sub-modules, and fixed-geography controls across periods.
- **Evidence boundaries:** Recurrence in sparse ancient data leaves phase, physical transmission, and geographic origin open; local allele prediction behaves differently from regional source classification (where matched single variants often equal or outperform cluster classifiers), and residual correlation among estimated probabilities can create multi-period associations where few individual families carry both parts. Pair pattern queries with measured segments and family records in [Genetic Networks](https://github.com/dgoldman0/genetic-networks) when testing inheritance. [Continuous pattern differentiation](audits/PATTERN_QUESTIONS.md#deferred-research-decision--continuous-pattern-differentiation) remains deferred until an empirical biography reaches the limits of discrete histories.

Use [GUIDE.md](GUIDE.md) to query a store, inspect competing copies, or run reproducible builds, and consult [OPERATIONS.md](OPERATIONS.md#local-pattern-catalog) for pinned catalog builds (always citing the `manifest.json` SHA-256 digest to identify an exact build; see [POPULATION_INPUTS.md](audits/POPULATION_INPUTS.md) for the short-template marker-grid repair in current archives).

## Package architecture

The repository separates queries, numerical builds and the historical validation record.

- **Core** (`pattern_atlas`). The `AtlasStore` class and the seven read-only commands verify and query the records with the Python 3.10+ standard library.
- **Compute extra** (`genetic-pattern-atlas[compute]`). The three Discovery packages read public inputs, fit local mixtures and estimate ancestry controls. The atlas fits short templates and longer segments, searches for local combinations, records evidence and evaluates predictions.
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

Find combinations of three or more templates in the full catalog and check one against its observations. The [guide](GUIDE.md#query-local-patterns-and-their-evidence) explains how to include nonmatches and missing data.

```sh
STORE=work/archives/atlas-catalog/store
pattern-atlas find "$STORE" --builder local_combination --min-parts 3
pattern-atlas inspect "$STORE" --vertex vtx_a1e3c82564d74155
pattern-atlas observations "$STORE" --vertex vtx_a1e3c82564d74155 --role catalog
```

Search for longer shared segments by locus and builder.

```sh
pattern-atlas find path/to/store --chrom 20 --start-cm 10 --end-cm 30 --builder ibd_clade
```

Inspect one vertex alongside its competing copies and incident same-scale or cross-scale edges:

```sh
pattern-atlas inspect path/to/store --vertex vtx_...
```

List supported long-segment incidences for a biological individual (`master_id`):

```sh
pattern-atlas person path/to/store --person-id M...
```

## Build a store

For the full local graph, follow the [population and verification procedure](OPERATIONS.md#local-pattern-catalog). The example below builds just the short templates and longer segments on three chromosomes.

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
  projections.py     Indexed observations for local patterns and their components (stdlib)
  cli.py             Read-only queries and verification (stdlib)
  adapters/          Single narrow read-only boundary to Discovery, Registry, and panels
  models/            Short templates, copy-aware recognition, multi-chromosome evolution, self-nesting hierarchies, persistence scale, and prediction
  builders/          Family partitions, multi-scale fitting and local pattern discovery
  research/          Verified catalog cohorts, chromosome indexes, observations and ancestry controls
audits/              Study designs, runners, evidence checks and results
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
| [Research index](audits/INDEX.md) | Catalog studies, research designs, interactive views and benchmarks |
| [STUDIES.md](STUDIES.md) | Thematic index of the 16 historical validation studies under `studies/` |

## Verification

From the repository root, run the standard-library manifest verifier and the unit tests. Install the compute extra for the numerical tests.

```sh
python3 -B verify.py
python3 -B -W error -m unittest discover -s tests
```

See [OPERATIONS.md](OPERATIONS.md) for full numerical replay of archived study bundles.
