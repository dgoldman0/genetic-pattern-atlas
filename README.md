# Genetic Pattern Atlas

Genetic Pattern Atlas asks which local combinations of single-nucleotide alleles recur across individuals in sparse ancient DNA, how well they predict withheld genotypes, and at what biological or social scale they persist through time.

A short stretch of DNA can appear inside several longer haplotypes, so people who match across a core may diverge on either flank. Rather than starting from pairwise kinship calls, the atlas searches directly for allele combinations whose flanks co-occur conditional on matching the middle, promoting each qualifying combination into a first-class graph vertex linked to its components, competing copies, and supporting observations.

## Exploring the catalog

Built read-only on `19,987` ancient genomes across `46` panels from [Genetic Networks](https://github.com/dgoldman0/genetic-networks) (`13,153` site-dated plus `6,834` strictly unrelated Akbari captures), the [descriptive catalog](OPERATIONS.md#local-pattern-catalog) covers all `22` autosomes. Start with a short allele pattern and follow its links to the longer haplotypes that contain it. Where several copies fit the observations, the [diploid audit](audits/MINI_Y_DIPLOID.md) explains which genotypes and family transmissions can place the pattern on a single chromosome. Pair pattern queries with measured segments and family records in [Genetic Networks](https://github.com/dgoldman0/genetic-networks) when testing inheritance.

For compact autosomal lineage patterns, [DEFINITIONS.md](DEFINITIONS.md) separates **structural form**, **recombination regime**, and **evidence stage**, grounded in the geography-free [lineage-family survey](audits/MINI_Y_FAMILIES.md) ([design](audits/MINI_Y_FAMILIES_DESIGN.md)) and the [X-chromosome regime calibration](audits/MINI_X_CALIBRATION.md):

- **Three structural forms:**
  - **Intact core:** A tight stretch of at least three nearby alleles on one chromosome where knowing the rest of the pattern reliably predicts each hidden allele in separate ancient families. The individual variants do not have to be very rare—an uncommon *combination* of moderately common alleles qualifies too, as long as the joint combination itself is uncommon.
  - **Nested subclade or flank:** A core paired with an extra marker that rides asymmetrically on that core. Whenever the extra marker appears, it almost always travels on the core, even if many carriers of the core lack the extension because they belong to the trunk or a sister branch.
  - **Branched family:** A shared ancestral core—including two-marker cores—split into two distinct, competing descendant branches carried across separate ancient families. The two branches rarely occur together on one chromosome, and predicting hidden alleles with the two-branch model must outperform predicting from the shared core alone.
- **Recombination regimes (calibrated against real human X chromosomes):**
  - **Clonal haplotype:** A short, unbranched single-copy allele pattern that transmits without detectable internal crossovers on the tested markers.
  - **Near-clonal autosomal lineage (`mini-Y`, near-limit):** A multi-branch autosomal family whose core span behaves nearly like a non-recombining Y-chromosome tree, with virtually no internal crossovers or *cis* double-branch recombinants. Earlier wide transversion-only scans found none (`0/101`), whereas targeted transition-plus-transversion search inside compact `< 0.10 cM/Mb` autosomal troughs recovers `200` HWE-clean `mini-Y` islands (`10–80 kb`, [audits/MINI_Y_TROUGH_SEARCH.md](audits/MINI_Y_TROUGH_SEARCH.md)); earlier frozen archive names (`MINI_Y_*`) predate the `chrX` regime calibration and stay fixed for reproducibility.
  - **Intermittently recombining persistent haplotype (`mini-X`):** A branched autosomal family that stays intact over centuries and millennia—matching the empirical behavior of real human X-chromosome haplotypes—while still accumulating occasional crossovers, clipped flanks, and mosaic variants over deep time. Most studied autosomal branched families, including local recombination **`coldspots`** (`< 0.20 cM/Mb`), fall in this regime.
  - **Broad-window recombining locus:** A wider defining interval recombining at or above typical autosomal background rates overall, even where a compact sub-block still preserves recognizable branch configurations.
- **Evidence stages (separate from form and regime):** Each pattern carries its evidence maturity independently:
  - **Candidate:** nominated on discovery data before out-of-sample testing.
  - **Predictively supported:** clears held-out multi-site ancient prediction above ancestry baselines and error controls.
  - **Physically linked:** placed onto a single chromosome copy in phased modern genomes, ancient diploids, or family transmissions.
  - **Genealogically structured:** shows nested containment or competing descendant branches across independent carriers and periods.
  - **Evolutionary-order rooted:** polarized against outgroup ancestral alleles to distinguish sister bifurcation from nested derivation, trace prehistoric geography and exact ancient-to-modern survival, and classify recurring intermediates ([Tier A biographies](audits/EVOLUTIONARY_BIOGRAPHIES.md), [complete 101-family biographies](audits/HISTORICAL_BIOGRAPHIES.md), [200 `mini-Y` trough biographies](audits/MINI_Y_TROUGH_BIOGRAPHIES.md)).

Across chromosomes, a combination can recur in a community even as children inherit different subsets of their parents’ alleles. Explore the [interactive pattern biographies](audits/pattern_lives.html), the [topology viewer](audits/topology.html), and the [cumulative history graph](HISTORY.md) to trace how those combinations change through time. The [research index](audits/INDEX.md) links the studies of [local prediction](audits/AUTOSOMES.md), [persistence across families and populations](audits/PERSISTENCE_SCALE.md), and [natural selection](audits/SWEEPS.md).

Use [GUIDE.md](GUIDE.md) to query a store, inspect competing copies, or run reproducible builds, and consult [OPERATIONS.md](OPERATIONS.md#local-pattern-catalog) for the catalog build and the inputs to archived studies. Cite the SHA-256 digest of `manifest.json` to identify the exact build.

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
pattern-atlas inspect "$STORE" --vertex vtx_bd2df59825ff2097
pattern-atlas observations "$STORE" --vertex vtx_bd2df59825ff2097 --role catalog
```

In the current 46-panel catalog ([audits/akbari_catalog.json](audits/akbari_catalog.json)), all nine three-part combinations clear the shuffled-control screen (`0` shuffled triples; `review: []`) and record `metadata.support.replication_provenance` (`vtx_bd2df59825ff2097` is `burial_site_replicated`).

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
| [DEFINITIONS.md](DEFINITIONS.md) | Plain-language and operational definitions separating clonal haplotypes, `mini-Y` near-limits, `mini-X` persistent haplotypes, structural forms, and evidence stages |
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
