# Scope and Project Boundaries

Genetic Pattern Atlas is one of three sibling repositories that share public ancient DNA records while keeping methods, reviewed person graphs, and pattern stores strictly separated.

## Three-repository boundary

| Repository | Responsibility | Interface contract |
|---|---|---|
| [genetic-network-discovery](https://github.com/dgoldman0/genetic-network-discovery) | Reusable readers, identity checks, packed panel access, local haplotype inference, masked predictions and ancestry controls. | The atlas imports the three packages through `pattern_atlas/adapters/discovery.py`. |
| [genetic-networks](https://github.com/dgoldman0/genetic-networks) | The historical person registry owns identity and pair decisions, measured links with their source maps, documented relationships and separate candidate and review records. | Consumers pin the collection digest of `checksums.tsv` and read the release without changing it. |
| **genetic-pattern-atlas** (this repository) | Pattern-centric haplotype graph format (`schema: 1`), invariant-enforcing `AtlasStore`, read-only inspection CLI, and multi-scale builders that turn pinned upstream inputs into verifiable pattern stores. | Produces durable, self-verifying store directories and read-only queries. Holds no private genomes and alters no upstream release. |

## What belongs inside Genetic Pattern Atlas

1. **Canonical pattern-graph representation (`pattern_atlas.format`, `pattern_atlas.store`).** The five `schema: 1` record types, global biological-person and nuclear-family split isolation, cross-scale edge accounting, and deterministic serialization.
2. **Read-only store verification and inspection (`pattern_atlas.cli`).** Zero-dependency commands (`verify`, `find`, `inspect`, `person`) that audit digests and invariants and answer locus, copy, flank, and carrier queries on built stores.
3. **Multi-scale builders.** The atlas defines eligibility, sample splits and core boundaries. It fits short templates in 0.5 centimorgan windows, assigns competing vertices, links each component to its interior and flanks, and calibrates and tests the combined predictions.
4. **Adapter isolation.** The adapter specifies the atlas map, review classes and reference marker rule. The compatibility modules under `pattern_atlas/models/` call the toolkit and translate the alternate prediction into the atlas short-template score.
5. **Archived validation record (`studies/`).** The 16 frozen pre-production studies that established error budgets, controls, and design constraints.

## Where additional observations belong

The person registry can preserve a source measurement and the wider set of candidate intervals that led to it. A candidate remains in a separate companion table. The source study retains its full screening output, genotype files and calibration. An identity hold or pair review changes through the registry's review process. No pattern score revises that decision.

Discovery binds each selected window to its measured link and exposes additional measurements with their original coordinates and pair status. An exact review class can be requested separately from the identity screen. Genetic distances are comparable within one map. Across maps on the same build, a physical interval can select candidate markers on a second map. Any later analysis must identify both maps and test marker coverage and allele compatibility.

The [autosome audit](audits/AUTOSOMES.md) counts these opportunities. The benchmark still uses only primary profiles marked `none` and regional candidates on `grch37_1240k_std`. All measured links and relationships constrain the partition. A larger descriptive catalog would require its own store and fit provenance. Patterns estimated from a person's observations cannot also count as predictions on that person.

## Other boundaries

- **Historical or genealogical identity claims.** A pattern match or cross-scale edge nominates local allele sharing. Held-out tests quantify predictive accuracy against ancestry and pairwise baselines. Establishing a specific ancestor, migration or pedigree requires independent archaeological, historical and genomic evidence beyond the store.
- **Private or unpinned genomic data.** Every build requires public inputs with recorded accession, genome build (`GRCh37`), genetic map (`grch37_1240k_std`), file sizes, and SHA-256 digests. Genomes, intermediate matrices, machine paths, and hostnames remain outside version control.
- **Automated upstream release edits.** Atlas outputs never auto-populate or override `genetic-networks` relationships, identity holds, or regional interval registers.

## Epistemic limits enforced by the architecture

- **Biological individuals are the unit of counting.** Duplicate assays reconciled by the upstream `Registry` are collapsed to one primary representative before partitioning, and held pairs are excluded completely.
- **Nuclear families never straddle splits.** Parent–child and full-sibling components remain atomic across `reference`, `catalog`, `fit`, `discovery`, and `evaluation` roles.
- **Observed overlap nominates a locus.** Pseudohaploid observations leave chromosome copy assignment open. The store keeps competing models under one `competing_set_id`. A mixture fit alone cannot establish phase.
- **Unsupported comparisons.** The store distinguishes unsupported observations from evidence against a match. The evaluation ledger includes only cores with enough support. Missing entries leave sharing unresolved.
- **Background ancestry is a competing explanation.** The benchmark estimates ancestry components on the `reference` partition with the target chromosome omitted. A separate test of associations across chromosomes needs controls for ancestry and for the search itself.
