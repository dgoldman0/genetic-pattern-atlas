# Scope and Project Boundaries

Genetic Pattern Atlas is one of three sibling repositories that share public ancient DNA records while keeping methods, reviewed person graphs, and pattern stores strictly separated.

## Three-repository boundary

| Repository | Responsibility | Interface contract |
|---|---|---|
| [genetic-network-discovery](https://github.com/dgoldman0/genetic-network-discovery) | Reusable inference primitives: pairwise IBD/kinship screening, frequency models, haplotype/breakpoint tools, identity reconciliation (`genetic_network.identity.Registry`), and genotype panel utilities. | Consumed read-only via `pattern_atlas/adapters/discovery.py`. Never modified by atlas builds. |
| [genetic-networks](https://github.com/dgoldman0/genetic-networks) | Public historical release ledger: reviewed person identities, duplicate reconciliations, hold flags, reported pairwise relationships, and regional candidate intervals with checksummed release manifests. | Consumed read-only at a pinned `checksums.tsv` collection digest. Never edited or mutated by atlas builds. |
| **genetic-pattern-atlas** (this repository) | Pattern-centric haplotype graph format (`schema: 1`), invariant-enforcing `AtlasStore`, read-only inspection CLI, and multi-scale builders that turn pinned upstream inputs into verifiable pattern stores. | Produces durable, self-verifying store directories and read-only queries. Holds no private genomes and alters no upstream release. |

## What belongs inside Genetic Pattern Atlas

1. **Canonical pattern-graph representation (`pattern_atlas.format`, `pattern_atlas.store`).** The five `schema: 1` record types, global biological-person and nuclear-family split isolation, cross-scale edge accounting, and deterministic serialization.
2. **Read-only store verification and inspection (`pattern_atlas.cli`).** Zero-dependency commands (`verify`, `find`, `inspect`, `person`) that audit digests and invariants and answer locus, copy, flank, and carrier queries on built stores.
3. **Pattern-centric multi-scale builders (`pattern_atlas.builders`, `pattern_atlas.models`).** Algorithms whose output is a population of linked pattern vertices—currently $C$-copy multi-cM IBD cores, 0.5 cM short-LD local haplotypes, per-copy interior/flanking cross-scale links, and LOCO ancestry-PC controls.
4. **Adapter isolation (`pattern_atlas/adapters/discovery.py`).** One explicit boundary translating pinned `genetic-networks` manifests, `Registry` screenings, 2-bit packed panels, and `genetic_kinship` reference frequency models into arrays for atlas builders.
5. **Archived validation record (`studies/`).** The 16 frozen pre-production studies that established error budgets, controls, and design constraints.

## What belongs elsewhere (and what stays out of scope)

- **General pairwise IBD detection, identity reconciliation, and dataset curation** belong in `genetic-network-discovery` and `genetic-networks`. Whenever a reusable statistical primitive matures for general kinship or panel work outside pattern-graph construction, it moves upstream to `genetic-network-discovery` rather than duplicating toolkit logic across repositories.
- **Historical or genealogical identity claims.** A pattern match or cross-scale edge nominates local allele sharing and quantifies predictive accuracy relative to ancestry and pairwise baselines. Establishing a specific ancestor, named migration, or genealogical pedigree requires independent archaeological, historical, and genomic evidence beyond the store.
- **Private or unpinned genomic data.** Every build requires public inputs with recorded accession, genome build (`GRCh37`), genetic map (`grch37_1240k_std`), file sizes, and SHA-256 digests. Genomes, intermediate matrices, machine paths, and hostnames remain outside version control.
- **Automated upstream release edits.** Atlas outputs never auto-populate or override `genetic-networks` relationships, identity holds, or regional interval registers.

## Epistemic limits enforced by the architecture

- **Biological individuals are the unit of counting.** Duplicate assays reconciled by the upstream `Registry` are collapsed to one primary representative before partitioning, and held pairs are excluded completely.
- **Nuclear families never straddle splits.** Parent–child and full-sibling components remain atomic across `reference`, `catalog`, `fit`, `discovery`, and `evaluation` roles.
- **Observed overlap nominates a locus without fixing phase.** Pseudohaploid observations leave chromosome copy assignment open unless multi-copy mixture or phased data resolve competing copies, which the store retains as explicit sibling vertices under one `competing_set_id`.
- **Unsupported comparisons remain explicit.** Zero-marker or sub-threshold observations record `supported: false` with zero support rather than negative evidence; a missing link never implies absence of sharing.
- **Background ancestry is separated from local pattern signal.** All predictive evaluations compare pattern scores against leave-one-chromosome-out (LOCO) ancestry PCs and PC-stratified controls fitted strictly on the held-out `reference` partition.
