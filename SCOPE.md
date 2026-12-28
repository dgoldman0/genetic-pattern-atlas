# Scope and Project Boundaries

Genetic Pattern Atlas is the pattern-centric member of three sibling repositories built over shared public ancient DNA records. The upstream registry and discovery toolkit focus on **people**—who shares a segment with whom, how identities reconcile, and how relatives connect. Genetic Pattern Atlas focuses on **genetic patterns**—which distinct allele patterns occupy a locus, how alleles co-travel along competing chromosome copies, and how shorter population haplotypes nest inside or continue along the flanks of longer shared cores.

## Choosing the right repository for your question

| Question you want to answer | Repository | Interface contract |
|---|---|---|
| Which individuals share measured segments, how are duplicate assays and holds resolved, and what pedigree arms or candidate intervals exist? | [genetic-networks](https://github.com/dgoldman0/genetic-networks) | Publishes immutable, checksummed releases (`checksums.tsv`) of historical people, measured links with source maps, documented relationships, and companion review tables. Consumers read pinned releases unchanged. |
| How do two to six individuals relate, which donor matches a target best, and what do reusable haplotype or ancestry-control models return on raw genotypes? | [genetic-network-discovery](https://github.com/dgoldman0/genetic-network-discovery) | Supplies reusable readers (`genetic_network`), local haplotype and copy models (`genetic_kinship`), and packed-panel and LOCO ancestry baselines (`adaptive_kinship`). Imported read-only through `pattern_atlas/adapters/discovery.py`. |
| Which competing haplotype copies sit at a locus, what alleles travel together on each copy, and which short population haplotypes sit inside or flank a copy? | **genetic-pattern-atlas** (this repository) | Defines the `schema: 1` pattern graph (`AtlasStore`), zero-dependency read-only CLI, and multi-scale builders that turn pinned upstream releases into verifiable pattern stores. |

Genetic Networks also maintains the [shared historical genotype bundle](https://github.com/dgoldman0/genetic-networks/blob/main/GENOTYPES.md) for each registered collection. Benchmark and catalog builds read the same verified `panel.npz` with its roster, marker map and merge record. The pattern store's `profiles.npz` holds inferred allele profiles. A new catalog changes the fitted patterns without rewriting the shared observations.

## What lives inside Genetic Pattern Atlas

1. **Canonical pattern-graph representation (`pattern_atlas.format`, `pattern_atlas.store`).** The five `schema: 1` record types, global biological-person and nuclear-family split isolation, cross-scale edge accounting, and deterministic serialization.
2. **Zero-dependency verification and querying (`pattern_atlas.cli`).** Standard-library commands (`verify`, `find`, `inspect`, `person`) that validate digests and graph invariants and answer locus, competing-copy, flanking-extension, and provenance queries on built stores.
3. **Multi-scale pattern builders (`pattern_atlas.builders`, `pattern_atlas.models.short_ld`).** Cohort eligibility, atomic family partitioning, core boundary selection, 0.5 cM short-LD template fitting, per-copy interior and flanking cross-scale edge construction, and held-out prediction calibration.
4. **Narrow upstream adapter (`pattern_atlas/adapters/discovery.py`).** Pins the atlas map, review classes, and reference marker eligibility rule while delegating registry screening, packed genotype I/O, $C$-copy quadrature EM, and LOCO ancestry baselines to the three Discovery packages.
5. **Audits and historical validation record (`audits/`, `studies/`).** Exploratory audits of production builds alongside the 16 frozen pre-production studies that set error budgets, controls, and design constraints.

## Current utility and operating boundaries

Empirical results across all 22 autosomes ([audits/AUTOSOMES.md](audits/AUTOSOMES.md)) and the 16 validation studies ([STUDIES.md](STUDIES.md)) show where the atlas delivers direct value and where companion tools or separate study designs take over:

- **Local along-chromosome pattern analysis is the atlas's primary domain.** Reconstructing competing copies inside 6–12 cM cores, predicting withheld alleles by combining long cores with interior 0.5 cM short-LD templates, and rescuing sparse core observations via per-copy flanking short-LD continuations all show measurable held-out lift above genome-wide ancestry controls.
- **Pairwise person matching and pedigree reconstruction belong upstream.** When the goal is ranking which individual matches another across dense multi-lineage hubs or assembling multi-generation pedigrees, pairwise and pedigree workflows in `genetic-network-discovery` and `genetic-networks` answer the person-level question directly.
- **Cross-chromosome association searches require dedicated ancestry-controlled designs.** Across chromosomes, genome-wide population structure drives strong raw co-occurrence among short haplotypes; testing whether specific pattern combinations predict distant chromosomes beyond ancestry belongs in targeted studies equipped with LOCO ancestry models and ancestry-stratified permutations.
- **Benchmark stores and descriptive catalogs stay separate.** Predictive evaluation reserves half of eligible IBD contributors for calibration and held-out testing (`reference`, `catalog`, `fit`, `discovery`, `evaluation`), ensuring patterns fitted from a person's genotypes are tested strictly on other individuals. Broader pattern coverage using all eligible standard-map contributors belongs in a separate descriptive catalog store with its own fit provenance; candidate counts appear in [audits/AUTOSOMES.md](audits/AUTOSOMES.md).
- **Map consistency governs interval ingestion.** Genetic distances are directly comparable within one genetic map (`grch37_1240k_std` in the current autosomal benchmark). Incorporating segments from alternate GRCh37 maps (`grch37_jewish_imputed`, `grch37_pacific_offset`, `grch37_armenia_offset`, `grch37_mediterranean_legacy`) proceeds via shared GRCh37 physical base-pair coordinates with both maps, marker coverage, and assay compatibility recorded explicitly.
- **Upstream curation owns identity and historical claims.** Biological individuals are counted once through `genetic_network.identity.Registry`, active holds and pair reviews evolve exclusively through `genetic-networks` releases, and attributing a reconstructed pattern to a specific ancestor, named migration, or genealogical pedigree draws on independent archaeological, historical, phased, or family evidence beyond the store.

## Core invariants enforced by every store

- **Biological-person and family-unit isolation.** Reconciled duplicate assays collapse to one primary biological representative, and parent–child or full-sibling units stay atomic within one split role (`reference`, `catalog`, `fit`, `discovery`, or `evaluation`).
- **Explicit competing hypotheses.** Pseudohaploid data leave phase open; the store preserves up to four fitted copy components under one `competing_set_id` so readers can inspect alternative allele profiles side by side.
- **Transparent coverage and abstention.** Supported observations (`supported: true`) stay distinct from low-coverage abstentions (`supported: false`), keeping unobserved stretches explicitly open for future sequencing.
- **Public, digest-pinned provenance.** Every build reads pinned public inputs (`GRCh37`, recorded map, file sizes, and SHA-256 digests) and writes self-verifying stores outside version control.
