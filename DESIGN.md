# Genetic Pattern Atlas Design

Which shorter stretches of DNA travel together on one chromosome copy? A haplotype is a pattern of alleles along a single chromosome copy. A short haplotype can occur inside several longer ones, and people who share a central stretch may match different groups—or diverge onto different chromosome copies—on either side. In sparse ancient DNA records, the observations that distinguish those longer haplotypes often come from different people.

Genetic Pattern Atlas addresses this by making **patterns themselves** first-class versioned vertices in a verifiable graph store (`schema: 1`; see [FORMAT.md](FORMAT.md)). Instead of collapsing matches into pairwise edges between people, the store links biological individuals to competing allele patterns, records how short population-scale haplotypes sit inside or flank multi-centimorgan IBD cores, and preserves boundary uncertainty, split provenance, and abstentions so predictive claims can be checked on held-out individuals.

Two foundational ambiguities drive the design: copy ambiguity among people at one locus, and phase/continuation ambiguity as we follow people along a chromosome.

## Three matches, two explanations

Suppose Alice, Bob, and Carol each match the other two across the same stretch of an autosome. Each person carries two chromosome copies. Even if every pair shared exactly one copy throughout, two distinct haplotype arrangements fit the same pairwise triangle:

| Person | One pattern common to all three | A different pattern for each pair |
|---|---|---|
| Alice | X and A | X and Y |
| Bob | X and B | X and Z |
| Carol | X and C | Y and Z |

Both arrangements yield identical pairwise coordinates and copy counts. Yet if Alice carries G on both copies at a marker unobserved in Bob and Carol, the first arrangement predicts G on the copy Bob and Carol share, whereas the second tells us about X and Y while leaving Z open.

Multi-contributor IBD clusters in real historical networks frequently contain three or more distinct chromosome copies sharing overlapping pairwise edges. In `pattern_atlas/models/haplotype.py`, each multi-cM core fits a general **$C$-copy mixture** (`C = 1..4`, up to 24 fit contributors), adding a new copy only when leave-one-contributor-out log-likelihood gain exceeds the copy penalty. Each fitted copy becomes its own sibling `PatternVertex` under a shared `competing_set_id`, linked by explicit `competing_copy` edges rather than averaged into one consensus.

## Which extensions travel together?

Imagine a person carrying the same short pattern X on both copies, with two distinguishable patterns on the left (A, B) and two on the right (C, D):

| Possible arrangement | One copy | Other copy |
|---|---|---|
| First (*cis* A–C) | A–X–C | B–X–D |
| Second (*trans* A–C) | A–X–D | B–X–C |

Both arrangements contain A–X, B–X, X–C, and X–D. Joining every pairwise overlap through X returns four longer paths when only two occur on the chromosome copies. Even perfect knowledge of the four flanking segments leaves the pairing open until observations across carriers (allowing for recombination switches) separate the alternatives—and when observations leave the pairing open, the store must keep the unextended alternative explicit.

The [pairing validation study](studies/flanks/README.md#when-can-a-confident-pairing-be-misleading) illustrated why unextended alternatives matter: when right-flank labels were randomized independently per simulated child, a model assuming consistent linkage still declared confident pairings in `51.4%` of four-child 16 cM trials. Similarly, the [neighboring-span study](studies/extent/README.md) showed that retaining central copy assignments lowered flanking prediction error by `1.19%` across 143 historical children while hard flank cutoffs discarded `25/41` true central carriers.

## Cross-scale integration: short-LD haplotypes meet multi-cM IBD cores

Short population-level haplotypes (`~0.5 cM`, fitted without IBD annotations on non-IBD catalog genomes) and multi-cM IBD cores (`6–12 cM`, fitted on IBD cluster contributors) capture different biological timescales:

- **Short-LD templates (`short_ld`)** capture local linkage disequilibrium across common variation and can be projected densely across all genomes, including low-coverage individuals outside any recorded IBD cluster.
- **Multi-copy IBD cores (`ibd_clade`)** capture longer, rarer shared transmissions that sharpen allele prediction and carrier discrimination well beyond genome-wide ancestry PCs.

The chr20–22 cross-scale pilot ([studies/cross_scale/README.md](studies/cross_scale/README.md)) showed that linking these two scales inside one leak-free store yields predictive information neither scale provides alone: flanking `short_ld` haplotypes rescued 50%-masked sparse cores (`0.7913` to `0.8182` same-network AUC), while copy-resolved IBD cores beat strict leave-one-1cM-block-out pairwise prediction on allele Brier (`0.092017` vs. `0.094053`). Diagnostics on those chr20–22 cores also revealed two failure modes that shaped the production `pattern_atlas` builders:

1. **Per-copy flanking edges.** Averaging flanking `short_ld` enrichment across all contributors of a mixed multi-copy cluster blurred distinct copy flanks. Production `pattern_atlas` computes `contains_scale`, `flank_short_ld_left`, and `flank_short_ld_right` edges per fitted copy vertex and emits `cross_scale_branch` edges where a flanking haplotype specifically distinguishes one copy from its siblings (`effect_size >= 0.15`).
2. **One-sided continuation gating.** A recombination breakpoint on one flank should never subtract from a strong core match. Continuation scoring adds `max(0, flank_left) + max(0, flank_right)` matched to each individual's top-scoring copy, so non-matching recombinant flanks contribute zero penalty.

## When a combination becomes a pattern across chromosomes

Across chromosomes, a compound local pattern (such as A–X–C vs. A–X–D) can co-occur with a distant pattern Y even when neither individual flank predicts Y alone. The [compound-structure simulation](studies/structures/README.md) and [starting-point study](studies/guidance/README.md) showed that comparing combinations jointly recovers such associations when present.

In historical ancient DNA, however, genome-wide population structure drives strong raw cross-chromosome co-occurrence. In the [chr20–22 dual-builder pilot](studies/atlas/README.md), `45/45` raw cross-chromosome `short_ld` pairs beat pooled prevalence (`+0.008736`), while out-of-chromosome ancestry PCs (`chr1–19` `PC1..PC10`) explained nearly four times as much (`+0.033849`), leaving `0/105` beyond-PCA survivors under PC-stratified permutations. Accordingly:

- Production evaluations always compare against **leave-one-chromosome-out (LOCO) observed-marker ridge PCA** (`lam = 0.01`, avoiding low-coverage shrinkage toward the origin) and Armijo-backtracked ridge logistic models (`pattern_atlas/models/baselines.py`).
- Cross-chromosome co-occurrence claims require explicit PC-stratified permutation calibration; co-occurrence across chromosomes and physical continuity along one chromosome remain strictly separate edge relations.

## Canonical `schema: 1` representation

`pattern_atlas` stores five deterministic, content-addressed record tables plus an optional deterministic `profiles.npz` array archive (full field definitions in [FORMAT.md](FORMAT.md)):

| Record | Role in the graph |
|---|---|
| `PersonRecord` | Binds each biological individual (`master_id`) and atomic nuclear-family unit (`family_unit`) to one global `split_role` (`reference`, `catalog`, `fit`, `discovery`, `evaluation`) and records any `fit_views` that consumed their genotypes. |
| `EvidenceBlock` | Immutable coordinate window (`build`, `map_id`, `chrom`, `start_cm`, `end_cm`), marker SHA-256 digest, pinned upstream release/panel identifiers, view name, and split role. |
| `PatternVertex` | Versioned pattern node (`short_ld`, `ibd_clade`, or future builders) with fit provenance (`fit_view`, `evidence_block_ids`), boundary intervals, `competing_set_id`, `copy_resolution`, and `profile_digest`. |
| `PersonPatternIncidence` | Weighted biological-person membership on a vertex and evidence block, carrying `llr`, `posterior_any`, optional 4-state copy posteriors, marker count, explicit `supported` flag, and `relation_class`. |
| `PatternEdge` | Typed same-scale (`competing_copy`, `contains`, `left_branch`, `right_branch`) or cross-scale (`contains_scale`, `flank_short_ld_left`, `flank_short_ld_right`, `cross_scale_branch`, `cross_chrom_cooccurrence`) edge with explicit `competing_alternatives`. |

### Anti-leakage and evidence accounting

- **Person- and family-level isolation rather than cross-scale prohibition.** Earlier prototypes isolated builders by blocking edges across views. `schema: 1` enforces isolation at the biological-person and nuclear-family level: every individual and parent–child/full-sibling unit belongs to exactly one global `split_role`, and no `discovery` or `evaluation` incidence may involve a person who contributed to the vertex's `fit_view`. This permits leak-free cross-scale edges between `ibd_clade` (`fit_view="ibd_clusters"`) and `short_ld` (`fit_view="non_ibd_catalog"`) vertices while mechanically rejecting leakage on `add_*`, `save()`, and `load()`.
- **Non-double-counting.** `AtlasStore.check_disjoint_evidence(vertex_ids)` surfaces any `EvidenceBlock` shared across multiple vertices so composite analyses never count the same markers twice.
- **Abstentions remain distinct from negatives.** Zero observed markers force `supported=False`, `llr=0.0`, and `posterior_any=None`. Missing coverage provides no evidence against carrying a pattern.

## Identity reconciliation and project separation

Two publications can assay the same museum specimen. Counting both records as separate carriers or splitting them across `fit` and `evaluation` would double-count evidence and leak the target genome. Before partitioning or estimating reference frequencies, `pattern_atlas/adapters/discovery.py` screens every roster through `genetic_network.identity.Registry` at a pinned `genetic-networks` collection checksum:

- Reconciled duplicate clusters retain only their designated `PRIMARY` representative, keeping all assays of one biological individual on the same side of every split.
- Pairs placed under review or hold are excluded completely from automatic inference, reference frequency estimation, and controls.
- Exact `genetic_id`/`master_id` links to the pinned registry are required; unmapped records fail screening rather than guessing identity.

All upstream release, registry, and genotype-panel access lives exclusively in `pattern_atlas/adapters/discovery.py`, leaving `genetic-networks` and `genetic-network-discovery` strictly read-only. See [SCOPE.md](SCOPE.md) for the complete repository boundary.

## Verification and evaluation standards

A pattern earns its place in the atlas only when held-out evaluation quantifies:

1. **Allele prediction accuracy:** Strict leave-one-1cM-block-out allele Brier score against reference frequencies, single consensus, and strongest pairwise contributor (`max_pair_loo`).
2. **Carrier discrimination:** Same-network and population AUC against LOCO `PC1..PC10`, single consensus, and strongest pairwise contributor, reporting both gains and losses alongside raw core counts.
3. **Cross-scale value:** Held-out recovery gain from copy-matched, one-sided gated flanking `short_ld` edges on sparse and full cores, reporting wins, ties, and losses individually.
4. **Byte-for-byte reproducibility:** Identical store files and manifests across independent repeat runs, verified offline by the zero-dependency `pattern-atlas verify` CLI.
