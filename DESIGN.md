# Genetic Pattern Atlas Design

Which shorter stretches of DNA travel together on one chromosome copy? A haplotype is a pattern of alleles along a single chromosome copy. A short haplotype can sit inside several longer ones, and people who share the middle may diverge onto different chromosome copies or extensions on either side. In sparse ancient DNA records, the observations that distinguish those longer haplotypes often come from different people.

Genetic Pattern Atlas makes **genetic patterns themselves** first-class versioned vertices in a verifiable graph store (`schema: 1`; see [FORMAT.md](FORMAT.md)). Upstream [genetic-networks](https://github.com/dgoldman0/genetic-networks) and [genetic-network-discovery](https://github.com/dgoldman0/genetic-network-discovery) organize the **people** who carry shared DNA—reconciling identities, screening pairwise matches, and tracing pedigrees. This atlas builds the complementary **pattern graph**: linking biological individuals as evidence behind competing allele patterns, connecting short population-scale haplotypes to multi-centimorgan IBD cores, and preserving boundary uncertainty, split provenance, and abstentions so local pattern predictions can be checked on held-out observations.

Two foundational ambiguities guide the architecture: copy ambiguity among contributors at one locus, and continuation ambiguity along the flanks of a shared core.

## Three matches, two explanations

Suppose Alice, Bob, and Carol each match the other two across the same stretch of an autosome. Each person carries two chromosome copies. Even when every pair shares one copy throughout, two distinct haplotype arrangements fit the same pairwise triangle:

| Person | One pattern common to all three | A different pattern for each pair |
|---|---|---|
| Alice | X and A | X and Y |
| Bob | X and B | X and Z |
| Carol | X and C | Y and Z |

Both arrangements yield identical pairwise coordinates and copy counts. Yet if Alice carries G on both copies at a marker unobserved in Bob and Carol, the first arrangement predicts G on the copy Bob and Carol share, whereas the second informs X and Y while leaving Z open.

To keep competing arrangements explicit, Genetic Kinship (`genetic_kinship.reconstruction.haplotype`) fits one to four copy components from up to 24 contributors per core. The model adds a component whenever leave-one-contributor-out log-likelihood gain exceeds its complexity penalty, and each component becomes a sibling `PatternVertex` linked by `competing_copy` edges under one `competing_set_id`. Across the 61 evaluated multi-component cores in the [22-autosome benchmark](audits/AUTOSOMES.md), preserving competing copies lowered masked allele error by ~`7.3%` compared with a single consensus. Dense hubs carrying five or more distinct lineages remain candidates for pairwise donor inspection in Discovery or higher-multiplicity extensions, while attributing fitted components to specific historical lineages draws on independent family or phased evidence.

## Which extensions travel together?

Imagine a person carrying the same short pattern X on both copies, with two distinguishable patterns on the left (A, B) and two on the right (C, D):

| Possible arrangement | One copy | Other copy |
|---|---|---|
| First (*cis* A–C) | A–X–C | B–X–D |
| Second (*trans* A–C) | A–X–D | B–X–C |

Both arrangements contain A–X, B–X, X–C, and X–D. Joining every pairwise overlap through X yields four longer paths when only two exist on the chromosome copies. Even complete knowledge of all four shorter stretches leaves the pairing open until observations across carriers (allowing for recombination) separate the alternatives, and the store retains the unextended alternative explicitly whenever the flanks remain ambiguous.

The [pairing validation study](studies/flanks/README.md#when-can-a-confident-pairing-be-misleading) illustrated why explicit unextended alternatives matter: when right-flank labels were randomized independently per simulated child, a model assuming consistent linkage still declared confident pairings in `51.4%` of four-child 16 cM trials. Similarly, the [neighboring-span study](studies/extent/README.md) showed that retaining central copy assignments lowered flanking prediction error by `1.19%` across 143 historical children while hard continuation cutoffs discarded `25/41` true central carriers.

## Cross-scale integration: short-LD haplotypes meet multi-cM IBD cores

The atlas integrates two complementary biological scales inside one leak-free graph:

- **Short population haplotypes (`short_ld`):** 0.5 cM multi-marker templates (`K = 1..4`) fitted strictly on non-IBD `catalog` genomes. They capture local linkage disequilibrium across common variation and project across every genome in the panel, including sparse individuals outside any IBD cluster.
- **Copy-resolved multi-cM IBD cores (`ibd_clade`):** 6–12 cM cores seeded from regional IBD overlaps on `fit` genomes and resolved into 1–4 competing copy components.

Connecting these two scales supplies predictive and interpretive value beyond either scale alone. In the [22-autosome benchmark](audits/AUTOSOMES.md) (`2,152` long cores, `12,347` short templates across `3,389` windows, `43,190` cross-scale edges), blending copy-resolved cores with per-copy interior short-LD profiles (`65%` core / `35%` interior calibrated on `discovery`) lowered strict leave-one-1cM-block-out allele Brier error by ~`2.9%` over single consensus across `230` evaluated cores. That combined model outperformed the single-scale long model on `150/230` cores and matched the strongest individual pairwise donor (`0.09857` vs. `0.09867` mean Brier). Because interior short-LD profiles default to reference allele frequencies where a 0.5 cM window has sparse coverage, isolating pure haplotype-template lift from reference regularization remains an explicit follow-up check documented in [audits/AUTOSOMES.md](audits/AUTOSOMES.md).

Two architectural choices make cross-scale flanking links informative on sparse ancient genomes:

1. **Per-copy interior and flanking edges.** Computing `contains_scale`, `flank_short_ld_left`, and `flank_short_ld_right` per fitted copy component keeps each copy's flanking extensions distinct across mixed clusters. Where a flanking short haplotype separates one copy from its siblings (`effect_size >= 0.15`), the builder emits a `cross_scale_branch` edge listing the competing copy vertices.
2. **One-sided continuation gating.** A recombination breakpoint on one flank leaves an observed core match intact: continuation scoring adds `max(0, flank_left) + max(0, flank_right)` matched to the top-scoring copy, contributing positive support when a carrier extends into a flank and zero penalty when it recombines. Across the `230` evaluated autosomal cores, gated flanking continuation delivered its strongest gain on low-signal or sparse cores (`+0.0582` mean same-network AUC where baseline `< 0.85`, lifting 50%-masked cores overall from `0.8178` to `0.8377`), while strong cores (`>= 0.85`) stayed essentially flat.

## Discovery starting from short patterns

The [local population design](audits/POPULATION_DESIGN.md) specifies how to search all 22 autosomes for direct relationships among short patterns. It keeps the existing catalog as a fixed input. The search compares candidate extensions among individuals who match the interior pattern. An ordered combination can therefore enter the graph even when its ends rarely occur together in the full population. The analysis also considers pairs of low-frequency alleles independently of the common templates. A joint observation can span both parental copies, so these records keep phase open.

Each selected combination has its own vertex. It points to all its component patterns, including those without a direct pairwise link. Each person's evidence can be read from the underlying observations in the same row across the components. This permits a fresh count of complete matches, partial observations and missing evidence with no need to infer a longer pattern by following a path. The [input audit](audits/POPULATION_INPUTS.md) describes how the builder checks every template against its marker set. The [population report](audits/POPULATION.md) distinguishes catalog recurrence from the separate held-out test.

Because discovery and single-genome recognition have different error trade-offs, `pattern_atlas.models.recognition` scores frozen `rare_pair` clusters (`3,131` connected components), `short_ld` windows, and `local_combination` chains under a unified two-copy emission model that preserves single-allele partial evidence and bridges unobserved markers or windows. In the [pre-registered recognition audit](audits/RECOGNITION.md) on `1,853` held-out families, two-copy cluster recognition cut unsupervised masked rare-allele Brier error by `15.7%` against reference frequencies and recovered `+0.09` to `+0.14` per-chromosome regional AUC over binary conjunctions, while matched rare-marker controls showed that supervised regional classification and cold `4 Mb` heterozygous screening gains come primarily from the full `< 3%` rare transversion tier (`65,451` markers) and copy-aware single-SNP scoring rather than from `rare_pair` marker selection or `K <= 4` global templates.

## Local patterns vs. cross-chromosome associations

Across chromosomes, a compound local pattern (such as A–X–C vs. A–X–D) can in principle predict a distant pattern Y even when single flanks hide the signal, as explored in the [compound-structure](studies/structures/README.md) and [starting-point](studies/guidance/README.md) simulations. On historical ancient DNA in the [chromosomes 20–22 pilot](studies/atlas/README.md), genome-wide population structure accounted for almost four times more cross-chromosome predictability than raw short-pattern co-occurrence, and ancestry-adjusted permutation controls retained zero cross-chromosome survivors across 45 simple and 60 compound pairs.

Accordingly, the production autosomal atlas concentrates on **along-chromosome local structure** (competing copies, interior allele reconstruction, and *cis* flanking continuations), while keeping cross-chromosome co-occurrence explicitly typed (`cross_chrom_cooccurrence`) for dedicated future studies equipped with ancestry-stratified controls:

- For every target chromosome, `adaptive_kinship.baselines` fits leave-one-chromosome-out (LOCO) `PC1..PC10` strictly on `reference` observations from the other 21 autosomes and projects active individuals via observed-marker ridge regression (`lam = 0.01`), preserving scale across low-coverage genomes.
- Any future cross-chromosome study uses ancestry-stratified permutations and separates co-occurrence across chromosomes from physical continuity along one chromosome.

## Canonical `schema: 1` representation

`pattern_atlas` persists five deterministic, content-addressed record tables with optional allele profiles in `profiles.npz` and local observations in `projections.zip` (full specification in [FORMAT.md](FORMAT.md)):

| Record | Role in the graph |
|---|---|
| `PersonRecord` | Binds each biological individual (`master_id`) and atomic nuclear-family unit (`family_unit`) to one global `split_role` (`reference`, `catalog`, `fit`, `discovery`, `evaluation`) and records any `fit_views` that used their genotypes. |
| `EvidenceBlock` | Immutable coordinate window (`build`, `map_id`, `chrom`, `start_cm`, `end_cm`), marker SHA-256 digest, pinned upstream release/panel identifiers, view name, and split role. |
| `PatternVertex` | Versioned pattern node (`short_ld`, `ibd_clade`, `rare_pair` or `local_combination`) carrying fit provenance (`fit_view`, `evidence_block_ids`), boundary ranges, `competing_set_id`, `copy_resolution`, and `profile_digest`. |
| `PersonPatternIncidence` | Weighted biological-person observation on a vertex and evidence block, carrying `llr`, `posterior_any`, optional 4-state copy posteriors, marker count, explicit `supported` flag, and `relation_class`. |
| `PatternEdge` | Typed same-scale (`competing_copy`, `contains`, `local_cooccurrence`, `overlaps`, `left_branch`, `right_branch`) or cross-scale (`contains_scale`, `flank_short_ld_left`, `flank_short_ld_right`, `cross_scale_branch`, `cross_chrom_cooccurrence`) relationship with explicit `competing_alternatives`. |

### Provenance, isolation, and evidence accounting

- **Person- and family-level split isolation.** Every biological individual and parent–child or full-sibling unit belongs to one global `split_role`, enabling leak-free cross-scale edges between `ibd_clade` (`fit_view="ibd_clusters"`) and `short_ld` (`fit_view="non_ibd_catalog"`) while keeping fit contributors strictly disjoint from `discovery` and `evaluation` incidences.
- **Benchmark splits vs. descriptive catalogs.** Evaluation builds reserve half of eligible IBD contributors for calibration and testing (`2,156` raw fit candidates in `atlas-autosomes-v1`). Building a broader descriptive inventory using all eligible contributors (`5,225`–`5,368` candidate cores counted in [audits/AUTOSOMES.md](audits/AUTOSOMES.md)) uses a separate store with its own fit provenance so descriptive coverage and held-out prediction stay strictly separated.
- **Disjoint-evidence checks.** `AtlasStore.check_disjoint_evidence(vertex_ids)` flags shared `EvidenceBlock` IDs; multi-vertex analyses also inspect overlapping markers, reused assays, and upstream selection provenance.
- **Explicit abstentions.** Zero observed markers set `supported=False`, `llr=0.0`, and `posterior_any=None`, recording missing coverage explicitly as unobserved.

## Identity reconciliation and upstream separation

Two publications can assay the same museum specimen. Before partitioning or reference estimation, [pattern_atlas/adapters/discovery.py](pattern_atlas/adapters/discovery.py) screens every roster through `genetic_network.intervals.IntervalRelease` and `genetic_network.identity.Registry` at a pinned `genetic-networks` collection digest:

- Reconciled duplicate clusters retain one `PRIMARY` representative so every assay of a biological individual stays on the same side of every split.
- Active identity holds keep both endpoints outside inference, reference frequencies, and controls; exact `genetic_id`/`master_id` links to the pinned registry are verified before use.
- Discovery pairs each regional candidate record with its underlying measured link, preserves source maps, and restricts genetic-coordinate matching to one shared map (`grch37_1240k_std` in the current benchmark) while using the full measured graph and documented relationships to constrain sample splits.

## Verification and evaluation standards

The store preserves every fitted pattern vertex while held-out evaluation reports denominators, baselines, and label provenance explicitly ([audits/AUTOSOMES.md](audits/AUTOSOMES.md)):

1. **Withheld allele prediction.** Leave-one-1cM-block-out Brier score comparing reference frequencies, single consensus, strongest individual donor (`max_pair_loo`), multi-copy mixture, and the discovery-calibrated interior `short_ld` blend—testing local allele reconstruction directly on held-out genotypes.
2. **Regional nomination retrieval.** Same-network ranking AUC against LOCO `PC1..PC10`, single consensus, and strongest pairwise donor. Because regional evaluation labels come primarily from broad screening windows (`228/295` baseline candidates and `6/295` half-core measured overlaps across `53` individuals in `atlas-autosomes-v1`), these scores measure retrieval of screened regional nominations; pairwise person screening in Discovery remains the direct tool for person-to-person kinship ranking.
3. **Cross-scale flanking rescue.** Wins, ties, losses, and stratified AUC changes across sparse and full cores when adding copy-matched gated flanking `short_ld` templates.
4. **Byte-for-byte reproducibility.** Manifest verification via zero-dependency `pattern-atlas verify` and byte-identical comparison of all store files and evaluation tables across repeat builds.
