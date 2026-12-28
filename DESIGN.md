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

For each core, Genetic Kinship fits one to four components to observations from up to 24 contributors. Its `genetic_kinship.reconstruction.haplotype` model scores proposed splits by the gain in leave-one-contributor-out log likelihood after a penalty for complexity. Each fitted component becomes a sibling `PatternVertex` under one `competing_set_id`. The `competing_copy` edges let a reader compare alternative allele profiles. Inferring how many historical lineages carried them would require independent evidence.

## Which extensions travel together?

Imagine a person carrying the same short pattern X on both copies, with two distinguishable patterns on the left (A, B) and two on the right (C, D):

| Possible arrangement | One copy | Other copy |
|---|---|---|
| First (*cis* A–C) | A–X–C | B–X–D |
| Second (*trans* A–C) | A–X–D | B–X–C |

Both arrangements contain A–X, B–X, X–C, and X–D. Joining every pairwise overlap through X returns four longer paths when only two occur on the chromosome copies. Even perfect knowledge of the four flanking segments leaves the pairing open until observations across carriers (allowing for recombination switches) separate the alternatives—and when observations leave the pairing open, the store must keep the unextended alternative explicit.

The [pairing validation study](studies/flanks/README.md#when-can-a-confident-pairing-be-misleading) illustrated why unextended alternatives matter: when right-flank labels were randomized independently per simulated child, a model assuming consistent linkage still declared confident pairings in `51.4%` of four-child 16 cM trials. Similarly, the [neighboring-span study](studies/extent/README.md) showed that retaining central copy assignments lowered flanking prediction error by `1.19%` across 143 historical children while hard flank cutoffs discarded `25/41` true central carriers.

## Cross-scale integration: short-LD haplotypes meet multi-cM IBD cores

The atlas fits short templates of common variation in 0.5 centimorgan (cM) windows on the separate catalog sample. These patterns describe local linkage disequilibrium (LD). Regional screens for identity by descent (IBD) nominate longer cores of 6–12 cM where several people may share a chromosome segment. A short template inside a core can help predict an unobserved allele. One on a flank can help distinguish possible continuations.

The [chromosomes 20–22 pilot](studies/cross_scale/README.md) met four of six criteria. On 19 cores with half their markers masked, adding flanks improved mean same-network ranking from 0.7913 to 0.8182. The long-core model alone had slightly lower masked allele error than the blend. No flank passed the population permutation test and too few evaluation observations were available to test copy differentiation. The [22-autosome benchmark](audits/AUTOSOMES.md) extends the comparison to 230 evaluated cores. Its two design choices address ambiguity on the flanks.

1. **Per-copy flanking edges.** Averaging flanking `short_ld` enrichment across all contributors of a mixed multi-copy cluster blurred distinct copy flanks. Production `pattern_atlas` computes `contains_scale`, `flank_short_ld_left`, and `flank_short_ld_right` edges per fitted copy vertex and emits `cross_scale_branch` edges where a flanking haplotype specifically distinguishes one copy from its siblings (`effect_size >= 0.15`).
2. **One-sided continuation gating.** A recombination breakpoint on one flank should never subtract from a strong core match. Continuation scoring adds `max(0, flank_left) + max(0, flank_right)` matched to each individual's top-scoring copy, so non-matching recombinant flanks contribute zero penalty.

## When a combination becomes a pattern across chromosomes

Across chromosomes, a compound local pattern (such as A–X–C vs. A–X–D) can co-occur with a distant pattern Y even when neither individual flank predicts Y alone. The [compound-structure simulation](studies/structures/README.md) and [starting-point study](studies/guidance/README.md) showed that comparing combinations jointly recovers such associations when present.

In the [chromosomes 20–22 pilot](studies/atlas/README.md), all 45 short-pattern pairs improved on pooled prevalence. The average improvement from ancestry components estimated on chromosomes 1–19 was almost four times as large. After adjustment and permutation tests, none of the 45 pairs or 60 compound pairs passed. The 22-autosome build evaluates local patterns. It leaves a broader search across chromosomes open.

- For each target chromosome, `adaptive_kinship.baselines` fits ancestry principal components on reference observations from the other chromosomes and projects people by ridge regression on their observed markers. The atlas uses distance from the fitting group's centroid as a ranking baseline. A separate logistic fit on discovery observations calibrates the weights for the core and its flanks.
- A cross-chromosome search requires permutations within ancestry strata. Separate edge types distinguish co-occurrence across chromosomes from physical continuity along one chromosome.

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

- **Sample isolation.** Each person and parent–child or full-sibling unit belongs to one global `split_role`. A discovery or evaluation incidence cannot involve a person who contributed to the vertex's fit. An upstream screen can still have used that person's observations to nominate an interval.
- **Evidence accounting.** `AtlasStore.check_disjoint_evidence(vertex_ids)` identifies shared block identifiers. Analyses that combine different blocks must also check for overlapping markers, reused assays and common selection.
- **Abstentions remain distinct from negatives.** Zero observed markers force `supported=False`, `llr=0.0`, and `posterior_any=None`. Missing coverage provides no evidence against carrying a pattern.

## Identity reconciliation and project separation

Two publications can assay the same museum specimen. Counting both records as separate carriers or splitting them across `fit` and `evaluation` would double-count evidence and leak the target genome. Before partitioning or estimating reference frequencies, `pattern_atlas/adapters/discovery.py` screens every roster through `genetic_network.identity.Registry` at a pinned `genetic-networks` collection checksum:

- Reconciled duplicate clusters retain only their designated `PRIMARY` representative, keeping all assays of one biological individual on the same side of every split.
- Both people on an active identity hold are excluded from inference, reference frequency estimation and controls. The pair validation tier is a separate assessment.
- Exact `genetic_id`/`master_id` links to the pinned registry are required; unmapped records fail screening rather than guessing identity.

Discovery checks the regional record against the source measurement and keeps both spans. Only regional candidates on the standard map nominate cores in this benchmark. The complete measured graph and recorded relationships constrain sample allocation. See [SCOPE.md](SCOPE.md) for ownership and [GUIDE.md](GUIDE.md) for the eligibility rule.

## Verification and evaluation standards

The store preserves fitted hypotheses even where evaluation lacks support. Evaluate predictions on eligible cores and report the denominator for each comparison.

1. **Allele prediction accuracy.** Withhold one 1 cM block at a time and compare Brier scores against reference frequencies, single consensus and the best donor selected outside the block (`max_pair_loo`).
2. **Regional nomination retrieval.** Compare same-network ranking against ancestry components, single consensus and the strongest pairwise contributor. The comparison group can contain people who share the pattern.
3. **Cross-scale value.** Report wins, ties and losses when adding flanks to sparse and full cores.
4. **Reproducibility.** Verify each store against its manifest with `pattern-atlas verify` and compare the files and evaluation tables byte for byte across runs.
