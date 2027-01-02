# Research index for the pattern catalog

Each audit below records its design, controls, numerical outputs, and decisions. Earlier development experiments live in the [16 sealed validation studies](../STUDIES.md), and exact bundle pins and replay instructions live in [OPERATIONS.md](../OPERATIONS.md).

## Single-chromosome prediction, copy resolution, and selection controls

| Topic | Reports and designs |
|---|---|
| Catalog inputs, marker-grid repair, and 22-autosome descriptive survey | [POPULATION_INPUTS.md](POPULATION_INPUTS.md), [POPULATION.md](POPULATION.md), and [refit.json](refit.json) |
| Multi-scale withheld-allele prediction and two-copy recognition | [AUTOSOMES.md](AUTOSOMES.md) and [RECOGNITION.md](RECOGNITION.md) |
| Genome-wide compact predictive cores (`mini-Y`), branched lineage families, and ancient diploid copy placement | [MINI_Y_FAMILIES.md](MINI_Y_FAMILIES.md) ([design](MINI_Y_FAMILIES_DESIGN.md), [summary](mini_y_families.json)), [MINI_Y_SURVEY.md](MINI_Y_SURVEY.md), and [MINI_Y_DIPLOID.md](MINI_Y_DIPLOID.md) |
| Prediction and competition among existing branches in the Akbari captures | [AKBARI_BRANCHES.md](AKBARI_BRANCHES.md) ([design](AKBARI_BRANCHES_DESIGN.md), [decisions](akbari_branches.tsv)) |
| Full-genome Akbari transfer of Tier 1 rare/mixed cores, Tier 2A nested subclades, and partial-map Tier 2B branches | [AKBARI_FAMILIES.md](AKBARI_FAMILIES.md) ([design](AKBARI_FAMILIES_DESIGN.md), [partial branches](akbari_partial_branches.tsv)) |
| Genome-wide native-map transversion and `partial`-UDG transition densification across `71` replicated branched loci | [BRANCH_DENSIFICATION.md](BRANCH_DENSIFICATION.md) ([design](BRANCH_DENSIFICATION_DESIGN.md), [loci](branch_densification_loci.tsv)) |
| Reverse-direction Akbari-to-Atlas discovery (`30` novel branched loci, `503` novel core intervals) and Track 5 ancient-only Phase 3 audit | [AKBARI_DISCOVERY.md](AKBARI_DISCOVERY.md) ([design](AKBARI_DISCOVERY_DESIGN.md), [novel branches](akbari_novel_branches.tsv), [Track 5 audit](ancient_only_haplotypes.tsv)) |
| Pattern-family taxonomy, catalog unification, and transition-aware `1000` Genomes Phase 3 alignment across `71` densified and `30` novel loci | [FAMILY_TAXONOMY.md](FAMILY_TAXONOMY.md) ([design](FAMILY_TAXONOMY_DESIGN.md), [loci](family_taxonomy_loci.tsv), [core links](family_core_links.tsv)) |
| Combined densification and copy-gated close-kin sparse recognition benchmark (`33` loci, `887` evaluated kin individuals, three-layer protocol) | [INTEGRATED_RECOGNITION.md](INTEGRATED_RECOGNITION.md) ([design](INTEGRATED_RECOGNITION_DESIGN.md), [summary](integrated_recognition_summary.tsv), [loci](integrated_recognition_loci.tsv)) |
| Deep pattern-biography pilot on four flagship resolved targets (`1-ba496115`, `20-61833610`/`20-3f91f318`, `1-f7a37959`, `core_d2aa7ce1340d6ebdfc98`) | [FLAGSHIP_BIOGRAPHIES.md](FLAGSHIP_BIOGRAPHIES.md) ([design](FLAGSHIP_BIOGRAPHIES_DESIGN.md), [chronology](flagship_chronology.tsv), [haplotypes](flagship_haplotypes.tsv)) |
| Tier A evolutionary-order rooting and closed family biographies (`30` Tier A Stage D loci + `2` continuity companions; EPO/archaic rooting, intermediate classification, Holocene tests) | [EVOLUTIONARY_BIOGRAPHIES.md](EVOLUTIONARY_BIOGRAPHIES.md) ([design](EVOLUTIONARY_BIOGRAPHIES_DESIGN.md), [closure table](evolutionary_biographies_summary.tsv), [haplotypes](evolutionary_biographies_haplotypes.tsv), [chronology](evolutionary_biographies_chronology.tsv)) |
| Empirical `mini-Y` vs. `mini-X` haplotype regime calibration against real human `chrX` (`52` anciently replicated hemizygous `chrX` branched families, phasing-error parity, and matched autosomal controls across all `71` Stage D loci) | [MINI_X_CALIBRATION.md](MINI_X_CALIBRATION.md) ([design](MINI_X_CALIBRATION_DESIGN.md), [summary](mini_x_calibration.json), [autosomal loci](mini_x_autosomal_loci.tsv), [chrX branches](mini_x_chrx_branches.tsv), [matched windows](mini_x_matched_windows.tsv)) |
| Complete `101`-family autosomal historical biographies (`+ 1` continuity companion; Stage E `±100 kb` transition densification, canonical `DEFINITIONS.md` regimes, EPO/archaic rooting, stratified spatiotemporal divergence, exact ancient-to-modern survival, and RefSeq gene/sweep context) | [HISTORICAL_BIOGRAPHIES.md](HISTORICAL_BIOGRAPHIES.md) ([design](HISTORICAL_BIOGRAPHIES_DESIGN.md), [summary](historical_biographies.json), [catalog](historical_biographies_catalog.tsv), [spatiotemporal](historical_biographies_spatiotemporal.tsv), [survival](historical_biographies_survival.tsv)) |
| Targeted autosomal recombination-trough search (`6,820` `< 0.10 cM/Mb` troughs, combined TV + `partial`-UDG Ti at `reserve_spent = 0`; `1,151` `Role 2`-replicated branched families, `200` HWE-clean `mini-Y` near-limit islands across `21` autosomes, `98` clonal nested chains) | [MINI_Y_TROUGH_SEARCH.md](MINI_Y_TROUGH_SEARCH.md) ([design](MINI_Y_TROUGH_SEARCH_DESIGN.md), [summary](mini_y_trough_search.json), [all trough loci](mini_y_trough_loci.tsv), [mini-Y and near-misses](mini_y_trough_candidates.tsv)) |
| Unified measured Recombination Cohesion Scale (`1,305` scored families: `101 + 1` wide catalog, `1,151` compact troughs, `52` `chrX` anchors; empirical `chrX` and autosomal-background percentiles plus manifest-pinned `SupplementCatalog` sidecar with direct `vertex`, `rare_cluster`, and `mini_y_core` annotations) | [recombination_cohesion_scale.tsv](recombination_cohesion_scale.tsv), [store links](recombination_cohesion_store_links.tsv), [recombination_cohesion_supplement.json](recombination_cohesion_supplement.json), [builder & verifier](build_cohesion_scale.py), and [DEFINITIONS.md](../DEFINITIONS.md#2-recombination-cohesion-scale-and-calibrated-regime-bands) |
| Autosomal pattern-coherence QC forensics across all `9,371` Akbari captures (Track 6) | [AKBARI_COHERENCE.md](AKBARI_COHERENCE.md) ([design](AKBARI_COHERENCE_DESIGN.md), [flags](akbari_coherence_flags.tsv)) |
| Copy-constrained close-kin sparsity repair, trio controls, and Karasuk-3 diploid phasing | [KIN_REPAIR.md](KIN_REPAIR.md) ([design](KIN_REPAIR_DESIGN.md)) and [DIPLOID_KIN_PHASING.md](DIPLOID_KIN_PHASING.md) |
| Akbari first-degree pedigree resolution, UDG transition calibration, `KIN_REPAIR` replication, and Mendelian branch co-segregation | [AKBARI_KIN_PHASING.md](AKBARI_KIN_PHASING.md) ([design](AKBARI_KIN_PHASING_DESIGN.md), [trios](akbari_pedigree_summary.tsv), [transmissions](akbari_branch_transmissions.tsv)) |
| Archaic hominin and ancestral outgroup classification, companion discovery, and trajectories | [ARCHAIC.md](ARCHAIC.md) ([design](ARCHAIC_DESIGN.md)), [ARCHAIC_TRAJECTORIES.md](ARCHAIC_TRAJECTORIES.md), and [archaic_supplement.json](archaic_supplement.json) |
| Gene overlap, biological pathways, and recurrence of archaic-associated patterns in later burials | [ARCHAIC_RETENTION.md](ARCHAIC_RETENTION.md) ([design](ARCHAIC_RETENTION_DESIGN.md)) |
| Cis hitchhiking, phase-pinning, recombination controls, and sweep tests | [SWEEPS.md](SWEEPS.md) ([design](SWEEPS_DESIGN.md)) |

## Temporal persistence, turnover, and directional dynamics

Start with the [pattern-centered research plan](PATTERN_QUESTIONS.md) and the [cumulative history graph](../HISTORY.md), or browse the [interactive pattern biographies](pattern_lives.html) and [topology viewer](topology.html).

| Topic | Reports and designs |
|---|---|
| Lifespans, millennial branch longevity, and constituent replacement horizons | [BIOGRAPHIES.md](BIOGRAPHIES.md), [AUTOSOMAL_BRANCHES.md](AUTOSOMAL_BRANCHES.md) ([design](AUTOSOMAL_BRANCHES_DESIGN.md)), and [IDENTITY_HORIZON.md](IDENTITY_HORIZON.md) ([design](IDENTITY_HORIZON_DESIGN.md)) |
| Dated branch configurations, forward and backward prediction, and extensions tested in reserved families | [BRANCH_HISTORIES.md](BRANCH_HISTORIES.md) ([design](BRANCH_HISTORIES_DESIGN.md), [copies](branch_history_copies.tsv), [extensions](branch_history_extensions.tsv)) |
| Intermediate and extended forms on individual chromosomes, including pairs in the same ancient genome | [BRANCH_CONFIGURATIONS.md](BRANCH_CONFIGURATIONS.md) ([design](BRANCH_CONFIGURATIONS_DESIGN.md), [copies](configuration_copies.tsv), [marker tests](configuration_markers.tsv)) |
| Cross-period association transfer, population replacement stress tests, and overlapping groups | [CONCORDANCE.md](CONCORDANCE.md), [CONCORDANCE_STRESS.md](CONCORDANCE_STRESS.md), and [OVERLAP.md](OVERLAP.md) |
| Backward modern-anchored searches, forward-vs.-backward retrodiction, and sampling limits | [MODERN_BACKWARD.md](MODERN_BACKWARD.md), [RETRODICTION.md](RETRODICTION.md) ([design](RETRODICTION_DESIGN.md)), and [sampling boundaries](PATTERN_QUESTIONS.md#what-a-backward-search-can-miss) |
| Prospective modularity, partner reuse, and nested predictive sub-modules | [MODULARITY_FATE.md](MODULARITY_FATE.md) ([design](MODULARITY_FATE_DESIGN.md)) and [INTERNAL_PATTERNS.md](INTERNAL_PATTERNS.md) |

## Multi-chromosome structure across families and populations

| Topic | Reports and designs |
|---|---|
| Empirical multi-chromosome biographies and `S0`–`S5` biological/social persistence scale | [PATTERN_LIVES.md](PATTERN_LIVES.md) and [PERSISTENCE_SCALE.md](PERSISTENCE_SCALE.md) ([design](PERSISTENCE_SCALE_DESIGN.md)) |
| Three-chromosome mini-Y recurrence and degree-controlled formation nulls | [MINI_Y.md](MINI_Y.md) and [MINI_Y_FORMATION.md](MINI_Y_FORMATION.md) |
| Competing evolutionary history benchmarks and empirical ancient-archive tracking | [EVOLUTION_BENCHMARK.md](EVOLUTION_BENCHMARK.md) and [EVOLUTION.md](EVOLUTION.md) ([design](EVOLUTION_DESIGN.md)) |
| Self-nesting hierarchies, four-chromosome topology, and weighted hypergraphs | [HIERARCHICAL.md](HIERARCHICAL.md) ([design](HIERARCHICAL_DESIGN.md)), [TOPOLOGY.md](TOPOLOGY.md), and [HYPERGRAPH.md](HYPERGRAPH.md) ([design](HYPERGRAPH_DESIGN.md)) |

See the [research plan](PATTERN_QUESTIONS.md#deferred-research-decision--continuous-pattern-differentiation) for the trigger conditions governing deferred work on continuous pattern differentiation.
