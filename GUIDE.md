# Genetic Pattern Atlas Guide

This guide covers the core workflows for Genetic Pattern Atlas: deciding which questions belong in the pattern store versus upstream person networks, verifying and querying a `schema: 1` store with the zero-dependency CLI, reading competing copies and flanking extensions accurately, and running reproducible builds from pinned public inputs.

## 1. Match your question to the right tool

Genetic Pattern Atlas is **pattern-centric**; upstream [genetic-networks](https://github.com/dgoldman0/genetic-networks) and [genetic-network-discovery](https://github.com/dgoldman0/genetic-network-discovery) are **person-centric**. Choosing the right entry point gives you the strongest signal directly:

- **Use Genetic Pattern Atlas when asking about loci and haplotypes:** which competing chromosome copies occupy a 6–12 cM locus, what alleles co-travel along each copy (for predicting withheld or missing markers), and which 0.5 cM population haplotypes nest inside (`contains_scale`) or branch off the flanks (`flank_short_ld_*`, `cross_scale_branch`) of a specific copy—especially when rescuing sparse observations.
- **Use `genetic-networks` and `genetic-network-discovery` when asking about people and pedigrees:** who shares measured IBD segments with whom, ranking closest pairwise donors inside dense hubs, reconciling specimen identities or holds, and reconstructing multi-generation family trees.

### Bringing known person relationships into a pattern-centered atlas

When pairing read-only pedigrees and measured IBD segments from `genetic-networks` with `Genetic Pattern Atlas` ([audits/PERSISTENCE_SCALE.md](audits/PERSISTENCE_SCALE.md)), match each individual's registry `master_id` through the [person query](#5-look-up-biological-person-provenance), keep repeated assays grouped, and account for connected family units before counting independent observations. Known relationships play two distinct roles depending on physical linkage:

- **Single-chromosome (`cis`) observational lens and copy anchor:** Because linked alleles travel on one physical copy, relatives sharing a segment supply overlapping observations of that same copy. Inspect `competing_vertices` and their distinguishing markers alongside family evidence to counter sparse coverage, test whether alleles sit on one parental copy or split across maternal and paternal copies, and separate physical inheritance (`S0_copy`, staying coherent across kin buried at different sites) from shared cemetery background (`S4`).
- **Multi-chromosome (`trans`) calibration ruler and boundary detector:** Across unlinked chromosomes, independent assortment shuffles constituents every generation. Evaluate every constituent on the same individuals and periods, separating individuals who carry both parts from families whose members carry different parts. Pooling a parent's children recovers more of a sparsely sequenced parent's carried parts through passive Mendelian segregation (a lift also shown by matched uncorrelated chromosome sets), without creating family-level cohesion beyond shared ancestry. Contrasting related lineages against unrelated cemetery and regional peers instead pins the social scale where an unlinked constellation actually persists—across a broad regional population (`S5_population`), inside a marriage-bounded community (`S4_community`), or transiently inside incoming lineages within a transitioning settlement before intermarriage blends them.
- **Evidence boundary:** Treat known person relationships as observational leverage and scale calibration—never as independent support that separate loci co-evolved or travel together.

For questions about a pattern through time—including comparing a nested subgroup against its enclosing patterns on the same withheld markers and families—use [the `history` command](HISTORY.md#build-and-query). A catalog vertex can belong to several overlapping patterns, and `history` retrieves their dated assessments, source records, and proposed relationships across studies.

## 2. Verify a store before reading it

Every `AtlasStore` directory carries a `manifest.json` pinning exact byte sizes, row counts, and SHA-256 digests for the five record files and any binary archives. Verification runs strictly on the Python 3.10+ standard library.

```sh
pattern-atlas verify path/to/store
pattern-atlas verify path/to/store --json
```

`verify` checks:
- Exact byte size and SHA-256 digest of every listed file (including `profiles.npz` when present) and exact row counts across all five JSONL.gz tables. The local catalog also reports the stored profile count and scans all projection scores for consistent support. Older stores report zero loaded profiles during standard-library verification.
- Global biological-person uniqueness (`person_id`) and nuclear-family split atomicity (`family_unit`).
- Strict isolation between fit cohorts (`reference`, `catalog`, `fit`) and held-out cohorts (`discovery`, `evaluation`).
- Abstention consistency (`n_obs_markers == 0` requires `supported: false` and `llr: 0.0`).

Exit code `0` means the file and graph checks passed. Numerical loads also compare the marker grid of each fitted profile with its evidence block. Use the [corrected catalog](audits/POPULATION_INPUTS.md) for analyses that read short-template arrays.

## 3. Search patterns by genomic locus or builder

Query vertices by chromosome, genetic interval (in centimorgans on the store's pinned map), builder, or vertex kind:

```sh
# Multi-cM IBD cores on chromosome 20 between 10 and 35 cM
pattern-atlas find path/to/store --chrom 20 --start-cm 10 --end-cm 35 --builder ibd_clade

# 0.5 cM short-LD haplotypes across chromosome 22
pattern-atlas find path/to/store --chrom 22 --builder short_ld --limit 100

# Filter a descriptive catalog down to strictly clean, standard-map multi-person cores
pattern-atlas find path/to/catalog_store --chrom 20 --builder ibd_clade --strict-standard

# Inspect a specific source map or contributor tier inside a descriptive catalog
pattern-atlas find path/to/catalog_store --builder ibd_clade --source-map grch37_pacific_offset
pattern-atlas find path/to/catalog_store --builder ibd_clade --core-tier multi_ge3 --max-review-tier none --exclude-exploratory
```

Query-time strictness flags narrow a broad descriptive catalog without rebuilding the store:

| Flag | Effect |
|---|---|
| `--core-tier {multi_ge3,pair_2}` | Selects Pass-1 multi-contributor clusters (`>= 3` people) or non-interfering Pass-2 measured two-person segments. |
| `--max-review-tier <tier>` | Bounds the review mix of contributors behind each pattern (`none`, `pass`, `lineage_unknown`, `damage_unknown`, `provisional_pass`, `damage_recorded`). |
| `--source-map <map_id>` | Restricts results to patterns backed by one GRCh37 source map. |
| `--exclude-exploratory`, `--exclude-alt-map` | Omits exploratory `jewish-exploratory` patterns or physically projected alternate-map patterns. |
| `--strict-standard` | Combines `multi_ge3`, `max_review_tier <= pass`, standard map only, and non-exploratory in one switch. |

Output columns:

| Column | Meaning |
|---|---|
| `vertex_id` | Deterministic content-addressed pattern identifier (`vtx_...`) |
| `builder` | Producing builder (`ibd_clade`, `short_ld`, etc.) |
| `kind` | Vertex scale (`core_segment`, `local_haplotype`, `branch_extension`, ...) |
| `chrom`, `start_cm`, `end_cm` | Genetic coordinates (`.` for multi-chromosome vertices) |
| `n_fit`, `eff_mass` | Fit-cohort contributor count and effective weight |
| `competing_set` | Shared `cset_...` grouping mutually competing copies or templates at this locus |

`find` and `inspect` verify file digests by default while skipping full incidence parsing. Pass `--no-verify` only on already-verified local copies during rapid interactive exploration.

### Query local patterns and their evidence

Start with the type of pattern or a region. The following queries use the full catalog at its stable path. Record the digest of `store/manifest.json` with any results that need to be reproduced. All commands also work as `python3 -BS -m pattern_atlas.cli` in the source checkout.

```sh
STORE=work/archives/atlas-catalog/store
pattern-atlas find "$STORE" --builder rare_pair --chrom 12
pattern-atlas find "$STORE" --builder local_combination --min-parts 3
pattern-atlas inspect "$STORE" --vertex vtx_a1e3c82564d74155 --relation contains
pattern-atlas observations "$STORE" --vertex vtx_a1e3c82564d74155 --role catalog --all --limit 0
```

On chromosome 12 between 88 and 89.5 centimorgans, this three-part combination has 24 matches among 415 catalog representatives who match the middle and have usable observations on both sides. The last command returns one JSON record per catalog representative. Count rows with `in_comparison` true to recover 415 and rows with `match` true to recover 24. The [population report](audits/POPULATION.md) explains the comparison and the limits of this result.

By default `observations` returns up to 25 matching people. Use `--all` for nonmatches and abstentions too, `--limit 0` to read every qualifying row or `--person-id` to see one participant's evidence regardless of support. Template scores are mixture weights. An observed allele pair has a binary score. A missing score leaves the match unknown. Reference and long-core fitting rows can be inspected separately, and only `--role catalog` reproduces local discovery.

Inspect a component directly to see its `local_cooccurrence` links. A combination points to all its parts, even if no pair received a direct link. Two allele pairs with an `overlaps` link share a marker. This link records evidence reuse only. Local patterns inherit the catalog's broad review tier, so `--strict-standard` will exclude them.

### Query the mini-Y survey

The [survey](audits/MINI_Y_SURVEY.md) admits a local allele pattern when the other positions predict each hidden allele in separate ancient families. Use the full catalog with the companion report and tables in `audits/`. The first command lists 21 new definitions that also have support on phased modern chromosomes. The second looks for any admitted definition that overlaps the given inclusive GRCh37 interval. The last two inspect a definition and one of the original two-marker leads.

```sh
STORE=work/archives/atlas-catalog/store
REPORT=audits/mini_y_survey.json
pattern-atlas cores "$STORE" "$REPORT" --novel --phased
pattern-atlas cores "$STORE" "$REPORT" --chrom 1 --start-bp 19690000 --end-bp 19740000
pattern-atlas cores "$STORE" "$REPORT" --id core_373e0cfa98dde605a166
pattern-atlas cores "$STORE" "$REPORT" --id rcl_17fa7136388c8a21
```

`novel` excludes marker sets contained within either earlier catalog. A phase value of `NA` means that one or more positions could not be aligned in the modern panel. A strict call requires strong model support and can lack measurements. An exact observation requires the proposed allele at every position in one person. The ancient assay can sample either parental chromosome at each position.

Add `--evidence "$EVIDENCE"` to either lookup to read the [archived tests](audits/MINI_Y_SURVEY_REPRODUCE.md#recover-the-detailed-evidence). For a pair this returns the proposed extensions and their individual results. For a core it returns the hidden-marker comparisons and any local trees. To inspect a candidate outside the supplement, supply its chromosome as well. For example, the following candidate has a replicated modern split and only one ancient carrier with both tags observed.

```sh
pattern-atlas cores "$STORE" "$REPORT" --chrom 1 --id core_e495f1e545b4446ce50e --evidence "$EVIDENCE"
```

Use the [diploid archive](audits/MINI_Y_DIPLOID_REPRODUCE.md#recover-the-observations) to see which exact patterns the ancient genotypes place on a single copy. The first example retrieves the chromosome 8 core observed at Buffa. The second retrieves a proposed extension from the [two-marker leads](audits/mini_y_diploid_pairs.tsv). The third shows a paternal assignment of one state of a modern branch.

```sh
pattern-atlas cores "$STORE" "$REPORT" --id core_e7d3be93c41f90cc7e92 --diploid "$DIPLOID"
pattern-atlas cores "$STORE" "$REPORT" --chrom 7 --id core_da16e305f109c0809c19 --diploid "$DIPLOID" --evidence "$EVIDENCE"
pattern-atlas cores "$STORE" "$REPORT" --chrom 20 --id core_6d728ebe088d24c80851 --diploid "$DIPLOID"
```

Within `diploid.core`, direct, read-based and ambiguous counts use one representative per connected group. Family transmissions and imputed copies can overlap those observations. In `diploid.splits`, each four-element list follows the order 00, 01, 10, 11 after orienting both markers. A person can admit more than one possible assignment. Use `old_corrected` for the [corrected historical counts](audits/MINI_Y_DIPLOID.md#correction-to-the-earlier-historical-counts). The earlier ledger remains available as `old_recorded`. The Python equivalent is `survey.inspect(key, chrom=chrom, diploid=folder)` with a `Path` to the archive.

In Python, `CoreCatalog(Catalog.open(store), report).graph()` builds a separate [history graph](HISTORY.md) from the two paths. Import `CoreCatalog` from `pattern_atlas.cores` and `Catalog` from `pattern_atlas.history`. The graph includes 47 marker states and 46 timelines with exact observations. Each timeline records the earliest and latest sample mean dates. Intermediate years remain unassigned and the graph contains no proposed ancestors.

## 4. Inspect competing copies and cross-scale edges

Inspect one vertex alongside its sibling copies and incident edges in JSON:

```sh
pattern-atlas inspect path/to/store --vertex vtx_...
pattern-atlas inspect path/to/store --vertex vtx_... --relation flank_short_ld_right
pattern-atlas inspect path/to/store --vertex vtx_... --relation cross_scale_branch
```

The JSON payload contains five coordinated views:

1. **`vertex`**: Interval coordinates, `copy_resolution` (`unresolved_pseudohaploid`, `multi_copy_mixture`, or `phased`), `evidence_block_ids`, `profile_digest`, and fit metadata (`core_index`, `copy_index`, `n_copies`, `loco_gain`, plus catalog strictness fields `core_tier`, `max_review_tier`, `review_counts`, `source_maps`, `source_layers`, `has_provisional`, `has_alt_map`, and `has_exploratory`).
2. **`evidence_blocks`**: Full `EvidenceBlock` records referenced by the vertex, including marker digests and catalog block provenance (`supports`, `source_maps`, `orig_bp_span`, and physical-projection marker digests).
3. **`competing_vertices`**: All sibling `vertex_id`s sharing the same `competing_set_id`. Each core resolves up to four fitted components describing competing local allele profiles while keeping physical phase open.
4. **`edges`**: Incident relationships sorted by `|effect_size|`:
   - `competing_copy`: Connects alternative copies inside the same core and records the leave-one-contributor-out log-likelihood gain (`loco_gain`) over a single consensus.
   - `contains_scale`: Interior 0.5 cM `short_ld` haplotypes enriched among this copy's fit contributors relative to the held-out `reference` background.
   - `flank_short_ld_left` / `flank_short_ld_right`: Non-IBD 0.5 cM `short_ld` haplotypes within 6 cM on either flank enriched among this copy's fit contributors.
   - `cross_scale_branch`: Flanking `short_ld` haplotypes that differentiate one copy from its siblings in a multi-copy core (`effect_size >= 0.15`), naming the competing copy vertices in `competing_alternatives`.
5. **`total_edges`**: Complete incident edge count before `--limit` truncation.

## 5. Look up biological-person provenance

Use `person` to inspect which long-core vertices a biological individual (`master_id` from `genetic-networks`) contributed to or scored against:

```sh
pattern-atlas person path/to/store --person-id M12345
pattern-atlas person path/to/store --person-id M12345 --include-unsupported
```

Read three fields together when interpreting person rows:

- **`split_role`**: Separates `fit` contributors (who informed the vertex profile) from held-out `discovery` and `evaluation` observations. In a benchmark store, `discovery` and `evaluation` rows reflect supported regional nominations matched to their highest-scoring component; treat them as pattern scores and provenance records, while consulting upstream `genetic-networks` and family records to establish inheritance.
- **`supported` and `n_obs`**: Low marker coverage records `supported = 0` (`posterior_any = .`, `llr = 0.0`), explicitly flagging missing data while leaving carriage open.
- **`relation_class`**: Distinguishes `fit_contributor`, `same_site_non_close`, `cross_site_non_close`, and `outside_control`.

## 6. Interpret benchmark metrics and practical scope

When reading `build_report.json`, `eval_cores.tsv`, or the [autosomal evidence audit](audits/AUTOSOMES.md), interpret each metric according to the exact question it measures:

- **Withheld allele Brier scores (`brier_ref`, `brier_cons`, `brier_mp_loo`, `brier_mc_loo`, `brier_mc_blend_loo`):** Test local pattern quality directly on held-out genotypes via strict leave-one-1cM-block-out prediction. Across the 22-autosome benchmark (`230` evaluated cores), competing components lowered error by ~`7.3%` vs. consensus on multi-component cores (`n = 61`), and the discovery-calibrated interior blend (`65%` core / `35%` interior) lowered error by ~`2.9%` vs. consensus overall while matching the strongest single donor (`0.09857` vs. `0.09867`).
- **One-sided flanking continuation (`auc_sp_mc_net` → `auc_sp_gated_flank_net`, `auc_mc_sum_net` → `auc_fu_gated_flank_net`):** Adds `max(0, flank_left) + max(0, flank_right)` matched to the top-scoring copy so a recombinant flank leaves strong core support intact. Flank rescue delivers its strongest lift on low-signal or masked cores (`+0.0582` mean AUC where baseline `< 0.85`), while already-high cores (`>= 0.85`) remain flat.
- **Same-network nomination AUC (`auc_pc_net`, `auc_cons_net`, `auc_mc_sum_net`, `auc_mp_net`):** Compares retrieval of regional screening nominations against LOCO `PC1..PC10`, single consensus, and the strongest pairwise donor. Because regional nominations come largely from broad screening windows (`228/295` baseline candidates and `6/295` half-core measured overlaps across `53` individuals in the autosomal benchmark), read AUC as regional retrieval performance; independent family or phased records support claims about physical transmission, and pairwise search in Discovery remains the direct baseline for person-level donor ranking.
- **Disjoint evidence across vertices:** Call `store.check_disjoint_evidence(vertex_ids)` before combining evidence across vertices to identify shared `EvidenceBlock` IDs, and check overlapping markers and shared upstream screens whenever combining nearby windows.
- **Benchmark coverage vs. descriptive catalog scope:** The 5-role benchmark allocates half of eligible IBD contributors to `fit` (`2,152` long cores across 22 autosomes) to preserve held-out evaluation. The [descriptive catalog](OPERATIONS.md#local-pattern-catalog) includes all eligible contributors under its review rules and projects alternate maps using physical coordinates. Each pattern records the review criteria used to fit it.
- **Cis hitchhiking and phase-pinning vs. natural selection:** Across `atlas-catalog`, disjoint cross-block cis prediction (`159/286` rare clusters, `410/919` `local_combination`s) and monotonic diploid homozygote phase-pinning (`590/757` posterior-weighted, `82/134` strict `P(Z=2) >= 0.80`) replicate genome-wide in held-out families ([audits/SWEEPS.md](audits/SWEEPS.md)). Treat that persistence as evidence of unbroken physical chromosome transmission driven broadly by finite recombination, structural/pericentromeric barriers, and demographic founder or admixture ribbons—not automatic evidence of natural selection. Attributing an individual locus to an ecological sweep or balancing regime requires pairing intact linkage with local recombination-rate (`cM/Mb`) and transversion-density controls, structural exclusion, ancestry-adjusted (`LOCO PC1..PC10`) temporal trajectories, or regionally exclusive `K = 2` divergence.

## 7. Build a multi-scale store

The [full population procedure](OPERATIONS.md#local-pattern-catalog) uses `builders.populate` with the original pinned parents. The `run_build` examples below fit short templates and long segments from scratch.

Install the [pinned compute environment](OPERATIONS.md#numerical-environment). For a registered collection set `REGISTRY` to the Genetic Networks checkout and `COLLECTION` to the expected SHA-256 of its release's `checksums.tsv`. Use the registry's verified panel directory for either benchmark or catalog builds. The [autosomal replay instructions](OPERATIONS.md#reproduce-the-autosomal-benchmark) give the original collection pin.

```sh
set -eu
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE")
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
python3 -B -m pattern_atlas.builders.run_build \
  --release-dir "$RELEASE" \
  --panel-dir "$PANEL" \
  --expected-collection "$COLLECTION" \
  --chroms 20-22 \
  --name atlas-chr20-22 \
  --out-dir work/atlas_chr20_22
```

What `run_build` executes in order:

1. **Screen identities and partition roles (`builders/partition.py`):** Discovery verifies identities, duplicates, and holds; the benchmark keeps `PRIMARY` rows with `review == "none"` and assigns atomic parent–child/full-sibling units across `reference`, `catalog`, `fit`, `discovery`, and `evaluation` constrained by the complete measured graph and documented relationships. Standard-map (`grch37_1240k_std`) regional intervals nominate cores.
2. **Fit exact LOCO ancestry baselines (`adaptive_kinship.baselines`):** Fits `PC1..PC10` on `reference` with each target chromosome omitted in turn via per-chromosome Gram subtraction and projects active cohorts with observed-marker ridge regression (`lam = 0.01`).
3. **Fit the 0.5 cM short-LD catalog (`models/short_ld.py`):** Fits non-overlapping 0.5 cM multi-marker haplotypes (`K = 1..4`) strictly on non-IBD `catalog` individuals and projects them onto active cohorts.
4. **Fit copy-resolved cores and cross-scale edges (`genetic_kinship.reconstruction.haplotype`, `builders/pipeline.py`):** Discovers cores of at least 6 cM (up to 24 fitting contributors), fits 1–4 competing copy components, wires per-copy `contains_scale`, `flank_short_ld_left/right`, `competing_copy`, and `cross_scale_branch` edges, and calibrates blending and flanking weights strictly on `discovery`.
5. **Persist deterministically (`store.py`):** Writes `out-dir/store/` (`schema: 1`) and `out-dir/build_report.json` (plus `out-dir/eval_cores.tsv` when `--include-evaluation` is passed for a pre-registered evaluation or exact replay).

Omit `--include-evaluation` during exploratory development so the `evaluation` cohort stays reserved until a build is locked.

### Build a descriptive catalog (`--mode catalog`)

To build a separate descriptive catalog across all eligible individuals and GRCh37 source maps, pass `--mode catalog` using the same verified `$RELEASE`, `$PANEL`, and `$COLLECTION` inputs:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
python3 -B -m pattern_atlas.builders.run_build \
  --release-dir "$RELEASE" \
  --panel-dir "$PANEL" \
  --expected-collection "$COLLECTION" \
  --mode catalog --review-policy catalog \
  --chroms 1-22 \
  --name example-catalog \
  --out-dir work/example_catalog
```

In `--mode catalog`, the builder populates three fit-only roles (`reference`, `catalog`, `fit`) and leaves `discovery` and `evaluation` empty:

- **Screen rosters and align maps:** Enforces Discovery's identity holds and duplicate collapses unconditionally, then admits the selected `--review-policy` (`strict`, `clean_pass`, `clean`, `catalog` up through exact warning-free `PROVISIONAL_PASS`, or `catalog_with_udg_damage` with the documented treated-damage tier). Additional same-map measured links enter without duplicating regional selections, while alternate GRCh37 maps and checksum-verified `alternatives/jewish-exploratory.jsonl` project onto `grch37_1240k_std` markers via `MarkerAxis` physical base-pair bounds.
- **Fit broad `short_ld` and two-pass `ibd_clade` tiers:** Fits 0.5 cM `short_ld` templates with linear-time SVD initialization across all non-IBD `catalog` representatives. Pass 1 builds multi-contributor cores (`multi_ge3`, `>= 3` contributors); Pass 2 adds non-interfering measured two-person segments (`pair_2`, restricted to `measured_link`, `selected_window`, `recurrent_window`, and `exploratory_8cm` supports; omit with `--exclude-pair-cores`).
- **Control strictness upfront or at query time:** Pass `--review-policy`, `--exclude-unassessed`, `--exclude-alternate-maps`, `--exclude-jewish-exploratory`, or `--exclude-pair-cores` when stricter fitting is required, or narrow a built catalog at query time with `pattern-atlas find --strict-standard` and the provenance flags in Section 3.
