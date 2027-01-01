# Genetic Pattern Atlas Store Format (`schema: 1`)

An `AtlasStore` is a self-verifying directory of deterministic, content-addressed JSONL.gz files, optional binary profiles and local observations, and a `manifest.json` with checksums. The core specification is implemented in [format.py](pattern_atlas/format.py) and enforced by [store.py](pattern_atlas/store.py) using only the Python 3.10+ standard library.

## Directory layout

```text
<store_dir>/
  manifest.json                       Manifest, metadata, census, and per-file byte/row/SHA-256 pins
  person_registry.jsonl.gz            Biological-person global split roles and nuclear-family units
  evidence_blocks.jsonl.gz            Immutable genomic windows, marker digests, and split provenance
  pattern_vertices.jsonl.gz           Versioned pattern vertices across all builders and scales
  person_pattern_incidences.jsonl.gz  Weighted person-to-pattern incidences with copy posteriors
  pattern_edges.jsonl.gz              Typed same-scale and cross-scale relationships between vertices
  profiles.npz                        Optional deterministic ZIP of NumPy `.npy` allele profile arrays
  projections.zip                     Local scores and coverage by competing set and person
```

### Serialization and determinism rules

- **Canonical JSON:** Every JSONL row and `manifest.json` is serialized with UTF-8 encoding, sorted keys, compact separators (`","`, `":"`), and `allow_nan=False` (no `NaN` or `Infinity`).
- **Deterministic gzip:** Each `.jsonl.gz` file is compressed with level 6 and `mtime=0`, with records sorted strictly by primary key before writing.
- **Deterministic `profiles.npz`:** When present, array entries are stored in sorted `<profile_digest>__<array_name>.npy` order inside a standard ZIP container with fixed timestamp `(1980, 1, 1, 0, 0, 0)` and `allow_pickle=False`.
- **Content-addressed IDs:** Identifiers use `<prefix>_<16-hex>` from `SHA-256(canonical_json(payload))` (`blk_`, `vtx_`, `cset_`, `edg_`). Two builds from identical inputs produce identical byte streams across worker counts.
- **Schema version:** `manifest["schema"]` is integer `1` (`SCHEMA_VERSION = 1`). See [CONTRIBUTING.md](CONTRIBUTING.md) for the pre-1.0 stability policy.

## Manifest structure (`manifest.json`)

```json
{
  "census": {
    "blocks": 1147,
    "cross_scale_edges": 2260,
    "edges": 2283,
    "edges_by_relation": {},
    "incidences": 4200,
    "incidences_supported": 4200,
    "name": "example-store",
    "people_by_role": {},
    "profiles": 860,
    "schema": 1,
    "vertices": 867,
    "vertices_by_builder_kind": {}
  },
  "files": [
    {"bytes": 1234, "file": "person_registry.jsonl.gz", "rows": 100, "sha256": "..."}
  ],
  "metadata": {},
  "name": "example-store",
  "schema": 1
}
```

On load with `verify_digests=True`, every file listed in `files` is checked for exact byte length, exact SHA-256 digest, and (for parsed JSONL.gz tables) exact row count. Even when `load_profiles=False`, the byte size and SHA-256 of `profiles.npz` are verified without importing NumPy.

## Record types

### 1. `PersonRecord` (`person_registry.jsonl.gz`)

Binds every biological individual (`master_id`) and their atomic nuclear-family unit to exactly one global split role across the entire store.

| Field | Type | Description |
|---|---|---|
| `person_id` | `str` | Canonical biological person identifier (`master_id` from upstream registry) |
| `split_role` | `str` | One of `reference`, `catalog`, `fit`, `discovery`, `evaluation` |
| `family_unit` | `str` | Atomic parent–child / full-sibling connected-component identifier |
| `fit_views` | `list[str]` | Sorted fit views in which this individual contributed model parameters (only allowed for `reference`, `catalog`, or `fit`) |

### 2. `EvidenceBlock` (`evidence_blocks.jsonl.gz`)

An immutable observation window linking genomic coordinates, exact marker set, source release, and split role.

| Field | Type | Description |
|---|---|---|
| `block_id` | `str` | Deterministic `blk_...` identifier |
| `build` | `str` | Reference genome build (e.g., `GRCh37`) |
| `map_id` | `str` | Genetic map identifier (e.g., `grch37_1240k_std`) |
| `chrom` | `int` | Autosome number (`1..22`) |
| `start_cm`, `end_cm` | `float` | Genetic interval bounds in centimorgans (`end_cm >= start_cm`) |
| `n_markers` | `int` | Number of eligible markers in the block (`>= 0`) |
| `marker_digest` | `str` | SHA-256 of little-endian int64 marker indices |
| `source_release` | `str` | Pinned upstream `genetic-networks` release identifier |
| `source_panel` | `str` | Pinned genotype panel identifier |
| `view_name` | `str` | Scope of the observation table (e.g., `non_ibd_catalog`, `ibd_clusters`, `unified`) |
| `split_role` | `str` | Split role of the observations represented by this block |
| `provenance` | `object` | Coordinate-scoped metadata (never vertex-specific IDs that collide on shared windows) |

### 3. `PatternVertex` (`pattern_vertices.jsonl.gz`)

A first-class versioned genetic pattern produced by any registered builder.

| Field | Type | Description |
|---|---|---|
| `vertex_id` | `str` | Deterministic `vtx_...` identifier |
| `version` | `int` | Positive integer version (`>= 1`); splits or revisions mint new vertices linking back via `parent_versions` |
| `builder` | `str` | Builder identifier (e.g., `short_ld`, `ibd_clade`) |
| `kind` | `str` | Controlled vocabulary: `core_segment`, `branch_extension`, `local_haplotype`, `observed_pair`, `compound_branch`, `cross_chrom_module`, `cross_scale_composite` |
| `fit_view` | `str` | View whose fit cohort estimated this vertex's allele profile (e.g., `non_ibd_catalog`, `ibd_clusters`) |
| `chrom` | `int \| null` | Primary chromosome, or `null` for multi-chromosome modules |
| `chroms` | `list[int]` | All chromosomes spanned by the vertex |
| `start_cm`, `end_cm` | `float \| null` | Core interval bounds, or `null` for cross-chromosome vertices |
| `left_boundary_ci`, `right_boundary_ci` | `[float, float] \| null` | Plausible boundary ranges when estimated; `null` when endpoints remain open |
| `evidence_block_ids` | `list[str]` | Non-empty tuple of `EvidenceBlock` IDs supporting the fit |
| `competing_set_id` | `str` | Groups mutually competing copies or templates at the same locus (`cset_...`) |
| `copy_resolution` | `str` | One of `unresolved_pseudohaploid`, `multi_copy_mixture`, `phased` |
| `profile_digest` | `str` | SHA-256 of a profile payload or an inline pattern definition, as specified below |
| `n_fit_carriers` | `int` | Count of fit contributors assigned to this vertex |
| `eff_mass_fit` | `float` | Effective contributor mass in the fit cohort |
| `ll_gain` | `float` | Log-likelihood gain over background allele frequencies |
| `parent_versions` | `list[str]` | Earlier `vertex_id`s from which this vertex split or evolved |
| `metadata` | `object` | Builder-specific diagnostics (e.g., `core_index`, `copy_index`, `n_copies`, `loco_gain`) |

### 4. `PersonPatternIncidence` (`person_pattern_incidences.jsonl.gz`)

Weighted bipartite link between a biological person and a pattern vertex on one evidence block. Primary key: `(view_name, split_role, person_id, vertex_id, block_id)`.

| Field | Type | Description |
|---|---|---|
| `person_id` | `str` | Biological person identifier (`master_id`) |
| `genetic_id` | `str` | Primary assay identifier from the screened roster |
| `vertex_id` | `str` | Referenced `PatternVertex` |
| `block_id` | `str` | Referenced `EvidenceBlock` (matching `view_name` and `split_role`) |
| `view_name`, `split_role` | `str` | Projection view and global split role of `person_id` |
| `posterior_any` | `float \| null` | Probability of carrying at least one copy (`null` when unsupported) |
| `posterior_copy0`, `posterior_copy1`, `posterior_both`, `posterior_neither` | `float \| null` | Optional full 4-state copy posterior tuple; if any is set, all four must be finite in `[0, 1]` and sum to `1.0 ± 1e-5` |
| `llr` | `float` | Finite log-likelihood ratio (`0.0` when `n_obs_markers == 0`) |
| `n_obs_markers` | `int` | Observed informative markers in the block (`>= 0`) |
| `supported` | `bool` | Whether the observation meets minimum marker support (`false` forces `llr == 0.0` or `posterior_any is None`) |
| `competing_set_id` | `str` | Competing set containing `vertex_id` |
| `relation_class` | `str` | Context label (e.g., `fit_contributor`, `same_site_non_close`, `cross_site_non_close`, `outside_control`) |

### 5. `PatternEdge` (`pattern_edges.jsonl.gz`)

Typed same-scale or cross-scale relationship between two existing vertices.

| Field | Type | Description |
|---|---|---|
| `edge_id` | `str` | Deterministic `edg_...` identifier |
| `src_vertex_id`, `dst_vertex_id` | `str` | Existing source and destination vertices |
| `relation` | `str` | Controlled vocabulary: `contains`, `contains_scale`, `overlaps`, `left_branch`, `right_branch`, `flank_short_ld_left`, `flank_short_ld_right`, `junction`, `local_cooccurrence`, `competing_copy`, `cross_scale_branch`, `cross_chrom_cooccurrence`, `module_member` |
| `builder` | `str` | Builder emitting the edge (e.g., `ibd_clade`, `short_ld`, `cross_scale`) |
| `view_name`, `split_role` | `str` | Projection view and split role where the edge was estimated |
| `evidence_block_ids` | `list[str]` | Non-empty tuple of supporting `EvidenceBlock` IDs |
| `n_shared` | `int` | Shared supported observations informing the edge |
| `eff_mass_joint` | `float` | Non-negative effective joint mass |
| `effect_size` | `float` | Finite directional enrichment or log-likelihood gain |
| `competing_alternatives` | `list[object]` | Explicit alternatives compared against this edge (e.g., `{"alt_id": "unextended"}`, `{"alt_id": "background"}`, or sibling `vertex_id`s) |
| `metrics` | `object` | Additional summary statistics (e.g., `side`, `copy_mean`, `max_other_mean`) |

## Profile identity

For `short_ld` and `ibd_clade` vertices the profile key addresses one payload in `profiles.npz`. New fits hash the full payload with [profile_key](pattern_atlas/builders/bindings.py). This includes the ordered marker columns, every array name and shape, and every numerical value in a fixed byte order. Pattern IDs continue to include the locus and the digest of the sequence rounded to ten decimal places. Several loci can have the same rounded sequence.

The [local catalog](audits/POPULATION_INPUTS.md) preserves the original long profiles under their verified original keys and uses complete keys for every short template. A numerical load checks the marker count and digest of each grid against the vertex's evidence block. The recovery builder explicitly names the pinned parent manifest when opening an older archive with mismatched short profiles. It reconstructs the grids before computing projections. A standard-library load checks the archive checksum without decoding NumPy profiles.

## Local patterns and links

A catalog with `metadata.local_population` includes the original records, both binary archives and a digest of the nomination record. The following two vertex types define their patterns inline. Their profile keys hash the canonical JSON representation of the ordered definition. The data leave both parental copies possible (`unresolved_pseudohaploid`).

| Builder and kind | Definition | Observations |
|---|---|---|
| `rare_pair` / `observed_pair` | `metadata.markers` contains two distinct positions, each with zero-based panel column, physical and genetic coordinates, required minor draw, smoothed reference frequency and integrated mean. Each column has one reusable catalog block. | Both minor alleles must be observed. A draw of 0 corresponds to panel dosage 0 and a draw of 1 to dosage 2. Missing and heterozygous calls abstain. |
| `local_combination` / `compound_branch` | `metadata.parts` lists component vertex IDs in chromosomal order. The evidence list concatenates their disjoint blocks in the same order. Competing sets group alternative choices of the same component sets. | Read every part in the same person's row. The match requires all parts, including the interior. |

`metadata.support` records the search type, review status, observed and expected joint counts, callable denominator, standardized excess and two site groups. For these vertices `n_fit_carriers` and `eff_mass_fit` both count complete catalog matches. No likelihood gain is fitted, so `ll_gain` is zero. A conservative review label records the broadest permitted review tier.

| Relation | Meaning |
|---|---|
| `local_cooccurrence` | Ordered direct link between two nonoverlapping components. The effect size is the excess joint count divided by the callable count. `metrics.combination` identifies the corresponding two-part vertex. |
| `contains` | Connects each combination to each of its component patterns. |
| `left_branch`, `right_branch` | Connects a selected suffix or prefix to the longer combination that extends it. |
| `overlaps` from `rare_pair` | The two pairs use the same marker block. `joint_carriage_tested` is false. Zero counts and effect sizes are placeholders for this structural link. |

Structural links reuse the underlying evidence. The census field `cross_scale_edges` counts all links between different builders or fit views. Use the four `cross_scale:*` relation counts to isolate long-to-short links.

## Local observations in `projections.zip`

[Projections](pattern_atlas/projections.py) provides a compact matrix for all short templates and admitted allele pairs. The separate incidence table retains long-core scores and copy posteriors. Each archive member has a fixed ZIP timestamp. Members are named `0`, `1`, … in group order followed by `index.json`. The index gives the ordered `people` list of biological and assay ID pairs and a `groups` list of vertex ID lists. Each competing set occurs in exactly one group. The person registry supplies split roles and family units. These projections cover only descriptive roles.

For N people, each member begins with N little-endian unsigned 16-bit counts of usable observations. Each listed vertex then has a vector of N little-endian unsigned 16-bit scores. Code 65535 means unassessed. The other codes represent the score divided into 65,534 equal steps from zero to one. A template requires six usable markers. All competitors share the same coverage and abstain together. The implicit background receives the remaining mixture weight up to rounding. An allele pair requires two observations and scores either zero or one. The manifest and census count person-by-vertex cells once, excluding derived combinations.

The reader returns `supported`, `in_comparison`, `match`, per-part counts and scores. A match requires a code above 32767 for every part. Missing evidence gives a null match. For combinations of three or more parts the comparison also requires that the person match the entire interior. Only catalog rows contribute to the stored discovery counts.

## Invariants enforced by `AtlasStore`

Record checks run at insertion, with graph checks during validation, save and load. The CLI additionally scans projection values during verification.

1. **Global biological-person role uniqueness:** One `person_id` can hold only one `split_role` across the entire store.
2. **Nuclear-family split atomicity:** All individuals sharing a `family_unit` must hold the same `split_role`.
3. **Fit-view isolation:** Only `reference`, `catalog`, and `fit` individuals may register in any `fit_view`. A `discovery` or `evaluation` incidence on a vertex whose `fit_view` includes that person is rejected.
4. **No evaluation leakage into vertices or fit/discovery edges:** No `PatternVertex` may reference an `evaluation` block; atomic vertices (`core_segment`, `branch_extension`, `local_haplotype`, `observed_pair`) may reference only `reference`, `catalog`, or `fit` blocks. Non-evaluation edges may never reference `evaluation` blocks.
5. **Cross-scale edges remain leak-free:** Edges between vertices from different builders or `fit_view`s are permitted because split isolation is enforced at the biological-person and nuclear-family level rather than by forbidding cross-builder edges.
6. **Zero-marker abstention accounting:** When `n_obs_markers == 0`, an incidence must set `supported=False`, `llr=0.0`, and `posterior_any=None`.
7. **Referential & duplicate integrity:** Every block, vertex, and edge reference must resolve; duplicate primary keys with differing payloads fail immediately.
8. **Disjoint-evidence auditing:** `AtlasStore.check_disjoint_evidence(vertex_ids)` returns any `evidence_block_id` shared by two or more vertices. Separately check marker overlap between distinct blocks, repeated assays and prior selection before treating evidence as independent.

## Manifest-pinned external supplements (`supplement_schema: 1`)

External annotations and separate companion-scan patterns live outside the `AtlasStore` directory in deterministic JSON sidecars verified by [supplements.py](pattern_atlas/supplements.py) using only the Python 3.10+ standard library. Each sidecar pins `store_manifest` to the exact 64-hex SHA-256 of the target store's `manifest.json`, keeps `schema: 1` untouched, and separates `annotations` (keyed by `target_kind` and `target_id` across `vertex`, `rare_cluster`, `mini_y_core`, or `interval`) from `companion_patterns` (each carrying `pattern_id`, GRCh37 `chrom`/`start_bp`/`end_bp`, `category`, and `novel_vs_catalog`). Loading a sidecar against a store with a differing `manifest.json` digest raises an immediate `ValueError`.
