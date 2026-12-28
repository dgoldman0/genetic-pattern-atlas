# Genetic Pattern Atlas Store Format (`schema: 1`)

An `AtlasStore` is a self-verifying directory of deterministic, content-addressed JSONL.gz files, an optional binary profile archive, and a checksummed `manifest.json`. The core specification is implemented in [format.py](pattern_atlas/format.py) and enforced by [store.py](pattern_atlas/store.py) using only the Python 3.10+ standard library.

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
| `kind` | `str` | Controlled vocabulary: `core_segment`, `branch_extension`, `local_haplotype`, `compound_branch`, `cross_chrom_module`, `cross_scale_composite` |
| `fit_view` | `str` | View whose fit cohort estimated this vertex's allele profile (e.g., `non_ibd_catalog`, `ibd_clusters`) |
| `chrom` | `int \| null` | Primary chromosome, or `null` for multi-chromosome modules |
| `chroms` | `list[int]` | All chromosomes spanned by the vertex |
| `start_cm`, `end_cm` | `float \| null` | Core interval bounds, or `null` for cross-chromosome vertices |
| `left_boundary_ci`, `right_boundary_ci` | `[float, float] \| null` | Plausible boundary ranges when estimated; `null` when endpoints remain open |
| `evidence_block_ids` | `list[str]` | Non-empty tuple of `EvidenceBlock` IDs supporting the fit |
| `competing_set_id` | `str` | Groups mutually competing copies or templates at the same locus (`cset_...`) |
| `copy_resolution` | `str` | One of `unresolved_pseudohaploid`, `multi_copy_mixture`, `phased` |
| `profile_digest` | `str` | SHA-256 key linking to allele probabilities in `profiles.npz` |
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
| `relation` | `str` | Controlled vocabulary: `contains`, `contains_scale`, `overlaps`, `left_branch`, `right_branch`, `flank_short_ld_left`, `flank_short_ld_right`, `junction`, `competing_copy`, `cross_scale_branch`, `cross_chrom_cooccurrence`, `module_member` |
| `builder` | `str` | Builder emitting the edge (e.g., `ibd_clade`, `short_ld`, `cross_scale`) |
| `view_name`, `split_role` | `str` | Projection view and split role where the edge was estimated |
| `evidence_block_ids` | `list[str]` | Non-empty tuple of supporting `EvidenceBlock` IDs |
| `n_shared` | `int` | Shared supported observations informing the edge |
| `eff_mass_joint` | `float` | Non-negative effective joint mass |
| `effect_size` | `float` | Finite directional enrichment or log-likelihood gain |
| `competing_alternatives` | `list[object]` | Explicit alternatives compared against this edge (e.g., `{"alt_id": "unextended"}`, `{"alt_id": "background"}`, or sibling `vertex_id`s) |
| `metrics` | `object` | Additional summary statistics (e.g., `side`, `copy_mean`, `max_other_mean`) |

## Invariants enforced by `AtlasStore`

Every call to `add_*`, `save()`, `load()`, and `validate()` raises `StoreInvariantError` if any invariant fails:

1. **Global biological-person role uniqueness:** One `person_id` can hold only one `split_role` across the entire store.
2. **Nuclear-family split atomicity:** All individuals sharing a `family_unit` must hold the same `split_role`.
3. **Fit-view isolation:** Only `reference`, `catalog`, and `fit` individuals may register in any `fit_view`. A `discovery` or `evaluation` incidence on a vertex whose `fit_view` includes that person is rejected.
4. **No evaluation leakage into vertices or fit/discovery edges:** No `PatternVertex` may reference an `evaluation` block; atomic vertices (`core_segment`, `branch_extension`, `local_haplotype`) may reference only `reference`, `catalog`, or `fit` blocks. Non-evaluation edges may never reference `evaluation` blocks.
5. **Cross-scale edges remain leak-free:** Edges between vertices from different builders or `fit_view`s are permitted because split isolation is enforced at the biological-person and nuclear-family level rather than by forbidding cross-builder edges.
6. **Zero-marker abstention accounting:** When `n_obs_markers == 0`, an incidence must set `supported=False`, `llr=0.0`, and `posterior_any=None`.
7. **Referential & duplicate integrity:** Every block, vertex, and edge reference must resolve; duplicate primary keys with differing payloads fail immediately.
8. **Disjoint-evidence auditing:** `AtlasStore.check_disjoint_evidence(vertex_ids)` returns any `evidence_block_id` shared by two or more vertices so downstream analyses never double-count the same markers.
