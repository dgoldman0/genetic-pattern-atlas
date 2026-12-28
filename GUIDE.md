# Genetic Pattern Atlas Guide

This guide walks through the standard workflows: inspecting a built `schema: 1` store with the zero-dependency CLI, interpreting competing copies and flanking extensions, and building a new store from pinned public inputs.

## 1. Verify a store before reading it

Every `AtlasStore` directory carries a `manifest.json` pinning exact byte lengths, row counts, and SHA-256 digests for all five JSONL.gz record files and optional `profiles.npz`.

```sh
pattern-atlas verify path/to/store
pattern-atlas verify path/to/store --json
```

`verify` checks:
- Exact byte size, SHA-256 digest, and row count of every file (including `profiles.npz` without requiring NumPy).
- Global biological-person uniqueness (`person_id`) and nuclear-family split atomicity (`family_unit`).
- Zero evaluation leakage into vertices or fit/discovery edges, and zero fit-view overlap with discovery/evaluation incidences.
- Zero-marker abstention invariants (`n_obs_markers == 0` implies `supported: false` and `llr: 0.0`).

Exit code `0` indicates a valid store; any violation reports the offending invariant on stderr and exits with code `1`.

## 2. Search patterns by genomic locus or builder

List pattern vertices on a chromosome or genetic interval (in centimorgans on the pinned map):

```sh
# Multi-cM IBD cores on chromosome 20 between 10 and 35 cM
pattern-atlas find path/to/store --chrom 20 --start-cm 10 --end-cm 35 --builder ibd_clade

# 0.5 cM short-LD haplotypes across chromosome 22
pattern-atlas find path/to/store --chrom 22 --builder short_ld --limit 100
```

Output columns:

| Column | Meaning |
|---|---|
| `vertex_id` | Deterministic content-addressed pattern ID (`vtx_...`) |
| `builder` | Producing builder (`ibd_clade`, `short_ld`, etc.) |
| `kind` | Vertex scale (`core_segment`, `local_haplotype`, `branch_extension`, ...) |
| `chrom`, `start_cm`, `end_cm` | Genomic coordinates (`.` for multi-chromosome vertices) |
| `n_fit`, `eff_mass` | Fit-cohort contributor count and effective weight |
| `competing_set` | Shared `cset_...` grouping mutually competing copies or templates at this locus |

`find` and `inspect` verify file digests by default without loading the full incidence table so queries stay fast on genome-wide stores. Pass `--no-verify` only on already-verified local copies during interactive exploration.

## 3. Inspect competing copies and cross-scale edges

Inspect one vertex in full JSON detail:

```sh
pattern-atlas inspect path/to/store --vertex vtx_...
pattern-atlas inspect path/to/store --vertex vtx_... --relation flank_short_ld_right
pattern-atlas inspect path/to/store --vertex vtx_... --relation cross_scale_branch
```

The output groups four views together:

1. **`vertex`**: Core coordinates, `copy_resolution` (`unresolved_pseudohaploid`, `multi_copy_mixture`, or `phased`), `evidence_block_ids`, `profile_digest`, and fit diagnostics (`metadata.core_index`, `metadata.copy_index`, `metadata.n_copies`, `metadata.loco_gain`).
2. **`competing_vertices`**: All sibling `vertex_id`s sharing the same `competing_set_id`. On a multi-copy IBD core (`n_copies >= 2`), each sibling represents one distinct reconstructed chromosome copy fitted across the shared contributors (`C = 1..4`).
3. **`edges`**: Incident edges sorted by `|effect_size|`, including:
   - `competing_copy`: Links alternative copies inside the same core with the leave-one-contributor-out log-likelihood gain (`loco_gain`) over a single consensus.
   - `contains_scale`: Interior 0.5 cM `short_ld` haplotypes enriched among this copy's fit contributors relative to the held-out `reference` background.
   - `flank_short_ld_left` / `flank_short_ld_right`: Non-IBD 0.5 cM `short_ld` haplotypes within 6 cM on either flank enriched among this copy's fit contributors.
   - `cross_scale_branch`: Flanking `short_ld` haplotypes whose enrichment differentiates one copy from the other copies of a multi-copy core (`effect_size >= 0.15`), naming the competing copy vertices in `competing_alternatives`.
4. **`total_edges`**: Complete count before `--limit` truncation.

## 4. Query a biological person's incidences

Look up supported pattern calls for a biological individual using their reconciled `master_id` from `genetic-networks`:

```sh
pattern-atlas person path/to/store --person-id M12345
pattern-atlas person path/to/store --person-id M12345 --include-unsupported
```

Pay close attention to three columns when reading person incidences:

- **`split_role`**: Distinguishes `fit` contributors (who helped estimate the vertex profile) from held-out `discovery` or `evaluation` carriers (who were excluded from both fitting and nuclear-family overlap). Never count a `fit` incidence as independent confirmation.
- **`supported` and `n_obs`**: Low coverage yields `supported = 0` (`posterior_any = .`, `llr = 0.0`). An unsupported call reflects missing data rather than absence of the haplotype.
- **`relation_class`**: Separates `fit_contributor`, `same_site_non_close`, `cross_site_non_close`, and `outside_control`.

## 5. Interpret controls and evidence limits

When evaluating predictive accuracy or downstream queries on a built store:

- **Compare against LOCO ancestry PCs and pairwise baselines.** Every evaluation ledger reports leave-one-chromosome-out `PC1..PC10` discrimination (`auc_pc_net`), single-consensus IBD (`auc_cons_net`), strongest pairwise contributor (`auc_mp_net`), multi-copy mixture (`auc_mc_sum_net`, `auc_mc_hmm_net`), and strict leave-one-1cM-block-out allele Brier scores (`brier_ref`, `brier_cons`, `brier_mp_loo`, `brier_mc_loo`, `brier_mc_blend_loo`).
- **One-sided flanking continuation gating.** When flanking `short_ld` templates rescue sparse cores (`auc_sp_gated_flank_net` vs. `auc_sp_mc_net`), only positive per-copy flank continuation (`max(0, flank_left) + max(0, flank_right)`) adds support. A recombinant flank carries zero penalty against an observed core match.
- **Check disjoint evidence before combining vertices.** In Python, call `store.check_disjoint_evidence(vertex_ids)` before summing scores across overlapping vertices so shared `EvidenceBlock` markers are never double-counted.

## 6. Build a multi-scale store

Building requires the `[compute]` extra (`pip install '.[compute]'`), read-only access to `genetic_network` (and optionally `genetic_kinship`) on `PYTHONPATH`, a checksummed `genetic-networks` release directory, and a verified 2-bit packed genotype panel directory (`panel.tsv`, `markers.snp`, `panel.npz`).

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
python3 -B -m pattern_atlas.builders.run_build \
  --release-dir /path/to/genetic-networks/release \
  --panel-dir /path/to/packed_panel \
  --expected-collection <64-hex-checksums-tsv-sha256> \
  --chroms 20-22 \
  --name atlas-chr20-22 \
  --out-dir work/atlas_chr20_22
```

What `run_build` executes in order:

1. **Identity screening & five-role partitioning (`builders/partition.py`):** Screens the roster through `genetic_network.identity.Registry`, drops non-primary/reviewed-hold rows, keeps parent–child and full-sibling units atomic, and assigns disjoint `reference`, `catalog`, `fit`, `discovery`, and `evaluation` cohorts using deterministic SHA-256 hashing.
2. **Exact LOCO ridge PCA (`models/baselines.py`):** Fits leave-one-chromosome-out `PC1..PC10` strictly on `reference` via per-chromosome Gram subtraction and projects active cohorts with observed-marker ridge regression (`lam = 0.01`).
3. **Short-LD catalog (`models/short_ld.py`):** Fits non-overlapping 0.5 cM multi-marker haplotypes (`K = 1..4`) strictly on non-IBD `catalog` individuals and projects them onto `reference`, `fit`, `discovery` (and `evaluation` when requested).
4. **Multi-copy IBD cores & cross-scale edges (`models/haplotype.py`, `builders/pipeline.py`):** Discovers multi-contributor IBD cores (`>= 6 cM`, up to 24 fit contributors), fits $C$-copy quadrature EM models (`C = 1..4`) selected by leave-one-contributor-out log-likelihood gain, emits `contains_scale`, `flank_short_ld_left/right`, `competing_copy`, and `cross_scale_branch` edges, and calibrates global gated-flank weights on `discovery`.
5. **Deterministic persistence:** Saves `out-dir/store/` (`schema: 1`) and `out-dir/build_report.json` (plus `out-dir/eval_cores.tsv` when `--include-evaluation` is passed).

Leave `--include-evaluation` off during model exploration and development so the `evaluation` cohort stays untouched until a pre-registered build or regression check is locked.
