# Genetic Pattern Atlas Guide

This guide walks through the standard workflows: inspecting a built `schema: 1` store with the zero-dependency CLI, interpreting competing copies and flanking extensions, and building a new store from pinned public inputs.

## 1. Verify a store before reading it

Every `AtlasStore` directory carries a `manifest.json` pinning exact byte lengths, row counts, and SHA-256 digests for all five JSONL.gz record files and optional `profiles.npz`.

```sh
pattern-atlas verify path/to/store
pattern-atlas verify path/to/store --json
```

`verify` checks:
- File size and SHA-256 digest, including `profiles.npz` when present, and row counts for the record tables. The JSON census reports the profiles loaded in memory, which is zero for this command. See the manifest for the number of saved profiles.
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
2. **`competing_vertices`** lists siblings sharing the same `competing_set_id`. A core can contain up to four fitted components. Their profiles describe possible chromosome copies and retain uncertainty about phase.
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

- **`split_role`** separates `fit` contributors from people assigned to calibration (`discovery`) or testing (`evaluation`). In the autosome benchmark the latter entries describe supported regional nominations assigned to their best-scoring component. Neither that assignment nor the transformed score `posterior_any` establishes carriage.
- **`supported` and `n_obs`**: Low coverage yields `supported = 0` (`posterior_any = .`, `llr = 0.0`). An unsupported call reflects missing data rather than absence of the haplotype.
- **`relation_class`**: Separates `fit_contributor`, `same_site_non_close`, `cross_site_non_close`, and `outside_control`.

## 5. Interpret controls and evidence limits

When evaluating predictive accuracy or downstream queries on a built store:

- **Compare against LOCO ancestry PCs and pairwise baselines.** Every evaluation ledger reports leave-one-chromosome-out `PC1..PC10` discrimination (`auc_pc_net`), single-consensus IBD (`auc_cons_net`), strongest pairwise contributor (`auc_mp_net`), multi-copy mixture (`auc_mc_sum_net`, `auc_mc_hmm_net`), and strict leave-one-1cM-block-out allele Brier scores (`brier_ref`, `brier_cons`, `brier_mp_loo`, `brier_mc_loo`, `brier_mc_blend_loo`).
- **One-sided flanking continuation gating.** When flanking `short_ld` templates rescue sparse cores (`auc_sp_gated_flank_net` vs. `auc_sp_mc_net`), only positive per-copy flank continuation (`max(0, flank_left) + max(0, flank_right)`) adds support. A recombinant flank carries zero penalty against an observed core match.
- **Check shared evidence before combining vertices.** Call `store.check_disjoint_evidence(vertex_ids)` to detect identical block identifiers. Check for overlapping markers and common sources even when the identifiers differ.

## 6. Build a multi-scale store

Install the [pinned compute environment](OPERATIONS.md#numerical-environment). The numerical builder requires all three Discovery packages. Set `COLLECTION` to the expected SHA-256 of the registry's `checksums.tsv`. Verify the 2-bit panel files (`panel.tsv`, `markers.snp`, `panel.npz`) against their independently recorded sizes and digests before running the builder.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
python3 -B -m pattern_atlas.builders.run_build \
  --release-dir /path/to/genetic-networks/release \
  --panel-dir /path/to/packed_panel \
  --expected-collection "$COLLECTION" \
  --chroms 20-22 \
  --name atlas-chr20-22 \
  --out-dir work/atlas_chr20_22
```

What `run_build` executes in order:

1. **Screen people and choose regions.** Discovery checks identities and holds, then the atlas takes only `PRIMARY` rows with review exactly `none`. The measured graph and relationships constrain allocation across `reference`, `catalog`, `fit`, `discovery` and `evaluation`. Parent–child and full-sibling units stay together. Only the regional companion on `grch37_1240k_std` nominates intervals, including its wider baseline candidates. The [audit](audits/AUTOSOMES.md) counts additional measurements separately.
2. **Estimate ancestry.** Adaptive Kinship fits ten principal components by default on `reference` with each target chromosome omitted in turn. It projects active cohorts by ridge regression on observed markers.
3. **Short-LD catalog (`models/short_ld.py`):** Fits non-overlapping 0.5 cM multi-marker haplotypes (`K = 1..4`) strictly on non-IBD `catalog` individuals and projects them onto `reference`, `fit`, `discovery` (and `evaluation` when requested).
4. **Fit and connect long cores.** The atlas chooses cores of at least 6 cM and up to 24 fitting contributors. Genetic Kinship estimates competing profiles and predicts withheld blocks. The atlas links each component to short patterns inside the core and on either flank, then calibrates the weights on `discovery`.
5. **Deterministic persistence:** Saves `out-dir/store/` (`schema: 1`) and `out-dir/build_report.json` (plus `out-dir/eval_cores.tsv` when `--include-evaluation` is passed).

Leave `--include-evaluation` off during model exploration and development so the `evaluation` cohort stays untouched until a pre-registered build or regression check is locked.
