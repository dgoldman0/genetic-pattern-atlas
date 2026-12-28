# Genetic Pattern Atlas Guide

This guide covers the core workflows for Genetic Pattern Atlas: deciding which questions belong in the pattern store versus upstream person networks, verifying and querying a `schema: 1` store with the zero-dependency CLI, reading competing copies and flanking extensions accurately, and running reproducible builds from pinned public inputs.

## 1. Match your question to the right tool

Genetic Pattern Atlas is **pattern-centric**; upstream [genetic-networks](https://github.com/dgoldman0/genetic-networks) and [genetic-network-discovery](https://github.com/dgoldman0/genetic-network-discovery) are **person-centric**. Choosing the right entry point gives you the strongest signal directly:

- **Use Genetic Pattern Atlas when asking about loci and haplotypes:** which competing chromosome copies occupy a 6–12 cM locus, what alleles co-travel along each copy (for predicting withheld or missing markers), and which 0.5 cM population haplotypes nest inside (`contains_scale`) or branch off the flanks (`flank_short_ld_*`, `cross_scale_branch`) of a specific copy—especially when rescuing sparse observations.
- **Use `genetic-networks` and `genetic-network-discovery` when asking about people and pedigrees:** who shares measured IBD segments with whom, ranking closest pairwise donors inside dense hubs, reconciling specimen identities or holds, and reconstructing multi-generation family trees.

## 2. Verify a store before reading it

Every `AtlasStore` directory carries a `manifest.json` pinning exact byte sizes, row counts, and SHA-256 digests for all five JSONL.gz record files and optional `profiles.npz`. Verification runs strictly on the Python 3.10+ standard library.

```sh
pattern-atlas verify path/to/store
pattern-atlas verify path/to/store --json
```

`verify` checks:
- Exact byte size and SHA-256 digest of every listed file (including `profiles.npz` when present) and exact row counts across all five JSONL.gz tables. In `--json` mode, the `profiles` field reports arrays loaded in memory (`0` during metadata verification); read `manifest.json` for the saved profile count.
- Global biological-person uniqueness (`person_id`) and nuclear-family split atomicity (`family_unit`).
- Strict isolation between fit cohorts (`reference`, `catalog`, `fit`) and held-out cohorts (`discovery`, `evaluation`).
- Abstention consistency (`n_obs_markers == 0` requires `supported: false` and `llr: 0.0`).

Exit code `0` signals a valid store; any invariant violation prints the specific cause to stderr and exits with code `1`.

## 3. Search patterns by genomic locus or builder

Query vertices by chromosome, genetic interval (in centimorgans on the store's pinned map), builder, or vertex kind:

```sh
# Multi-cM IBD cores on chromosome 20 between 10 and 35 cM
pattern-atlas find path/to/store --chrom 20 --start-cm 10 --end-cm 35 --builder ibd_clade

# 0.5 cM short-LD haplotypes across chromosome 22
pattern-atlas find path/to/store --chrom 22 --builder short_ld --limit 100
```

Output columns:

| Column | Meaning |
|---|---|
| `vertex_id` | Deterministic content-addressed pattern identifier (`vtx_...`) |
| `builder` | Producing builder (`ibd_clade`, `short_ld`, etc.) |
| `kind` | Vertex scale (`core_segment`, `local_haplotype`, `branch_extension`, ...) |
| `chrom`, `start_cm`, `end_cm` | Genetic coordinates (`.` for multi-chromosome vertices) |
| `n_fit`, `eff_mass` | Fit-cohort contributor count and effective weight |
| `competing_set` | Shared `cset_...` grouping mutually competing copies or templates at this locus |

`find` and `inspect` verify file digests by default while skipping full incidence parsing so queries complete in roughly 1–2 seconds on a full 22-autosome store. Pass `--no-verify` only on already-verified local copies during rapid interactive exploration.

## 4. Inspect competing copies and cross-scale edges

Inspect one vertex alongside its sibling copies and incident edges in JSON:

```sh
pattern-atlas inspect path/to/store --vertex vtx_...
pattern-atlas inspect path/to/store --vertex vtx_... --relation flank_short_ld_right
pattern-atlas inspect path/to/store --vertex vtx_... --relation cross_scale_branch
```

The JSON payload contains four coordinated views:

1. **`vertex`**: Interval coordinates, `copy_resolution` (`unresolved_pseudohaploid`, `multi_copy_mixture`, or `phased`), `evidence_block_ids`, `profile_digest`, and fit metadata (`core_index`, `copy_index`, `n_copies`, `loco_gain`).
2. **`competing_vertices`**: All sibling `vertex_id`s sharing the same `competing_set_id`. Each core resolves up to four fitted components describing competing local allele profiles while keeping physical phase open.
3. **`edges`**: Incident relationships sorted by `|effect_size|`:
   - `competing_copy`: Connects alternative copies inside the same core and records the leave-one-contributor-out log-likelihood gain (`loco_gain`) over a single consensus.
   - `contains_scale`: Interior 0.5 cM `short_ld` haplotypes enriched among this copy's fit contributors relative to the held-out `reference` background.
   - `flank_short_ld_left` / `flank_short_ld_right`: Non-IBD 0.5 cM `short_ld` haplotypes within 6 cM on either flank enriched among this copy's fit contributors.
   - `cross_scale_branch`: Flanking `short_ld` haplotypes that differentiate one copy from its siblings in a multi-copy core (`effect_size >= 0.15`), naming the competing copy vertices in `competing_alternatives`.
4. **`total_edges`**: Complete incident edge count before `--limit` truncation.

## 5. Look up biological-person provenance

Inspect which pattern vertices a biological individual (`master_id` from `genetic-networks`) contributed to or scored against:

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
- **Same-network nomination AUC (`auc_pc_net`, `auc_cons_net`, `auc_mc_sum_net`, `auc_mp_net`):** Compares retrieval of regional screening nominations against LOCO `PC1..PC10`, single consensus, and the strongest pairwise donor. Because regional nominations come largely from broad screening windows (`228/295` baseline candidates and `6/295` half-core measured overlaps across `53` individuals in `atlas-autosomes-v1`), read AUC as regional retrieval performance; independent family or phased records support claims about physical transmission, and pairwise search in Discovery remains the direct baseline for person-level donor ranking.
- **Disjoint evidence across vertices:** Call `store.check_disjoint_evidence(vertex_ids)` before combining evidence across vertices to identify shared `EvidenceBlock` IDs, and check overlapping markers and shared upstream screens whenever combining nearby windows.
- **Benchmark coverage vs. descriptive catalog scope:** The 5-role benchmark allocates half of eligible IBD contributors to `fit` (`2,152` long cores across 22 autosomes) to preserve held-out evaluation. Broader descriptive inventories using all eligible contributors (`5,225`–`5,368` candidate cores counted in [audits/AUTOSOMES.md](audits/AUTOSOMES.md)) belong in a separate catalog store with its own provenance.

## 7. Build a multi-scale store

Install the [pinned compute environment](OPERATIONS.md#numerical-environment) (all three Discovery packages plus `.[compute]`). Set `COLLECTION` to the expected SHA-256 of the registry's `checksums.tsv`, and verify the 2-bit panel files (`panel.tsv`, `markers.snp`, `panel.npz`) against their recorded sizes and digests before running.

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

1. **Screen identities and partition roles (`builders/partition.py`):** Discovery verifies identities, duplicates, and holds; the benchmark keeps `PRIMARY` rows with `review == "none"` and assigns atomic parent–child/full-sibling units across `reference`, `catalog`, `fit`, `discovery`, and `evaluation` constrained by the complete measured graph and documented relationships. Standard-map (`grch37_1240k_std`) regional intervals nominate cores.
2. **Fit exact LOCO ancestry baselines (`adaptive_kinship.baselines`):** Fits `PC1..PC10` on `reference` with each target chromosome omitted in turn via per-chromosome Gram subtraction and projects active cohorts with observed-marker ridge regression (`lam = 0.01`).
3. **Fit the 0.5 cM short-LD catalog (`models/short_ld.py`):** Fits non-overlapping 0.5 cM multi-marker haplotypes (`K = 1..4`) strictly on non-IBD `catalog` individuals and projects them onto active cohorts.
4. **Fit copy-resolved cores and cross-scale edges (`genetic_kinship.reconstruction.haplotype`, `builders/pipeline.py`):** Discovers cores of at least 6 cM (up to 24 fitting contributors), fits 1–4 competing copy components, wires per-copy `contains_scale`, `flank_short_ld_left/right`, `competing_copy`, and `cross_scale_branch` edges, and calibrates blending and flanking weights strictly on `discovery`.
5. **Persist deterministically (`store.py`):** Writes `out-dir/store/` (`schema: 1`) and `out-dir/build_report.json` (plus `out-dir/eval_cores.tsv` when `--include-evaluation` is passed for a pre-registered evaluation or exact replay).

Omit `--include-evaluation` during exploratory development so the `evaluation` cohort stays reserved until a build is locked.
