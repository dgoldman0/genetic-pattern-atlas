# Genetic Pattern Atlas Guide

This guide covers the core workflows for Genetic Pattern Atlas: deciding which questions belong in the pattern store versus upstream person networks, verifying and querying a `schema: 1` store with the zero-dependency CLI, reading competing copies and flanking extensions accurately, and running reproducible builds from pinned public inputs.

## 1. Match your question to the right tool

Genetic Pattern Atlas is **pattern-centric**; upstream [genetic-networks](https://github.com/dgoldman0/genetic-networks) and [genetic-network-discovery](https://github.com/dgoldman0/genetic-network-discovery) are **person-centric**. Choosing the right entry point gives you the strongest signal directly:

- **Use Genetic Pattern Atlas when asking about loci and haplotypes:** which competing chromosome copies occupy a 6–12 cM locus, what alleles co-travel along each copy (for predicting withheld or missing markers), and which 0.5 cM population haplotypes nest inside (`contains_scale`) or branch off the flanks (`flank_short_ld_*`, `cross_scale_branch`) of a specific copy—especially when rescuing sparse observations. See [DEFINITIONS.md](DEFINITIONS.md) for the calibrated terminology separating short clonal haplotypes, the near-clonal `mini-Y` limit, intermittently recombining `mini-X` persistent haplotypes, broad recombining loci, and multi-chromosome ensembles.
- **Use `genetic-networks` and `genetic-network-discovery` when asking about people and pedigrees:** who shares measured IBD segments with whom, ranking closest pairwise donors inside dense hubs, reconciling specimen identities or holds, and reconstructing multi-generation family trees.

### Bringing known person relationships into a pattern-centered atlas

When pairing read-only pedigrees and measured IBD segments from `genetic-networks` with `Genetic Pattern Atlas` ([audits/PERSISTENCE_SCALE.md](audits/PERSISTENCE_SCALE.md)), match each individual's registry `master_id` through the [person query](#5-look-up-biological-person-provenance), keep repeated assays grouped, and account for connected family units before counting independent observations. Known relationships play two distinct roles depending on physical linkage:

- **On one chromosome**, inspect `competing_vertices` and their distinguishing markers alongside family evidence. For each relative, check which markers fall inside the measured segment and which were actually observed. Compare the arrangements that put the alleles on one parental copy with those that split them across both copies. Keep both possibilities open wherever the observations fit either arrangement.
- **Across chromosomes**, evaluate every constituent on the same individuals and periods, separating individuals who carry both parts from families whose members carry different parts. If you pool siblings to reconstruct a parent’s alleles, compare recovery with what independent assortment predicts for the same family sizes. To test whether an association extends beyond families, repeat the comparison among unrelated people from the same sites and then across sites.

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

Exit code `0` means the file and graph checks passed. Numerical loads also compare the marker grid of each fitted profile with its evidence block. Use the [current catalog](OPERATIONS.md#local-pattern-catalog) for new analyses and the [corrected study inputs](audits/POPULATION_INPUTS.md) for historical replays.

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

Start with the type of pattern or a region. The following vertex identifiers belong to the [current catalog](OPERATIONS.md#reproduce-the-current-catalog). Record the digest of `store/manifest.json` with any results that need to be reproduced. All commands also work as `python3 -BS -m pattern_atlas.cli` in the source checkout.

```sh
STORE=work/archives/atlas-catalog/store
pattern-atlas find "$STORE" --builder rare_pair --chrom 12
pattern-atlas find "$STORE" --builder local_combination --min-parts 3
pattern-atlas inspect "$STORE" --vertex vtx_bd2df59825ff2097 --relation contains
pattern-atlas observations "$STORE" --vertex vtx_bd2df59825ff2097 --role catalog --all --limit 0
```

The last command returns one JSON record per catalog representative. To measure how often both flanks accompany the middle of this three-part combination, count rows with `in_comparison` true. Those people match the middle and have usable observations on both sides. Divide the number with `match` true by that count. Check both `metadata.support.status` and `metadata.support.replication_provenance` before interpreting a local pattern: in the 46-panel catalog ([audits/akbari_catalog.json](audits/akbari_catalog.json)), every local category clears the `5%` shuffled-control screen (`review: []`, so `vtx_bd2df59825ff2097` carries `"status": "descriptive"`), and `replication_provenance.basis` distinguishes patterns that already clear the split-half screen on burial-site-dated genomes alone (`burial_site_replicated`, including `vtx_bd2df59825ff2097`) from those supported jointly (`component_assisted`) or exclusively (`component_only`) by site-less Akbari family components. The [original population report](audits/POPULATION.md) illustrates this calculation on the earlier fit and explains how the catalog selects representatives.

By default `observations` returns up to 25 matching people. Use `--all` for nonmatches and abstentions too, `--limit 0` to read every qualifying row or `--person-id` to see one participant's evidence regardless of support. Template scores are mixture weights. An observed allele pair has a binary score. A missing score leaves the match unknown. Reference and long-core fitting rows can be inspected separately, and only `--role catalog` reproduces local discovery.

Inspect a component directly to see its `local_cooccurrence` links. A combination points to all its parts, even if no pair received a direct link. Two allele pairs with an `overlaps` link share a marker. This link records evidence reuse only. Local patterns inherit the catalog's broad review tier, so `--strict-standard` will exclude them.

### Trace a pattern back to its carriers

For a local pattern, take a vertex from `find` and inspect its
definition before looking up people. This example uses a rare pair.
Set `RELEASE` to the [verified Genetic Networks release](https://github.com/dgoldman0/genetic-networks/blob/main/GUIDE.md#1-point-your-shell-at-a-release)
used to build the catalog. Match the SHA-256 digests of `checksums.tsv`
and `merged.jsonl` to `metadata.source_collection` and
`metadata.source_release` in the store manifest. For genotype work,
also match the [bundle](https://github.com/dgoldman0/genetic-networks/blob/main/GENOTYPES.md)
to `metadata.local_population["merge_manifest.tsv"]`.

```sh
VERTEX=vtx_dc292d1da2893215
pattern-atlas inspect "$STORE" --vertex "$VERTEX"
pattern-atlas observations "$STORE" --vertex "$VERTEX" --all --limit 0 |
  python3 -c 'import collections, json, sys
print(collections.Counter(json.loads(row)["match"] for row in sys.stdin))'
```

For this pair, `True` counts matches, `False` counts observed nonmatches
and `None` counts people without a score. Use only the first two counts
in the denominator. To check one person, pass their `master_id` to
`observations`, then match both the returned `person_id` and
`genetic_id` to the registry. The second identifier selects the assay.

```sh
MASTER=C3326
pattern-atlas observations "$STORE" --vertex "$VERTEX" --person-id "$MASTER"
ASSAY=C3326.AG.SG
awk -F '\t' -v id="$ASSAY" -v person="$MASTER" 'NR == 1 || ($1 == id && $2 == person)' \
  "$RELEASE/context/merged/historical_profiles.tsv"
```

Check the assay's review flags in `merged.jsonl`, its family and date
records in `context/merged`, and the observation's `split_role`.
Group repeated assays and connected relatives before counting independent
support. A registry member outside the store has no score here. Check the
study's own observations for people assessed separately.

A pair can be part of a larger rare cluster. To compare a fitted state
such as `h2` between studies, recover each study's ordered positions,
allele coding, marker mask, fitting roster and model revision. Compare
the fitted allele probabilities with **both** candidate states in a
two-state cluster. The suffix gives the local fit order. Leave the
correspondence open if two assignments fit equally well. Score the
whole cluster under each frozen model on the same observed markers.
A nonmatch at one pair can coexist with a high carrier probability
for the cluster.

For a group spanning several chromosomes, follow the [nested histories](HISTORY.md#query-the-cumulative-biographies)
of the subgroup and each enclosing pattern. Compare active members in
the same period, then check prediction on separate families and marker
blocks. A subgroup can predict another member even in a period when
the larger pattern omits it.

### Query the core and lineage-family surveys (archived `mini-Y` ledgers)

The [core survey](audits/MINI_Y_SURVEY.md) (which keeps its historical `mini_y` archive filenames for digest reproducibility; see [DEFINITIONS.md](DEFINITIONS.md) for the calibrated `mini-Y` vs. `mini-X` regime terminology) admits a local allele pattern when the other positions predict each hidden allele in separate ancient families. Use the [original catalog](OPERATIONS.md#original-catalog-and-linked-studies) with the companion report and tables in `audits/`. The first command lists new definitions that also have support on phased modern chromosomes. The second looks for any admitted definition that overlaps the given inclusive GRCh37 interval. The last two inspect a definition and one of the original two-marker leads.

```sh
STORE=work/archives/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store
REPORT=audits/mini_y_survey.json
pattern-atlas cores "$STORE" "$REPORT" --novel --phased
pattern-atlas cores "$STORE" "$REPORT" --chrom 1 --start-bp 19690000 --end-bp 19740000
pattern-atlas cores "$STORE" "$REPORT" --id core_373e0cfa98dde605a166
pattern-atlas cores "$STORE" "$REPORT" --id rcl_17fa7136388c8a21
```

`novel` excludes marker sets contained within either earlier catalog. A phase value of `NA` means that one or more positions could not be aligned in the modern panel. A strict call requires strong model support and can lack measurements. An exact observation requires the proposed allele at every position in one person. The ancient assay can sample either parental chromosome at each position.

Add `--evidence "$EVIDENCE"` to either lookup to read the [archived tests](audits/MINI_Y_SURVEY_REPRODUCE.md#recover-the-detailed-evidence). For a pair this returns the proposed extensions and their individual results. For a core it returns the hidden-marker comparisons and any local trees. To inspect a candidate outside the supplement, supply its chromosome as well.

```sh
pattern-atlas cores "$STORE" "$REPORT" --chrom 1 --id core_e495f1e545b4446ce50e --evidence "$EVIDENCE"
```

Use the [diploid archive](audits/MINI_Y_DIPLOID_REPRODUCE.md#recover-the-observations) to see which exact patterns the ancient genotypes place on a single copy. The first example retrieves a chromosome 8 core. The second retrieves a proposed extension from the [two-marker leads](audits/mini_y_diploid_pairs.tsv). The third lets you check the parental assignment of a branch state.

```sh
pattern-atlas cores "$STORE" "$REPORT" --id core_e7d3be93c41f90cc7e92 --diploid "$DIPLOID"
pattern-atlas cores "$STORE" "$REPORT" --chrom 7 --id core_da16e305f109c0809c19 --diploid "$DIPLOID" --evidence "$EVIDENCE"
pattern-atlas cores "$STORE" "$REPORT" --chrom 20 --id core_6d728ebe088d24c80851 --diploid "$DIPLOID"
```

Within `diploid.core`, direct, read-based and ambiguous counts use one representative per connected group. Family transmissions and imputed copies can overlap those observations. In `diploid.splits`, each four-element list follows the order 00, 01, 10, 11 after orienting both markers. A person can admit more than one possible assignment. Use `old_corrected` for the [corrected historical counts](audits/MINI_Y_DIPLOID.md#correction-to-the-earlier-historical-counts). The earlier ledger remains available as `old_recorded`. The Python equivalent is `survey.inspect(key, chrom=chrom, diploid=folder)` with a `Path` to the archive.

In Python, `CoreCatalog(Catalog.open(store), report).graph()` builds a separate [history graph](HISTORY.md) from the two paths. Import `CoreCatalog` from `pattern_atlas.cores` and `Catalog` from `pattern_atlas.history`. For each state with exact observations, read the earliest and latest sample mean dates from its timeline. Intermediate years remain unassigned and the graph contains no proposed ancestors.

### Name a branched family

Use the chromosome number, a hyphen and the first eight hexadecimal digits after `br_` to name a family definition. Keep the full identifier with all 20 digits in stored records and use it to join tables. Overlapping definitions can share a core and give different letters to the same branch.

| Example | Meaning |
|---|---|
| `1-66002b23` | Family definition `br_66002b236f45fdd15809` on chromosome 1 |
| `1-66002b23.A` and `1-66002b23.B` | The two branches of this definition |
| `1-66002b23.A[7,8]` | Only the seventh and eighth branch A markers are retained, counting from one in the definition's marker order |
| `1-66002b23.A1` | Example of the notation reserved for an established subclade of A |

Use brackets for an exact subset only when every omitted branch marker carries the opposite allele. Missing observations leave those positions unresolved. The marker numbers describe positions in the definition, without assigning an order of evolution. When an [earlier copy table](audits/BRANCH_HISTORIES.md#what-the-dates-show) uses `A1` for the first A marker alone, write that configuration as `.A[1]` to keep it distinct from a subclade.

Generate names from the complete [branched family annotations](audits/MINI_Y_FAMILIES.md#7-reproduction-and-archived-evidence) before selecting a region or evidence tier. If two names coincide on the same chromosome, the helper extends each affected prefix one digit at a time until it is unique. Use the same catalogue snapshot to look up a name again.

```python
import json
from pathlib import Path
from pattern_atlas.cores import branch_family_names

path = Path("work/archives/mini-y-families/mini_y_families_annotations.json")
tiers = json.loads(path.read_bytes())["tier2b_catalog"]
names = branch_family_names((row["chrom"], row["id"]) for rows in tiers.values() for row in rows)
print(names["br_66002b236f45fdd15809"])  # 1-66002b23
```

## 4. Inspect competing copies, cross-scale edges, and external supplements

Inspect one vertex alongside its sibling copies and incident edges in JSON, optionally attaching matching records from a manifest-pinned external supplement (`supplement_schema: 1`):

```sh
pattern-atlas inspect path/to/store --vertex vtx_...
pattern-atlas inspect path/to/store --vertex vtx_... --relation flank_short_ld_right
pattern-atlas inspect path/to/store --vertex vtx_... --relation cross_scale_branch
pattern-atlas inspect path/to/store --vertex vtx_... --supplement path/to/supplement.json
```

To verify and query a manifest-pinned external supplement directly (either annotations attached to existing catalog patterns or separate companion-scan patterns outside the catalog):

```sh
pattern-atlas supplement path/to/store path/to/supplement.json --census
pattern-atlas supplement path/to/store path/to/supplement.json --section annotations --chrom 14
pattern-atlas supplement path/to/store path/to/supplement.json --section companion --novel --json
```

To query the unified Recombination Cohesion Scale sidecar ([audits/recombination_cohesion_supplement.json](audits/recombination_cohesion_supplement.json), pinned to the current `74c8c745...` 46-panel catalog store with direct `vertex`, `rare_cluster`, and `mini_y_core` annotations plus autosomal `companion_patterns`; regenerate for another store manifest with `python3 -B audits/build_cohesion_scale.py --store path/to/store --markers path/to/markers.snp`):

```sh
pattern-atlas supplement "$STORE" audits/recombination_cohesion_supplement.json --census
pattern-atlas supplement "$STORE" audits/recombination_cohesion_supplement.json \
  --section companion --category mini_y_near_limit --chrom 12
```

`supplement` verifies that the sidecar's `store_manifest` matches the exact SHA-256 of `store/manifest.json` before returning rows, keeping external analyses strictly decoupled from `schema: 1` catalog records.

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

For an evaluated benchmark, start with `eval_aggregates` in `build_report.json`. Then open `eval_cores.tsv` to see which regions account for the difference between two methods. Each row identifies a core by chromosome and map coordinates. Use `n_copies` to distinguish single and competing components and `n_eval_pos` to check how many supported nominations contributed to the comparison.

- **Predict a withheld allele.** Compare leave-one-block-out Brier score under competing copies (`brier_mc_loo`) against single consensus (`brier_cons`), best individual donor (`brier_mp_loo`), and reference frequency (`brier_ref`), then compare `brier_mc_blend_loo` against `brier_mc_loo` on the same cores to isolate the interior blend. The [autosomal audit](audits/AUTOSOMES.md) details the one-centimorgan holdout scheme.
- **Rank people nominated by the regional screen.** Compare `auc_mc_sum_net` against ancestry components (`auc_pc_net`), consensus (`auc_cons_net`), and best donor (`auc_mp_net`). Because a regional nomination can span a wider interval than a measured match, inspect source coordinates before concluding that a match covers the core.
- **Test whether the flanks improve ranking.** Compare `auc_sp_mc_net` with `auc_sp_gated_flank_net` for masked cores and `auc_mc_sum_net` with `auc_fu_gated_flank_net` for full cores. Each flank can add support independently. Check the corresponding wins, ties and losses in `eval_aggregates` to see how consistently the change helps.

Before combining evidence across vertices, call `store.check_disjoint_evidence(vertex_ids)` to identify shared `EvidenceBlock` IDs. Check overlapping markers and shared upstream screens as well. For a selection hypothesis, use the [sweep controls](audits/SWEEPS.md) to compare persistence against regions of similar recombination rate and marker density, then examine changes in frequency after accounting for ancestry.

The [descriptive catalog](OPERATIONS.md#local-pattern-catalog) includes all eligible contributors under its review rules and projects alternate maps using physical coordinates. Each pattern records the review criteria used to fit it. Use a benchmark build with reserved families for held-out prediction.

## 7. Build a multi-scale store

The [full population procedure](OPERATIONS.md#local-pattern-catalog) uses `builders.populate` with the parent fitted to the same collection. The `run_build` examples below fit short templates and long segments from scratch.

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
