# Cross-scale AtlasStore (schema v2) and *cis* integration on chromosomes 20–22

## Question and decision

Can a single leak-free graph store (`CrossScaleStore`, schema v2) link patterns learned at two distinct biological scales—0.5 cM population-scale haplotypes (`short_ld_v1`) and multi-cM IBD founder cores (`ibd_clade_v2`)—and does their *cis* integration improve held-out carrier recovery, allele prediction, flanking-extension prediction, or copy differentiation beyond what either builder achieves independently and beyond out-of-chromosome ancestry PCs (`chr1–19`)?

The [first dual-builder pilot](../atlas/README.md) showed that both scales carry genuine local information on chromosomes 20–22 (`99/167` short-LD windows beat `chr1–19` PCs on masked markers; `ibd_clade_v1` cores beat `chr1–19` PCs on same-network carrier AUC `0.8985` vs. `0.8156` and allele prediction `13/19` cores), while exposing three concrete limits:

1. **Cross-view isolation blocked cross-scale edges:** schema v1 prohibited edges linking a `short_ld_v1` vertex to an `ibd_clade_v1` vertex.
2. **Heterogeneous IBD clusters trailed `max_pair`:** pooling up to 12 cluster contributors into one consensus core yielded `0.8985` vs. `0.9300` same-network AUC and `-0.002098` held-out allele Brier relative to `max_pair`.
3. **Single-scale IBD flanks were data-starved:** with only 3–12 fit contributors per cluster, only `6` variable-length IBD flanking branches reached evaluation support (`2/6` beat `pc_tech`).

This study leaves `atlas/` completely unchanged and tests whether generalizing the store to allow leak-free cross-scale projections and edges resolves those three bottlenecks on chromosomes 20, 21 and 22 (`243.8 cM`, `16,156` transversions).

## Leak-free cross-scale store contract (schema v2)

`cross_scale/store.py` extends the four durable layers (`EvidenceBlock`, `PatternVertex`, `PersonPatternIncidence`, `PatternEdge`) with an explicit `person_registry` enforcing global biological-person and atomic nuclear-family isolation across all views:

- **Vertex fit provenance (`vertex.view_name`):** Records the independent cohort (`non_ibd_catalog` for `short_ld_v1`; `ibd_clusters` for `ibd_clade_v2`) that learned the vertex. Atomic vertices may reference only `reference`, `catalog`, or `fit` blocks.
- **Cross-scale projection & edges:** Any vertex may be projected onto a unified downstream cohort (`unified_ibd`) and connected to vertices from another builder via typed edges (`contains_scale`, `flank_short_ld_left`, `flank_short_ld_right`, `cross_scale_branch`), provided **zero** `discovery` or `evaluation` individuals—and **zero** members of their nuclear-family units (`parent_child`/`full_sibling`)—ever appeared in either endpoint's fit blocks.

## Unified five-role partition (zero cross-scale leakage)

Using only the pinned public `genetic-networks` release (`5b5f6c49...`) and `merged_45panel/panel.tsv` roster (`11,215` eligible reviewed individuals grouped into `10,381` atomic nuclear-family units), `cross_scale/roster.py` assigns every eligible biological individual to **strictly one** global role (fresh hash salts `95001`–`95003`):

1. **Non-IBD pool** (connected components with zero `chr20–22` regional intervals):
   - **`reference`** (~20% of non-IBD components, all family members kept together): allele frequencies for both builders plus `chr1–19` out-of-chromosome `PC1..PC10` (thinned 0.25 cM transversions, observed-marker ridge projection $\lambda = 0.01$).
   - **`catalog`** (~20% of non-IBD components, one representative per component sorted by `SHA-256("95001|" + genetic_id)`, disjoint from `reference` and 100% disjoint from every chr20–22 IBD component): learns the frozen `short_ld_v1` 0.5 cM multi-marker haplotype library across chr20–22 (`K = 1..4` templates + background by BIC).
2. **Unified IBD + control cohort** (all `chr20–22` IBD participants plus the remaining ~60% of non-IBD family units, grouped atomically by `parent_child`/`full_sibling` unit via `SHA-256("95003|" + unit) % 100`):
   - **`fit`** (`0–49`): discovers multi-cM IBD cores, fits copy-resolved `ibd_clade_v2` competing copy models, and estimates each core's interior `contains_scale` and flanking `flank_short_ld_left`/`flank_short_ld_right` cross-scale signatures.
   - **`discovery`** (`50–74`): fits logistic combination weights and `pc_tech` baselines, selects cross-scale flanking links, and freezes the discovery seal before touching `evaluation`.
   - **`evaluation`** (`75–99`): held out completely until discovery is sealed.

## Copy-resolved `ibd_clade_v2` and *cis* cross-scale integration

### Test A: Copy-resolved scoring and interior cross-scale mosaic (`contains_scale`)

For every multi-cM core `[start_cm, end_cm)` discovered on `fit` (`>= 6 cM`, `>= 3` fit contributors, `>= 25` eligible transversions):

1. **Copy-resolved model (`ibd_v2_copy`):** Fit the 1-copy quadrature EM consensus (`ibd_v1_consensus`) AND the exact unordered two-copy contributor partition mixture (`copies/partition.py`, up to 8 highest-coverage fit contributors, retaining both competing copy vertices whenever $\Delta \text{LL} \ge 3.0$ and each copy has $\ge 2$ contributors). Score targets with the integrated copy-mixture log-likelihood ratio (`copies/partition.py` `scores()`), which evaluates both copies without forcing heterogeneous clusters into one average haplotype.
2. **Interior cross-scale composition (`contains_scale`):** Project the core's `fit` contributors onto every overlapping 0.5 cM `short_ld_v1` window inside `[start_cm, end_cm)`. Emit `contains_scale` edges linking the core to each 0.5 cM template enriched among fit contributors (mean contributor responsibility $\ge 0.20$ and $\ge +0.10$ above `reference` prior). Build a cross-scale interior predictor (`cross_scale_interior`) that combines each marker's `ibd_v2_copy` posterior with the core's `contains_scale` `short_ld_v1` template predictive probability—specifically lending local LD strength where fit contributors are sparse—with blending weight calibrated strictly on `discovery`.
3. **Leak-free held-out evaluation (1A):** On every core with $\ge 1$ non-close `evaluation` cluster carrier (`>= 20` observed markers):
   - **Same-network and global carrier AUC:** Compare `pc_tech`, `ibd_v1_consensus`, `max_pair`, `ibd_v2_copy`, and `cross_scale_interior` (core + interior `short_ld` match score).
   - **Strict leave-one-1cM-block-out allele Brier score:** Predict observed markers inside each 1 cM block $b$ of every held-out carrier while selecting best single donor (`max_pair`), copy mixture weights (`ibd_v2_copy`), and interior `short_ld` weights using **only the other blocks $b' \ne b$** (eliminating in-block selection bias for all methods equally!). Compare against `reference`, `pc_tech`, `ibd_v1_consensus`, and `max_pair`.

### Test B: *Cis* flanking cross-scale integration (`flank_short_ld_left` / `flank_short_ld_right`)

For every multi-cM core `[start_cm, end_cm)`, inspect all populated 0.5 cM `short_ld_v1` windows within 6 cM on the left (`[start_cm - 6, start_cm)`) and 6 cM on the right (`[end_cm, end_cm + 6)`):

1. **Flanking edge discovery (`fit` + `discovery` only):** For each flanking 0.5 cM template $h$, compute its enrichment among the core's `fit` contributors relative to `reference` mean responsibility. Retain templates with `fit` mean responsibility $\ge 0.25$ and enrichment $\ge +0.12$ as native `flank_short_ld_left` / `flank_short_ld_right` edges (preserving competing templates in that window plus `unextended`).
2. **Endpoint B1 (Does the IBD core predict flanking `short_ld` haplotypes & alleles beyond `chr1–19` PCs?):**
   - For every core with $\ge 1$ flanking `short_ld` edge and sufficient `discovery` support ($\ge 10$ predicted carriers or $\ge 2$ true `discovery` cluster members), test on held-out `evaluation` individuals whether adding the core's `ibd_v2_copy` score improves prediction of the flanking 0.5 cM `short_ld` haplotype responsibility AND raw flanking alleles (`[start_cm - 6, start_cm)` / `[end_cm, end_cm + 6)`) beyond `pc_tech` (and beyond `ibd_v1` single-scale flanking branches, explicitly counting evaluable cores for both!).
   - Compare observed held-out gain against **199 PC-stratified permutations** shuffling the core score within fine `PC1..PC4 + assay + coverage` strata.
3. **Endpoint B2 (Do flanking `short_ld` signatures recover sparse/masked core carriers?):**
   - Mask 50% of markers inside each evaluated IBD core on `evaluation` (deterministic hash mask simulating sparse ancient DNA) and test whether combining the sparse core score (`ibd_v2_copy` on 50% markers) with the core's `flank_short_ld` match score improves **same-network carrier AUC** over the sparse core alone and over `pc_tech` (and report the same test on 100% natural core coverage).

### Test C: Extension and copy differentiation across a shared core

1. **Endpoint C1 (Flanking `short_ld` $\to$ Competing core copy differentiation):** On every core with a supported two-copy split (`copy_a` vs `copy_b`, $\Delta \text{LL} \ge 3.0$), record each copy's flanking `short_ld` profile on `fit` contributors (`cross_scale_branch` edges). On held-out `evaluation` individuals assigned confidently to `copy_a` or `copy_b` by their core markers (`|llr_a - llr_b| >= 2.0`), test whether the **flanking `short_ld` haplotypes alone** (using zero markers inside the core!) predict `copy_a` vs `copy_b` above `pc_tech` (ROC AUC and Brier gain).
2. **Endpoint C2 (Left-flank `short_ld` $\to$ Right-flank `short_ld` coupling among core carriers):** Across cores carrying supported flanking `short_ld` templates on both sides, test among `evaluation` core carriers (top carriers by `ibd_v2_copy`, strictly disjoint from `fit`) whether left-flank `short_ld` responsibilities predict right-flank `short_ld` responsibilities beyond `pc_tech`.

## Pre-registered acceptance criteria

Freeze the discovery seal (`lock` stage) before opening `evaluation` (`test` stage), and verify byte-for-byte determinism across `primary` (6 workers) and `repeat` (3 workers).

| Criterion | Pass threshold | What it tests |
|---|---|---|
| **Store v2 cross-scale integrity** | Both builders populate one `CrossScaleStore` with $> 0$ native cross-scale edges, pass `validate()` with zero person/family leakage, and match byte-for-byte across worker counts. | Architecture supports leak-free cross-scale graphs. |
| **A1 Copy-resolved carrier recovery** | Across evaluated cores ($\ge 15$), `ibd_v2_copy` beats `ibd_v1_consensus` on mean same-network AUC and narrows/closes the gap to `max_pair` (report exact gains and losses). | Copy resolution solves multi-copy pooling loss. |
| **A2 Cross-scale interior allele gain** | Strict leave-one-block-out allele Brier score of `cross_scale_interior` beats BOTH `pc_tech` AND `ibd_v1_consensus` (and explicitly report gain/loss vs. leave-one-block-out `max_pair` and `ibd_v2_copy`). | Short-LD population catalog adds local LD information inside sparse IBD cores. |
| **B1 Core $\to$ flanking `short_ld` gain** | Positive mean held-out Brier gain over `pc_tech` on flanking `short_ld` prediction across frozen core–flank links, with family-wise PC-stratified $p_{\max} \le 0.05$ on at least one link and strictly higher coverage than single-scale IBD flanks. | Multi-cM founder cores couple to flanking population-scale haplotypes beyond macro-PCA. |
| **B2 Flanking `short_ld` boosts sparse core recovery** | Under 50%-masked core coverage, adding flanking `short_ld` signatures improves mean same-network carrier AUC over sparse `ibd_v2_copy` alone (with positive gain on $> 50\%$ of evaluated cores). | Short-LD flanks rescue sparse multi-cM core recovery. |
| **C1 Flanking `short_ld` distinguishes core copies** | On two-copy cores with evaluable held-out `copy_a`/`copy_b` carriers, flanking `short_ld` alone predicts copy identity with mean AUC $> 0.60$ and positive Brier gain over `pc_tech`. | Population-level flanking haplotypes distinguish competing extensions/copies of a shared core. |

Every pass, miss, unsupported core, and loss against simpler baselines is recorded in the compact evidence tables without post-hoc threshold edits.
