# Inference-agnostic atlas store and dual-builder pilot on chromosomes 20–22

## Question and decision

Can a single inference-agnostic graph store host two biologically distinct vertex regimes—IBD-seeded multi-centimorgan clade haplotypes (`ibd_clade_v1`) and short-LD population-scale haplotypes (`short_ld_v1`)—and do either or both carry predictive information on held-out ancient genomes beyond continuous genome-wide ancestry principal components and pairwise or single-marker baselines?

The prior [empirical search](../empirical/README.md) exposed a biological scale mismatch. Its three-marker shortcut (`observed`) recovered 22/22 cross-site associations driven by high-variance single markers acting as ancestry-informative proxies (`0/22` survived local controls, `0/22` showed diagonal interaction), while its multi-marker sequence engine (`template`) multiplied three 6 cM blocks across 22 cM on unrelated individuals and lost all `8,878` comparisons to insufficient support (maximum smallest-cell mass `0.475` against a `12.0` floor). Before scaling a populated atlas to all 22 autosomes, this pilot tests whether the durable four-record schema in [DESIGN.md](../DESIGN.md) supports pluggable vertex builders at their matching biological scales on a bounded three-chromosome slice.

The pilot restricts vertex construction to **chromosomes 20, 21 and 22**, chosen *a priori* as the three shortest autosomes (243.8 cM total, 16,156 transversions in the pinned map, three cross-chromosome pairs: `20–21`, `20–22`, `21–22`). Continuous genome-wide ancestry principal components (`PC1..PC10`) are computed strictly from **chromosomes 1–19**, preventing genotype leakage between the ancestry baseline and any tested vertex.

## Inference-agnostic store contract

The durable store (`atlas/schema.py`, `atlas/store.py`) persists four versioned record layers in gzip-compressed canonical JSONL alongside a SHA-256 `manifest.json` and optional deterministic `profiles.npz` outside Git:

| Layer | Role | Enforced invariants |
|---|---|---|
| `EvidenceBlock` | Immutable coordinate window, marker digest, pinned source release/panel, `view_name`, and `split_role`. | Every block belongs to one `view_name` and one `split_role` (`reference`, `catalog`, `fit`, `discovery`, `evaluation`). |
| `PatternVertex` | Versioned pattern node (`core_segment`, `branch_extension`, `local_haplotype`, `compound_branch`, `cross_chrom_module`) with boundary uncertainty and `competing_set_id`. | No vertex may reference an `evaluation` block; atomic vertices reference only `reference`, `catalog`, or `fit` blocks. |
| `PersonPatternIncidence` | Biological-person (`master_id`) weighted link to a vertex over one evidence block, preserving competing copy posteriors, `llr`, `n_obs_markers`, and `supported`. | Within each `view_name`, every `person_id` belongs to strictly one `split_role`. Zero observed markers force `supported=False`, `llr=0.0`, and `posterior_any=None`. |
| `PatternEdge` | Typed link (`contains`, `overlaps`, `left_branch`, `right_branch`, `junction`, `competing_copy`, `cross_chrom_cooccurrence`, `module_member`) with explicit `competing_alternatives` including `no_connection`. | All endpoint vertices and evidence blocks must exist within the same `view_name`; queries check block overlap before combining evidence. |

No fixed interval grid, odd/even chromosome split, or fixed partition family (such as the 14 four-cell contrasts) enters the store schema. Builders conform to a narrow `AtlasBuilder` interface and append records through `AtlasStore` without modifying the core schema or evaluators.

## Independent inputs and two study views

The pilot binds the frozen public `genetic-networks` release (`5b5f6c49...`), the pinned Discovery toolkit (`e01ce82b...`), and the Study 71 45-panel merged bundle (`merged_45panel/panel.tsv`, `markers.snp`, `panel.npz`) recorded in [dependencies.tsv](dependencies.tsv) and [multilocus/inputs.tsv](../multilocus/inputs.tsv). Identity screening admits primary unflagged profiles with zero held pairs via `Registry.screen()`, giving `11,215` eligible biological individuals. All genotype inputs are read-only autosomal transversions (excluding chr6 25–35 Mb and chr8 7–13 Mb).

Because IBD-clade structure requires keeping connected relatives in view while unrelated population structure requires site and component independence, `atlas/roster.py` builds two disjoint study views from metadata alone before opening the genotype matrix:

1. **View 1 (`unrelated_sites`, for `short_ld_v1`):** Join all `panel.links`, `regional_intervals.jsonl` pairs, and `relationships.tsv` edges into connected components and pick one eligible representative per component by `SHA-256("94001|" + genetic_id)`. Exclude empty/unknown sites and mean dates from `1900 CE` onward, cap at 8 representatives per normalized site, and allocate whole normalized sites by `SHA-256("94002|" + site) % 100`: `0–11` (`reference`), `12–23` (`catalog`), `24–61` (`discovery`), and `62–99` (`evaluation`). Using fresh hash salts keeps this split independent of prior empirical discovery.
2. **View 2 (`ibd_clusters`, for `ibd_clade_v1`):** Retain all eligible individuals, grouping `parent_child` and `full_sibling` pairs from `relationships.tsv` into atomic nuclear-family units so close relatives never straddle fitting and evaluation. Individuals in components with zero `chr20–22` regional intervals and `SHA-256("94003|ref|" + unit) % 100 < 30` form the View 2 `reference` panel. All remaining family units (both `chr20–22` IBD participants and outside controls) are allocated by `SHA-256("94003|" + unit) % 100`: `0–49` (`fit`), `50–74` (`discovery`), and `75–99` (`evaluation`).

The unit of contribution in View 1 is the archaeological site (and one person per connected component); the unit of contribution in View 2 is the nuclear-family unit.

## Out-of-chromosome ancestry PCs and shared baselines

For each view separately, `atlas/baselines.py` selects thinned autosomal transversions on **chromosomes 1–19** using only that view's `reference` individuals ($\ge 40\%$ callability, minor allele frequency $\ge 0.05$, one highest-callability marker per 0.25 cM bin). It fits a 10-component SVD on the standardized `reference` matrix (`0 -> 0`, `1 -> 0.5`, `2 -> 1`, missing mean-centered to `0`) and projects every individual in that view onto `PC1..PC10` by **observed-marker ridge projection** ($(V_{O_i}^T V_{O_i} + \lambda I)\hat{s}_i = V_{O_i}^T z_{i,O_i}$ with $\lambda = 0.01$ on orthonormal loadings $V$), preventing low-coverage ancient profiles from shrinking toward the origin while stabilizing ultra-low-coverage profiles.

Every binary or probabilistic target $y \in [0, 1]$ evaluated on `evaluation` is scored with L2-regularized logistic models ($\lambda = 1.0$) fitted strictly on `discovery`:

- `pooled`: constant discovery prevalence.
- `pc_tech`: `PC1..PC10` (chr1–19) + assay class (`1240K`, `shotgun`, `other`) + standardized chr1–19 callability.
- `pc_tech_comp`: `pc_tech` plus the study comparator (`best_single_snp` in the vertex window for View 1; `max_pair` or `pairwise_ibd_any` for View 2).
- `pc_tech_pattern`: `pc_tech` plus the atlas pattern vertex (or compound branch) score.

Prediction quality is reported as held-out weighted Brier score (mean squared prediction error) and Brier gain (`loss(comparator) - loss(model)`, positive favors the model), paired with site-clustered or family-unit bootstrap 95% intervals.

To avoid the singleton freezing of exact site-string shuffles, permutation controls group individuals within `(assay_class, coverage_tertile)` into fine ancestry strata of target size ~16 via recursive median splits along `PC1..PC4`, ensuring nearly all individuals have ancestry-matched exchange partners. Each permutation (`N = 199`, deterministic seed `94004`) shuffles chromosomes independently across strata in `discovery` and `evaluation`, repeating candidate selection and scoring to form a family-wise maximum-adjusted probability $p_{\max} = (1 + \#\{\text{perm} \ge \text{obs}\}) / (1 + 199)$ at error budget $\alpha = 0.05$.

## Pluggable vertex builders

### Builder 1: `ibd_clade_v1` (View 2, IBD-seeded multi-cM haplotypes and branches)

1. **Core discovery (`fit` only):** Build the regional-interval overlap graph among `fit` individuals on 2 cM bins across chr20–22. Merge contiguous overlapping bin components ($\ge 3$ `fit` people, adjacent member Jaccard $\ge 0.50$) spanning $\ge 6\text{ cM}$ into maximal 8–12 cM core peaks, deduplicating cores on the same chromosome that share $\ge 70\%$ fit members and $\ge 50\%$ cM span.
2. **Core haplotype fit and competing two-copy check:** Reconstruct each core's haploid allele posterior using the calibrated 20-point Gauss-Legendre quadrature EM model (`carriers/model.py`, `error=0.005`, `drift=0.015`, 1 cM tempered blocks) against View 2 `reference` frequencies. Test unordered two-copy partitions (`copies/partition.py`) across up to the 8 highest-coverage `fit` contributors; when the best split with $\ge 2$ contributors per copy improves log-likelihood by $\ge 3.0$ over the single consensus, store both copy vertices alongside the consensus in one `competing_set_id` with a `competing_copy` edge.
3. **Variable-length flanking branches:** Walk outward left and right from each core in 2 cM steps up to 16 cM. Record boundary uncertainty `[last_supported_cm, first_unsupported_cm]` where contributor consensus support drops. When $\ge 4$ fit contributors continue $\ge 4\text{ cM}$ past the core and separate into $\ge 2$ subgroups of size $\ge 2$ (by regional-interval divergence or flanking genotype partition $\Delta \text{LL} \ge 2.0$), fit variable-length `branch_extension` vertices (`left_branch`/`right_branch` edges) with an explicit `unextended` alternative.
4. **Endpoints:**
   - **1A (Held-out carrier recovery & allele prediction):** Across cores with $\ge 1$ non-close `evaluation` cluster member and $\ge 20$ observed markers, compare carrier AUC and Brier gain (against matched outside `evaluation` controls) for `atlas_core` (`pattern_hmm`, `pattern_sum`), `pc_tech`, and `max_pair`. Compare masked observed-allele Brier loss on held-out cluster members against `reference`, `pc_tech`, and `max_pair`.
   - **1B (Flanking continuation):** Across cores with supported `branch_extension` vertices, test whether the core carrier score predicts held-out flanking continuation above `pc_tech`.
   - **1C (Cross-chromosome clade co-occurrence):** On `discovery`, screen cross-chromosome core pairs (`chr20–21`, `20–22`, `21–22`) with $\ge 8$ predicted carriers ($\text{pattern\_hmm} \ge 2.0$) of each vertex, ranking by deviance gain over `pc_tech` and freezing up to 15 pairs per chromosome pair before touching `evaluation`. Test held-out Brier gain over `pooled`, `pc_tech`, and `pc_tech + pairwise_ibd_any`, plus 199 PC-stratified permutations.

### Builder 2: `short_ld_v1` (View 1, 0.5 cM multi-marker haplotypes and 1.5 cM branches)

1. **Local haplotype learning (`catalog` only):** Partition chr20–22 into non-overlapping **0.5 cM** windows containing $\ge 12$ eligible transversions ($\ge 30\%$ callability, $0.03 \le p_m \le 0.97$ in View 1 `reference`). Fit $K \in \{1, 2, 3, 4\}$ local sequence templates plus background via spectral-initialized EM ($\epsilon = 0.005$); choose $K$ maximizing BIC subject to $\Delta \text{BIC} \ge 10.0$ and minimum effective carrier mass $\ge 10.0$ per template. Record each template as a `local_haplotype` vertex sharing one window `competing_set_id`. Projection requires $\ge 6$ observed markers (`supported=True`).
2. **Endpoints:**
   - **2A (Within-window local LD coherence):** Mask every fourth marker (25%) per populated 0.5 cM window on `evaluation`, project onto the remaining 75% ($\ge 6$ observed calls), and compare held-out Brier score on the masked 25% against `reference` frequency and `pc_tech` (fitted per marker on `discovery`).
   - **2B (1.5 cM multi-block support):** Connect consecutive triples of populated 0.5 cM windows (1.5 cM total) into `compound_branch` candidates and count combinations achieving $\ge 15$ effective carriers on `discovery`.
   - **2C (Unrestricted cross-chromosome co-occurrence):** Screen all cross-chromosome `local_haplotype` pairs (`20–21`, `20–22`, `21–22`) with $\ge 20$ effective carriers of each vertex on `discovery`, freezing up to 15 nominations per chromosome pair under each track before touching `evaluation`:
     - **Track R (Raw):** ranked by raw standardized cross-chromosome association on `discovery`.
     - **Track A (Ancestry-adjusted):** ranked by deviance gain over `pc_tech` on `discovery`.
     - **Track B (1.5 cM compound branches):** ranked by deviance gain of adding a 1.5 cM `compound_branch` on top of `pc_tech` plus its central 0.5 cM vertex on `discovery`.
     Evaluate every frozen nomination on `evaluation` against `pooled`, `pc_tech`, `pc_tech + best_single_snp` (strongest single marker in the source window on `discovery`), and 199 PC-stratified permutations ($p_{\max} \le 0.05$).

## Stopping rules and acceptance criteria

Freeze the discovery ledger and SHA-256 seal (`lock` stage) before opening `evaluation` (`test` stage). Run the full build and test twice with different worker counts (`primary` with 6 workers, `repeat` with 3 workers) and require byte-for-byte agreement across store manifests, compressed tables, and summary metrics.

| Criterion | Pass threshold | Interpretation if missed |
|---|---|---|
| **Store integrity & determinism** | Both builders populate one `AtlasStore`, pass `validate()`, and match byte-for-byte across worker counts. | Architecture bug; halt before scaling. |
| **1A IBD core recovery** | $\ge 15$ cores with held-out non-close carriers; mean carrier AUC gain $\ge +0.05$ over `pc_tech`; positive mean allele Brier gain over `reference` and `pc_tech`. | Multi-cM IBD vertices lack predictive utility over ancestry PCs. |
| **1C IBD cross-chrom co-occurrence** | $\ge 1$ frozen pair with positive `evaluation` Brier gain over `pc_tech` and $p_{\max} \le 0.05$ (separately report gain over `pairwise_ibd_any`). | Cross-chrom IBD sharing on chr20–22 is explained by macro-ancestry or lacks power. |
| **2A Short-LD local coherence** | Positive mean masked-marker Brier gain over `reference` and `pc_tech`, with $> 80\%$ of populated windows beating `pc_tech`. | 0.5 cM templates reflect only global ancestry rather than local haplotype LD. |
| **2B 1.5 cM branch support** | $> 0$ supported `compound_branch` candidates (report raw count against `empirical`'s `0/8,878`). | Multi-block recombination or sparsity still prevents compound branches at 1.5 cM. |
| **2C Short-LD beyond-PCA cross-chrom** | $\ge 1$ frozen pair in Track A or B with positive `evaluation` Brier gain over `pc_tech` and `pc_tech + best_single_snp`, and $p_{\max} \le 0.05$. | Unrelated cross-chromosome correlation on chr20–22 is accounted for by chr1–19 ancestry PCs rather than extra haplotype structure. |

Every pass, failure, abstention, unsupported comparison, and loss against simpler baselines is preserved in the compact evidence tables. Exploratory post-scoring inspections stay separate from the frozen primary decisions.
