# Copy-Constrained Single-Chromosome Sparsity Repair Using Close Kin: Pre-Registered Design

## Scientific question and disclosure of prior inspections

Completed audits across `genetic-pattern-atlas` and `adna-cross-site-kinship` establish a sharp contrast between multi-chromosome and single-chromosome persistence. Across unlinked chromosomes (`PERSISTENCE_SCALE.md`, Module B), pooling multiple children recovers more of a parent's carried subset solely through passive Mendelian assortment (`p = 0.262` when weighting all ten independent family components equally), while unconstrained network heuristics over long `6–12 cM` cores barely improve on the single strongest donor (`AUTOSOMES.md`: `-0.1%` mean Brier error, `109` wins vs. `121` losses). On individual chromosomes (`PERSISTENCE_SCALE.md`, Module A), however, tightly linked `cis` patterns (`mini_y_47`, `study73_tier1`, `local_comb_cis`) localize to single chromosome copies (`S0_copy`), keeping `3.6×–6.0×` higher adjusted cross-half coherence among relatives buried at different sites than among unrelated neighbors in the same cemetery (`Holm p = 0.008–0.009`).

This study executes **deferred Module C** from [PERSISTENCE_SCALE_DESIGN.md](PERSISTENCE_SCALE_DESIGN.md) and **Proposal C** from the December 2026 synthesis: **when we reconstruct sparse single-chromosome observations using close known kin, where does combining relatives genuinely improve over both the strongest single relative and matched unrelated controls, and when does blind kin pooling degrade accuracy?**

### Disclosure of prior feasibility inspections

Before pre-registering this design, a read-only feasibility pass inspected family denominators outside the two dominant Carpathian components (`comp 51` Mödling/Leobersdorf/Kunszállás and `comp 8235` Rákóczifalva), a `chr 21–22` `2 cM` parental-block pilot, and a masked-marker sanity check across `deep31`, `reg29`, and `s73_tier1`. That pilot indicated: (i) `62` multi-child parents (`34` components) and `239` multi-IBD focal individuals (`81` components) remain outside `carpathian_migration`; (ii) on `chr 21–22`, exchangeable Mendelian diploid Bayes across multiple children outperformed both `best_child` and matched same-site unrelated `k`-groups while tying a simple sibling-IBS copy-state model on unphased marginal parental draws; and (iii) on masked core markers, requiring an `IBD`-spanning relative lowered Brier error beyond `focal_EM` across all three sets (most strongly on `reg29`), whereas blind 1st-degree kin slightly degraded tight `deep31` cores.

To prevent pilot peeking from inflating confirmatory inference, **Module C1 evaluates the `20` strictly unpeeked autosomes (`chr 1–20`) as its primary confirmatory endpoint** alongside the full `22`-autosome summary (`chr 1–22`), and **Module C2 adds previously uninspected component-clustered bootstrap inference, log-loss calibration, opposite-copy flanking abstention checks, co-parent-conditioned copy-state phasing, and frequency-matched single-SNP trio error controls**.

## Pinned public inputs and strict split isolation

All primary computations operate read-only on frozen, SHA-256-verified public inputs via `pattern_atlas.research.inputs.load_catalog` and `pattern_atlas.adapters.discovery`:

| Input | Exact role | Verified SHA-256 |
|---|---|---|
| `atlas-catalog/store/manifest.json` | Frozen 22-autosome pattern catalog (`13,152` dated people) | `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` |
| `genetic-networks/releases/.../checksums.tsv` | Frozen 45-panel network, IBD segments, pedigrees, and reviews | `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` |
| Genotype bundle (`merge_manifest.tsv`, `panel.npz`, `panel.tsv`, `markers.snp`) | Tàrrega-inclusive packed AADR genotypes (`8baa81f0...`) | Verified by `load_catalog` pins |
| Study 73 `all_rare_haplotypes.tsv` | `122` unique Tier-1 (`m >= 3`) regional rare clusters (`123` states) | `66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58` |
| Study 91 `core_triage.tsv` | Positions, columns, and minor bits for `deep43` and `reg58` | Pinned at runtime in `kin_repair.json` |
| Study 92 `locus_inventory.tsv` | Greedy `100 kb` locus representatives (`deep31` and `reg29`) | Pinned at runtime in `kin_repair.json` |
| Separate refit sensitivity (`5d425938...` + `fd031e7b...`) | Read-only sensitivity slice (`13,153` people, `+63` Rákóczifalva windows) | Kept strictly separate from primary scoring |

### Split isolation and stratification rules

1. **Zero `catalog` contamination:** All two-copy haplotype models (`fit_rare_cluster`) are fitted strictly on `catalog` (`8,273` people) and reference allele frequencies (`p_ref`) strictly on `reference` (`2,069` people). Every evaluated focal individual, parent, child, trio, and close-kin donor comes strictly from held-out `fit` (`2,810` people).
2. **Disjoint-component unrelated controls:** Unrelated same-site comparators (with same-panel fallback when a site has insufficient disjoint people, fallback rate logged explicitly) are sampled deterministically via SHA-256 seeds strictly from **disjoint conservative connected components** in `fit + reference`, never `catalog`.
3. **Geographic concentration strata & component-equalized inference:** Every primary metric is reported across three strata:
   - `all_fit`: all qualifying held-out `fit` units,
   - `excl_top2_carpathian`: excluding the two largest multi-child components (`comp 51` Mödling/Leobersdorf/Kunszállás and `comp 8235` Rákóczifalva),
   - `leave_carpathian_out`: excluding all `primary_panel == "carpathian_migration"` individuals.
   Primary statistical inference uses **component-equalized weights** (each independent connected component receives equal total weight) with **`1,000` component-clustered block bootstraps**, reported alongside unweighted pooled totals and paired per-component win/loss counts.

## Module C1 — Contiguous withheld parental block reconstruction (`1 cM` and `2 cM`)

For every held-out multi-child parent $u$ (`k >= 2` directed children in `fit`) and non-overlapping `1 cM` and `2 cM` blocks of unmasked `1240K` autosomal transversions (`>= 20` markers per block):
- **Eligibility:** Parent $u$ has `>= 15` observed single-draw transversions (held out strictly as truth $y \in \{0, 1\}$, never inspected during child selection or copy classification); `>= 2` children each have `>= 5` observed transversions in the block; and `>= 2` matched disjoint-component unrelated comparators each have `>= 5` observed transversions.
- **Blind strongest-child selection:** Select the strongest single child strictly by total block coverage across all markers in the block, with zero access to the parent's observation mask.
- **Evaluation slices:** Score every model on (i) **whole block** (all parent-observed sites), (ii) **gap sites** (parent-observed sites *missing* in the strongest child yet observed in `>= 1` other child), and (iii) **both-observed sites** (parent-observed sites covered by both the strongest child and `>= 1` other child).
- **Five comparators (Brier score and Bernoulli log-loss):**
  1. `ref_freq`: smoothed `reference` allele frequency $p_j$.
  2. `unrel_k`: exact Mendelian diploid Bayes applied to the matched disjoint-component unrelated `k`-group (plus empirical shrunk unrelated frequency `unrel_shrink`), separating local population affinity from biological inheritance.
  3. `best_child`: exact single-child diploid Bayes $P(y_j = 1 \mid c_{\text{best},j}) = 0.25\,c_{\text{best},j} + 0.75\,p_j$ where observed, falling back to $p_j$ on gap sites.
  4. `sib_exchangeable_bayes`: exact diploid Mendelian Bayes over parental genotype $Z_j \in \{0, 1, 2\}$ with Hardy–Weinberg prior $[(1-p_j)^2, 2p_j(1-p_j), p_j^2]$ and emission $P(c_{ij}=1 \mid Z_j=z) = \frac{z}{4} + \frac{1}{2}p_j$ pooled across all observed children.
  5. `sib_copy_state_bayes`: ordered parental chromosome-copy model $(g_{A,j}, g_{B,j}) \in \{0,1\}^2$ grouping each additional child relative to `best_child` strictly from child–child shared observed sites inside the block (`same_copy` vs. `opp_copy` vs. `unknown`).
- **Module C1b (Co-parent-conditioned copy-state reconstruction on multi-child couples):** Across the `35` held-out M+F multi-child couples (`10` outside `carpathian_migration`), evaluate whether conditioning child likelihoods on the **recorded co-parent's observed calls** (explicitly resolving which allele each child received from the focal parent vs. the co-parent, and separating same-copy vs. opposite-copy siblings on the focal parent's two chromosomes) improves parental prediction over both `best_child` and unconditioned `sib_exchangeable_bayes` — plus measure how accurately siblings recover **known diploid heterozygotes** in parents (`I3950`/`I3388` Karasuk-3 and high-confidence two-allele parental sites).

### Pre-registered decision gates (Module C1, $\alpha_{\text{C1}} = 0.025$)

- **Gate C1a (Multi-child lift on unpeeked `chr 1–20`, `2 cM`, `leave_carpathian_out`):** `sib_exchangeable_bayes` must reduce component-equalized Brier score below both `best_child` and `unrel_k` on whole blocks AND on gap sites (component-clustered bootstrap one-sided $p \le 0.01$) with positive component-level win rate `>= 70%` across independent components.
- **Gate C1b (Copy-state vs. exchangeable separation):** Explicitly test whether `sib_copy_state_bayes` (unconditioned and co-parent-conditioned) beats `sib_exchangeable_bayes` at $p \le 0.01$; if marginal pseudohaploid symmetry leaves them tied, record the null result directly rather than tuning thresholds.

## Module C2 — Copy-constrained sparse mini-Y and regional-extension `S0_copy` repair

Evaluate all `31` independent deep mini-Y loci (`deep31`), all `29` independent regional extension loci (`reg29`), and all `122` unique Study 73 Tier-1 clusters (`s73_tier1`, `m >= 3`) on strictly held-out `fit` individuals with `>= 2` observed core markers.

### Module C2a — Masked core-marker repair and opposite-copy abstention

For each observed core marker $j$ in focal individual $u$, mask $j$ and predict $y_{u,j} \in \{0, 1\}$ using five predictors (reporting both `ALL` masked calls and carrier-enriched `CAR` contexts where either $u$'s remaining markers or the donor relative carry `>= 1` minor call):
1. `ref_freq`: $p_j$.
2. `focal_em`: frozen `catalog` two-copy core model evaluated on $u$'s remaining observed markers $O_u \setminus \{j\}$.
3. `focal_plus_unrel`: Bayesian update combining `focal_em` with a matched disjoint-component same-site unrelated neighbor's call at $j$.
4. `focal_plus_kin1`: Bayesian update combining `focal_em` with all 1st-degree relatives (`parent_child` or `full_sibling`) observed at $j$, **without** checking whether the relative shares the locus chromosome copy.
5. `focal_plus_ibd`: Bayesian update combining `focal_em` strictly with relatives carrying a **measured `IBD` segment overlapping `[bp_start, bp_end]`** (and an explicit **`focal_plus_ibd_copy_gated`** variant that checks `±1 cM` flanking transversions around the core for opposite-homozygote excess against the focal person, abstaining on flagged opposite-copy conflicts and logging abstention counts separately).

### Module C2b — Frequency-matched single-SNP trio controls and missingness rescue

Directly resolves the two open control gaps noted in Study 92 (`92_deep_core_population_probes/README.md`):
1. **Strict frequency-matched single-SNP benchmark on `141` M+F trios (`5b5f6c49`):** For each locus in `deep31` and `reg29`, draw `20` deterministic same-chromosome single transversions matched strictly on `reference` minor allele frequency (`|p_ref - median(p_ref_core)| <= 0.005`, preferring nearest match) and compare parent-of-origin yield, `T_0` parent-negative child calls, and parent dropout share at `0%`, `1%`, and `2%` simulated allele-flip error against both the multi-marker core and Study 92's enrichment-selected constituent SNP.
2. **Missingness-blocked trio rescue audit:** Enumerate all `(trio, locus)` pairs blocked from Study 92's parent-of-origin call rule specifically by missing markers where a close relative outside the missing member covers the missing site, and test whether filling via `IBD`-spanning / compatible close kin increases valid parent-of-origin labels without raising `T_0` inconsistencies or conflicting with independently resolved parental transmissions.

### Pre-registered decision gates (Module C2, $\alpha_{\text{C2}} = 0.025$)

- **Gate C2a (`IBD`-spanning repair on `leave_carpathian_out`, component-equalized bootstrap):** `focal_plus_ibd` must reduce masked-marker Brier error and log-loss below BOTH `focal_em` and `focal_plus_unrel` on `reg29` and `s73_tier1` (`one-sided p <= 0.01`, both `ALL` and `CAR`), while reporting the exact contrast between `focal_plus_ibd` and blind `focal_plus_kin1` on `deep31` (explicitly preserving any degradation from blind `kin1`).
- **Gate C2b (Frequency-matched single-SNP trio control):** Report raw `k/n` counts and `20`-seed means across `0%`, `1%`, and `2%` error for `deep31` and `reg29` vs. frequency-matched single SNPs without post-hoc threshold tuning.

## Synthetic truth verification, determinism, and stopping rule

1. **Planted-truth unit tests (`tests/test_kin_repair.py`) before empirical scoring (all run under `-W error`):**
   - **Test 1 (Mendelian parental block recovery):** Planted diploid parents + `k = 2..4` sparse pseudohaploid children recover `sib_exchangeable_bayes < best_child < ref_freq`, while unrelated `k`-groups fail to beat `ref_freq`.
   - **Test 2 (Co-parent conditioning & copy-state separation):** Planted two-parent multi-child families with known opposite-copy vs. same-copy children recover lower Brier error and sharper diploid genotype posteriors when conditioning on the recorded co-parent than unconditioned pooling.
   - **Test 3 (Tight core vs. wide core kin contrast):** Planted tight high-LD core (`focal_em` strong) + blind 1st-degree kin with 50% copy sharing vs. confirmed `IBD`-spanning kin recovers `focal_plus_ibd < focal_em` while showing why blind unverified kin can degrade a near-deterministic core.
   - **Test 4 (Opposite-copy conflict abstention):** Planted opposite-copy flanking mismatch triggers clean abstention (`abstained == True`) and prevents false transfer across opposite parental chromosomes.
   - **Test 5 (Frequency-matched single-SNP control & error resistance):** Multi-marker cores exhibit lower `T_0` inconsistency rate than frequency-matched single SNPs under `1%–2%` symmetric allele flips.
2. **Determinism & compute discipline:** Run with `OPENBLAS_NUM_THREADS=1`, `nice -n 15`, worker pool across chromosomes `1–22`, and verify byte-identical per-chromosome canonical JSON by re-scoring `chr 21, 22` serially in-process before freeing loaded arrays (`serial_determinism.all_byte_identical == true`).
3. **Stopping rule:** Stop after one complete verified 22-autosome run, separate `5d425938` refit sensitivity audit, determinism check, and standalone stdlib-only recount (`audits/verify_kin_repair.py`). Embed the SHA-256 of this design file and every pinned input in `audits/kin_repair.json`.
