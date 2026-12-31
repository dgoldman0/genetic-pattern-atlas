# The Scale at Which a Genetic Pattern Persists: Pre-Registered Design

## Scientific question and disclosure of prior inspections

Completed studies across `genetic-pattern-atlas` and `adna-cross-site-kinship` establish two opposite boundary behaviors for autosomal allele patterns. Tightly linked single-chromosome haplotypes—including the `47` admitted predictive mini-Y cores ([MINI_Y_SURVEY.md](MINI_Y_SURVEY.md)) and `452` Study 73 regional rare clusters—transmit cleanly as physical chromosome copies under pseudohaploid random-read physics ([Study 74](../../adna-cross-site-kinship/74_pedigree_pattern_transmission/README.md)), whereas unlinked multi-chromosome constellations dissolve rapidly inside individual genomes under out-marriage (`80.8%` assortative vs. `26.7%` mixed `>= 2`-chromosome child retention; `63.2%` full-sibling discordance) and show no autonomous cross-chromosome formation beyond ancestry structure and individual abundance ([MINI_Y_FORMATION.md](MINI_Y_FORMATION.md), [HYPERGRAPH.md](HYPERGRAPH.md), [HIERARCHICAL.md](HIERARCHICAL.md)).

Prior exploratory inspection of Rákóczifalva and the `28` wired multi-chromosome biographies motivated a more structured question: **at what characteristic biological or social scale does a genetic pattern persist once family size, local population background, and ordinary Mendelian segregation are controlled?** During that exploratory pass, retaining all sampled children of `34` multi-child Rákóczifalva parent–pattern comparisons raised `>= 2`-constituent recovery from `3` (single child) to `9` (union across children, including mother `RKF028` whose chromosome `2` and `15` constituents segregated across two sons), while the Atlas-wide union gain fell within preliminary same-site random-group controls. Separately, applying Study 66's corrected burial dates to Study 37's Carpathian export rule (`date_gap_yr == 0`) identified `63` additional qualifying Rákóczifalva pairs (`62` in `atlas-catalog`, including an interval on chromosome `3` linking `RKC021` and `RKC039`). Both exploratory counts are disclosed here; neither is reused as an independent confirmation.

This study executes a pre-registered, three-module audit (**Modules A, B, and D**) read-only on frozen `atlas-catalog` (`91f503e7`) and `genetic-networks` release `5b5f6c49`. Copy-constrained `Scale 0` mini-Y and branch-tag reconstruction (**Module C**) is deliberately deferred to a separate follow-up so observational sparsity repair on single chromosome copies stays distinct from multi-scale pattern persistence.

1. **Module A (Global Nested Cross-Constituent Scale Profile — primary confirmatory test):** Across `728` held-out multi-person genetic network components (`2,801` individuals), `53` cemeteries with `>= 10` held-out individuals, `70` multi-site kin networks (`551` individuals), and `26` panels (`>= 20` held-out individuals), map cross-constituent persistence $R_{\text{cross}}(S)$ and same-constituent retention $R_{\text{same}}(S)$ across six nested scales—chromosome copy (`S0`), individual (`S1`), nuclear family (`S2`), extended kin network (`S3`), local community (`S4`), and regional population (`S5`)—both raw (ancestry-inclusive) and `LOCO PC1..PC10`-adjusted. Decouple biological kinship from local geography directly using the `70` multi-site network components (`S3_cross_site` vs. `S4_same_site`).
2. **Module B (Distributed Pedigree Persistence vs. Exact Mendelian Gene-Dropping — primary nuclear confirmatory test + power-gated multi-generation check):** Across all `159` strictly held-out multi-child parents (`408` children) and `36` multi-child couples (`92` children), test whether sibships retain a focal parent's **specific carried subset** of a multi-chromosome pattern above (i) single children (**Null 1**), (ii) matched unrelated same-site $k$-groups drawn strictly from disjoint held-out components (**Null 2**), and (iii) exact marker-level Mendelian gene-dropping under the frozen two-copy emission model using actual child missingness masks with random local spouses (**Null 3a**) versus observed recorded spouses (**Null 3b**). Evaluate `3+`-generation persistence and reassembly across the `32` directed multi-generation pedigree subtrees (`17` independent network components) only after a pre-unblinding synthetic power gate (`>= 80%` power at $\alpha = 0.05$); if underpowered, log as descriptive-only.
3. **Module D (Worked Community-Transition Dossier — Rákóczifalva & Carpathian Four-Cemetery Contrast):** Keep Rákóczifalva explicitly separated from primary pan-archive inference. Contrast the four Carpathian cemeteries (`Rákóczifalva`, `Kunszállás`, `Leobersdorf`, `Mödling`), classify patterns across Rákóczifalva's earlier and later periods using Modules A–B criteria, test sensitivity to individually flagged source records, and evaluate the `62` Study 37/66 date-corrected Rákóczifalva pairs strictly as a read-only sensitivity layer without altering `genetic-networks` or promoting unreviewed edges into Modules A–B.

## Pinned public inputs and strict split isolation

All computations operate read-only on frozen, SHA-256-verified public inputs via `pattern_atlas.research.inputs.load_catalog` and `pattern_atlas.adapters.discovery`:

| Input | Exact role | Verified SHA-256 |
|---|---|---|
| `atlas-catalog/store/manifest.json` | Frozen 22-autosome pattern catalog (`13,152` dated people) | `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` |
| `genetic-networks/releases/.../checksums.tsv` | Frozen 45-panel network, IBD segments, pedigrees, and reviews | `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` |
| Genotype bundle (`panel.npz`, `panel.tsv`, `markers.snp`, `merge_manifest.tsv`) | Tàrrega-inclusive packed AADR genotypes (`8baa81f0...`) | Verified by `load_catalog` pins |
| Cumulative biography history graph (`graph.json`) | Frozen definitions of all `28` multi-chromosome biographies | `f77344056d877460301d2c17b28b0122cee5df5254a5ff83a65c8658a02c0f6f` |
| `audits/hierarchical.json` | Frozen `6`-chromosome Carpathian core `hpat_45081b20fea5` | `c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168` |
| `audits/mini_y_cores.tsv` | Frozen `47` admitted predictive mini-Y cores | `98c18d1c5fd50f8a57dc6a11fac9e65f142ff02ac56856d6b2549ab110c737f6` |
| Study 73 `all_rare_haplotypes.tsv` | `452` replicated regional rare clusters (`123` Tier-1 `m >= 3`) | `66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58` |
| Study 37 `main_leads.tsv` (Module D sensitivity only) | Original Carpathian screen triggers & date gaps | `65220e00f2f3f40ff197c9dc2d5d3d8c8c5eba9a06bc577bb5c7b63f40361aa2` |
| Study 37 `main_windows.tsv` (Module D sensitivity only) | Original Carpathian candidate windows | `1d1ea1bff04f488b19efaf898ebc4eea94b5a575ca73da5a68d0b26570383071` |

### Split isolation and anti-leakage rules

1. **Pattern fitting (`catalog`, `8,273` individuals):** All two-copy haplotype models (`fit_rare_cluster`, `fit_short_ld_two_copy`, `fit_chain_model`) and `catalog`-centering/standardization statistics (`mu_cat`, `sigma_cat`) are fitted strictly on `catalog`.
2. **Ancestry controls (`reference` + `catalog`):** `LOCO PC1..PC10` models (`fit_loco_pca_suite`) are fitted strictly on `reference` (`2,069` individuals) and projected onto all `13,152` individuals. For each constituent, a ridge-penalized ($\lambda = 10.0$) nuisance regression predicting carrier posterior from `[1, LOCO PC1..PC10, assay_dummies, call_fraction, global_call_rate]` is fitted strictly on `catalog` connected-component representatives (`cat_cc`) and applied out-of-sample to held-out individuals.
3. **Zero `catalog` contamination in controls or evaluation:** Every pair in `S0`, `S1`, `S2`, and `S3` comes strictly from held-out `fit` (`2,810` individuals, containing `3,561 / 3,561` measured IBD pairs and `619 / 621` directed parent–child edges; the `2` `reference` parent–child edges are excluded from `S2` primary evaluation to keep `fit` pure). Unrelated singletons at major pedigree cemeteries sit predominantly in `catalog`; therefore, `S4` (same-site unrelated) and `S5` (different-site regional unrelated) primary comparators use **strictly disjoint `fit` network components plus `reference` individuals—never `catalog`**. A secondary `fit`-only sensitivity check excludes `reference` from `S4`/`S5` as well.
4. **Connected-component clustering and geographic balance:** Independent sampling units are conservative connected components built via `pattern_atlas.adapters.discovery.related_components` (uniting measured IBD segments, `pedigrees.jsonl` arms, `relationships.tsv` reviews, and nuclear families). Primary Module A and B summaries use **component-equalized weights** (preventing the `289`-person Mödling–Csokorgasse component or `139`-person Rákóczifalva component from drowning out smaller lineages), alongside unweighted pair-level summaries and a pre-registered **leave-Carpathian-out** (`owning_panel != carpathian_migration`) replication check.

## Four pre-registered pattern regimes (built-in scale anchors)

Evaluating all four regimes on the exact same scale pipeline calibrates the ladder end-to-end:

1. **Class 1 (`cis_core`, `S0` anchor):**
   - `mini_y_47`: All `47` admitted predictive mini-Y cores ([mini_y_cores.tsv](mini_y_cores.tsv)), split into disjoint marker halves `A` (even sorted indices) and `B` (odd sorted indices; `>= 1` marker each), scored by `catalog`-fitted two-copy polarized rare-cluster models on each half.
   - `study73_tier1`: All `123` Study 73 Tier-1 (`m >= 3`) regional rare clusters split cleanly into disjoint physical halves `A` (first `ceil(m/2)` markers) and `B` (remaining `floor(m/2)` markers).
2. **Class 2 (`local_comb_cis`, mesoscale `1–2.5 cM` `cis` anchor):** All `919` unmasked `short_ld`-backed `local_combination` chains, pairing disjoint endpoint windows `A` (first window `part 0`) and `B` (last window `part -1`), separated by `~1–2.5 cM` on the same chromosome.
3. **Class 3 (`trans_constellation`, multi-chromosome target):**
   - `active_bio_8`: The `8` wired multi-chromosome biographies from `f7734405` active in Holocene/Medieval pedigrees (`hpat_685c92bd9ef3`, `hpat_e7a7b55f1bc9`, `hpat_3730864017d9`, `hpat_569d98e75378`, `hpat_cf7b47cd6965`, `hpat_974b9ee3d151`, `hpat_bfef2df60a97`, `hpat_0481150b652a` — or all biographies with `>= 5` held-out `fit` individuals carrying `>= 2` constituents, audited deterministically across all `28` biographies in `f7734405`) plus the `6`-chromosome Carpathian shared core `hpat_45081b20fea5`. All `28` biographies are retained in the full ledger (`rare_bio_20` reported separately).
   - `study73_regional_trans`: For each of the `12` Study 73 peak regions with `>= 3` Tier-1 markers on distinct chromosomes, form the multi-chromosome regional rare-cluster constellation (`<= 12` distinct chromosomes, highest `catalog` marker-count representatives) to test low-frequency `trans` persistence alongside higher-frequency `local_combination` biographies.
4. **Class 4 (`matched_null_trans`, negative control):** For each active wired biography and `hpat_45081b20fea5`, construct `5` deterministic matched null constellations (SHA-256 seeded) by replacing each constituent with a `catalog` pattern of the same tier, distinct chromosome, matched `catalog` prevalence (`|pi_cat - pi_target| <= 0.02`, or nearest neighbor), and weak `catalog` `PC10`-adjusted pairwise correlation (`|r_cat_adj| < 0.05` across all pairs in the null constellation). Class 4 must register `~0` cross-constituent persistence across `S1–S5` (validating zero union or sample-size artifacts).

## Mathematical definitions and decision rules

### Module A: Nested cross-constituent scale profile

For each held-out person $i$ and constituent $c$, define two standardized scores (with `NaN` when unobserved):
- **Raw (ancestry-inclusive):** $z_{i,c}^{\text{raw}} = \text{clip}\big((p_{i,c} - \mu_c^{\text{cat}}) / \sigma_c^{\text{cat}}, -10, 10\big)$,
- **Adjusted (`LOCO PC1..PC10` + assay + `cf` + `global_cov`):** $z_{i,c}^{\text{adj}} = \text{clip}\big((p_{i,c} - \hat{p}_{i,c}^{\text{cat}}) / \sigma_{c,\text{res}}^{\text{cat}}, -10, 10\big)$.

Define six disjoint ordered pair sets $\mathcal{E}_S$ over strictly held-out individuals:
- **`S0` (chromosome copy, `cis` classes only):** (i) `S0_self`: within-person `(i, i)` in `fit`, and (ii) `S0_ibd`: distinct pairs `(i, j)` in `fit` sharing a measured IBD segment (`merged.jsonl` `kind == "link"`) covering `[start_bp, end_bp]` on that chromosome, directly contrasted with **`S0_non_ibd`** (same-component `fit` relatives with *no* overlapping IBD segment at that locus).
- **`S1` (individual, `trans` classes):** `(i, i)` in `fit`.
- **`S2` (nuclear family):** Distinct pairs `(i, j)` in `fit` linked by a verified directed/undirected `parent_child` or accepted `full_sibling` edge (with `S2_pc` and `S2_fs` also tallied separately).
- **`S3` (extended kin network):** Distinct pairs `(i, j)` in `fit` in the same conservative connected component excluding `S2`, partitioned into **`S3_same_site`** (same burial site) and **`S3_cross_site`** (different burial sites across the `70` multi-site network components).
- **`S4` (local community):** Distinct pairs `(i, j)` in **different** connected components buried at the **same site** with `|mean_ce_i - mean_ce_j| <= 250` yr (`fit + reference`, plus `fit`-only check).
- **`S5` (regional population):** Distinct pairs `(i, j)` in **different** connected components at **different sites** within the same macro-region and `|mean_ce_i - mean_ce_j| <= 250` yr (`fit + reference`, plus `fit`-only check).

To prevent large components or sites from dominating pan-archive means, every pair $(i, j) \in \mathcal{E}_S$ receives weight $w_{ij}$ equalizing total weight across distinct cluster units (each connected component at `S0–S3`; each site at `S4`; each macro-region/panel stratum at `S5`, requiring `>= 2` valid pairs per unit). For every pattern $P$, compute:

$$R_{\text{same}}(S; P) = \frac{1}{|P|} \sum_{A \in P} \frac{\sum_{(i,j)\in \mathcal{E}_S} w_{ij}\, z_{i,A}\, z_{j,A}}{\sqrt{\big(\sum w_{ij}\, z_{i,A}^2\big)\big(\sum w_{ij}\, z_{j,A}^2\big)}}, \qquad R_{\text{cross}}(S; P) = \frac{1}{|\mathcal{P}_{\neq}|} \sum_{(A,B)\in P,\, A\neq B} \frac{\sum_{(i,j)\in \mathcal{E}_S} w_{ij}\, z_{i,A}\, z_{j,B}}{\sqrt{\big(\sum w_{ij}\, z_{i,A}^2\big)\big(\sum w_{ij}\, z_{j,B}^2\big)}}$$

and the step-down contrasts $\Delta R_{\text{cross}}(S \text{ vs } S+1) = R_{\text{cross}}(S) - R_{\text{cross}}(S+1)$, plus the kinship-vs.-geography contrast $\Delta R_{\text{kin\_vs\_geo}} = R_{\text{cross}}(\text{S3\_cross\_site}) - R_{\text{cross}}(\text{S4})$.

**Inference and scale classification (`Module A`):**
- Estimate standard errors, `95%` confidence intervals, and one-sided $p$-values for every $R_{\text{cross}}(S)$ and $\Delta R_{\text{cross}}(S \text{ vs } S+1)$ via **`1,000`-draw component-clustered block bootstrap** (resampling whole independent network components with replacement) and **`1,000`-draw within-stratum label permutation** (permuting component labels within site/era for `S2/S3 vs S4`, and site labels within macro-region/era for `S4 vs S5`).
- Allocate family-wise error budget $\alpha_{\text{A}} = 0.025$ across primary class-level tests (Holm-adjusted over the step-down ladder per class) and Benjamini–Hochberg FDR $q \le 0.05$ across individual patterns within each class.
- **Scale call rules (requiring `>= 5` independent contributing components):**
  - `S0_copy`: `cis` pattern with $R_{\text{cross}}(\text{S0\_ibd}) > R_{\text{cross}}(\text{S0\_non\_ibd})$ ($p \le 0.01$) and $R_{\text{cross}}(\text{S0\_self}) > 0$.
  - `S2_nuclear` / `S3_network` / `S4_community` / `S5_population`: record both the **finest excess scale** (highest-resolution rung where $R_{\text{cross}}(S) > R_{\text{cross}}(S+1)$ at $p \le 0.01$) and the **coherence floor** (broadest rung where $R_{\text{cross}}(S) > 0$ at $p \le 0.01$), keeping full multi-tier decay profiles explicit.
- **Calibration gate:** Class 1 (`mini_y_47` and `study73_tier1`) must localize to `S0_copy`, Class 2 (`local_comb_cis`) must show `S0–S2 > S4`, and Class 4 (`matched_null_trans`) must show `<= 5%` false-positive rate across all step-down tests.

### Module B: Distributed pedigree persistence vs. exact Mendelian gene-dropping

For every strictly held-out (`fit`) parent $u$ with $k = |C_u| \ge 2$ sampled directed children and every active multi-chromosome pattern $P$ where parent $u$ carries subset $M_u \subseteq P$ (`|M_u| >= 2` under the Study 74 carrier rule `p >= 0.80` or `>= 2` rare minor calls, and `|P \ M_u| >= 2` for internal specificity):

1. **Binary distributed subset recovery (reconciling directly with the exploratory count):**
   - Single-child recovery: $S_{\text{single}}(u, P) = \frac{1}{k}\sum_{c \in C_u} \mathbb{I}[|M_c \cap M_u| \ge 2]$,
   - Sibship union recovery: $S_{\text{union}}(u, P) = \mathbb{I}[|\bigcup_{c \in C_u}(M_c \cap M_u)| \ge 2]$,
   - Distributed gain: $\Delta_{\text{dist}}(u, P) = S_{\text{union}}(u, P) - S_{\text{single}}(u, P)$.
2. **Continuous ancestor-subset specificity (immune to union-size inflation and threshold brittleness):**
   Let $U_a(C_u) = 1 - \prod_{c \in C_u}(1 - p_{c,a})$ (using observed children at constituent $a$) be the soft-union carrier probability across the sibship. Define:
   $$\text{Spec}(u, P) = \frac{1}{|M_u|} \sum_{a \in M_u} U_a(C_u) - \frac{1}{|P \setminus M_u|} \sum_{b \in P \setminus M_u} U_b(C_u)$$
   and its `LOCO PC1..PC10`-adjusted counterpart $\text{Spec}_{\text{adj}}(u, P)$ computed on `catalog`-residualized constituent excess probabilities.

Compare observed `(S_union, Delta_dist, Spec, Spec_adj)` averaged across qualifying `(u, P)` cases (with **component-equalized primary weights** and unweighted secondary counts) against **`1,000` deterministic draws** of three nested nulls:
- **Null 1 (`Single-Child`):** Expected single-child recovery ($S_{\text{single}}$ and single-child specificity).
- **Null 2 (`Matched Same-Site Unrelated k-Group`):** Replace parent $u$'s $k$ children with $k$ unrelated held-out individuals from **disjoint `fit` network components or `reference`** at the same site (`|mean_ce| <= 250` yr; panel-matched fallback logged separately when a site has `< k` disjoint held-out comparators), matched on call fraction and `LOCO PC1..PC10` nearest neighbors.
- **Null 3 (`Exact Mendelian Gene-Dropping on Fixed Pedigrees`):** At every constituent $a \in P$, take the exact two-copy diploid genotype posterior $(P(Z=0), P(Z=1), P(Z=2))$ from the frozen `catalog` model (`two_copy_posterior` / chain copy posterior). Simulate Mendelian gamete transmission down every directed edge and draw synthetic pseudohaploid marker calls on each child's **actual observed marker mask** using the frozen `catalog` emission probabilities, then re-score each simulated child through the exact same frozen carrier model under two spouse regimes:
  - **Null 3a (`Random Local Spouses`):** Condition on focal parent $u$'s diploid posterior and draw the unsampled or randomized co-parent's diploid state from Hardy–Weinberg frequencies estimated on disjoint held-out (`fit + reference`) people at the same site/panel.
  - **Null 3b (`Observed Recorded Spouses`, on the `36` multi-child couples / `146` trios):** Condition on **both** recorded parents' actual diploid posteriors.

**Decision rules (`Module B`, error budget $\alpha_{\text{B}} = 0.025$):**
- **Lineage-specific distributed persistence (`S2 > S4`):** Require observed $\text{Spec} > \text{Null 2}$ (component-clustered bootstrap & permutation one-sided $p \le 0.01$) AND Class 4 matched-null control within null range ($p > 0.05$).
- **Passive segregation vs. assortative sustainment:**
  - If observed exceeds Null 2 ($p \le 0.01$) and stays within Null 3a (`two-sided p > 0.05`), attribute distributed persistence to **passive Mendelian segregation across multiple children**.
  - If observed exceeds Null 3a ($p \le 0.01$) while matching Null 3b (`two-sided p > 0.05`), attribute excess retention to **assortative marriage / lineage endogamy** (in-marrying spouses supplying matching constituents above local random mating).
- **Pre-unblinding power gate for `3+`-generation reassembly (`G0 -> G1 -> G2`):** Before scoring empirical `G0 >= 2 -> G1 < 2 -> G2 >= 2` or distributed `G2` recovery across the `32` directed multi-generation subtrees (`17` network components), run `1,000` synthetic gene-dropping trials with planted assortative spouse enrichment (`2×` and `3×` local carrier odds). Require empirical power `>= 80%` at $\alpha = 0.05$ to admit `3+`-generation reassembly as confirmatory; otherwise record the exact power ceiling and present empirical `3+`-generation trajectories strictly as descriptive.

### Module D: Rákóczifalva worked dossier and Study 37/66 sensitivity layer

1. **Four-cemetery Carpathian contrast:** Compute per-site `S1`, `S2`, `S3`, and `S4` (within-site disjoint components) vs. cross-cemetery Carpathian `S5` profiles for `Rákóczifalva`, `Kunszállás`, `Leobersdorf`, and `Mödling` on `hpat_685c92bd9ef3`, `hpat_45081b20fea5`, active `local_combination`s, and Study 73 regional clusters.
2. **Rákóczifalva transition and individual-record sensitivity:** Classify every active pattern across Rákóczifalva's earlier and later periods (`304` Atlas people: `224` `fit`, `65` `catalog`, `15` `reference`, keeping split roles distinct so `catalog` rows are never mixed into held-out inference), evaluate `RKF028` and every multi-child Rákóczifalva parent under Nulls 1, 2, and 3a/3b, and explicitly re-score after dropping any source record with non-`"none"` review flags (`review != "none"`).
3. **Read-only Study 37 / Study 66 date-gap sensitivity check:** Independently verify reproduction of the `508` Study 37 exported Rákóczifalva pairs from `main_leads.tsv` and `main_windows.tsv`, apply only the already-committed Study 66 `mean_ce` / `birth` date updates in `5b5f6c49` to enumerate newly qualifying pairs (`date_gap_yr == 0` under updated intervals), and report: (i) how adding those sensitivity edges changes Rákóczifalva component connectivity, and (ii) which catalog vertices or mini-Y cores overlap the `RKC021`–`RKC039` chromosome `3` `~2.75 Mb` interval and the remaining date-corrected intervals—explicitly keeping chromosome-copy identity unresolved.

## Synthetic truth verification, stopping rules, and determinism

1. **Planted-truth unit tests (`tests/test_persistence_scale.py`) before empirical scoring:**
   - **Test 1 (`Scale 0` `cis` anchor):** Planted linked haplotype with IBD segments recovers `S0_ibd > S0_non_ibd > S4`.
   - **Test 2 (`Scale 2` passive Mendelian distributed persistence):** Planted unlinked `4`-chromosome ancestral pattern dropped down multi-child pedigrees with neutral local spouses recovers `Observed > Null 1` and `Observed > Null 2`, while `Observed ≈ Null 3a` (`Spec` tracks true ancestor subset; binary union gain behaves cleanly).
   - **Test 3 (`Scale 2/3` assortative marriage):** Same pedigree with assortative in-marrying spouses recovers `Observed > Null 3a` and `Observed ≈ Null 3b`.
   - **Test 4 (`Scale 4` community boundary):** Planted unlinked pattern concentrated in half the cemeteries across unrelated families recovers `S4 > S5` while `S2 ≈ S4` and `Observed ≈ Null 2` (correctly rejecting family-specific persistence and calling `S4_community`).
   - **Test 5 (`Scale 3` vs. `Scale 4` multi-site kin decoupling):** Planted multi-site kin network carrying a lineage-specific pattern recovers `S3_cross_site > S4_same_site`, whereas a site-specific pattern recovers `S4_same_site > S3_cross_site`.
   - **Test 6 (`Union-inflation & Class 4 negative control`):** Independent unlinked constituents matched on frequency yield `R_cross ≈ 0` at every rung `S1–S5` and `Spec ≈ 0` regardless of family size (`k = 2..10`).
2. **Pilot timing, determinism, and stopping rule:**
   - Run a `2`-chromosome pilot (`--chroms 21,22`) on GEEKOM (`OPENBLAS_NUM_THREADS=1`, `nice -n 10`) to measure wall-clock time and memory before executing the full `22`-autosome run.
   - Verify worker-count determinism directly against the primary multi-worker run by re-scoring chromosomes `21` and `22` serially in-process before freeing loaded state and asserting byte-identical per-chromosome canonical JSON (`AGENTS.md`), plus an independent full repeat run with a different worker count if runtime is `< 5 min`.
   - **Stopping rule:** Stop after one complete verified 22-autosome evaluation, determinism verification, and standalone recount (`audits/verify_persistence_scale.py`). Record every negative, null, underpowered, and sensitivity result without post-hoc threshold tuning; embed the exact SHA-256 digest of this design file (`PERSISTENCE_SCALE_DESIGN.md`) and all pinned inputs in `audits/persistence_scale.json`.
