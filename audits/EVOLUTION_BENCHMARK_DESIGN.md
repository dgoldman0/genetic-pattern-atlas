# Multi-Chromosome Pattern Evolution: Pre-Registered Identifiability Benchmark Design

## Question and scope

What constitutes a genetic pattern's identity through change? The [haplotype biographies audit](BIOGRAPHIES.md) tracked fixed single-locus patterns across `13,152` dated ancient genomes, using the remaining 21 autosomes only as leave-one-chromosome-out (`LOCO`) ancestry controls. That design answered how long a frozen local pattern persists, yet it left open how composite multi-locus and multi-chromosome patterns form, replace their parts, branch, fuse, disintegrate, reassemble, or emerge independently.

Separating those evolutionary histories requires tracking three distinct dimensions of pattern identity across time:

| Dimension | Core question | Failure mode if collapsed |
|---|---|---|
| **Composition** | Which constituent loci and allele states persist, vanish, or get replaced across epochs? | Requiring a permanently fixed core rules out continuous evolution that eventually replaces every original part. |
| **Structure** | Which relationships among constituents survive change—both modular co-occurrence topology (**Tier S1**) and conditional interactions (**Tier S2**)? | In [studies/structures](../studies/structures/README.md), inverting which flank combinations predicted a distant chromosome kept every constituent and every pairwise count identical; composition alone missed the inversion. |
| **Genealogy** | Do successive manifestations descend continuously from one another, branch, fuse, reassemble after disintegration, or arise independently? | Observing the same components at two eras cannot by itself separate continuous survival in an unsampled refuge from disintegration followed by reassembly, nor can flank turnover alone distinguish single-tree recombination from ancient standing variation. |

Before scanning real ancient genomes in `atlas-catalog` for evolving multi-chromosome patterns, this Phase 1 study pre-registers a **controlled identifiability and resolution benchmark**. Grounded directly in `atlas-catalog`'s real fitted haplotype profiles, marker grids, era sample schedules, `LOCO PC1..PC10` ancestry distributions, and authentic ancient missingness masks, the benchmark simulates **seven competing regimes**—five positive evolutionary histories plus two explicit null and abstention controls—across three observation ladders (`phased diploid`, `complete pseudohaploid`, and `authentic ancient sparsity`). Its primary output is a calibrated confusion and abstention map that gates which evolutionary histories, frequency tiers, and structural classes are empirically resolvable on ancient DNA and which must remain abstain-only.

All pinned inputs remain read-only: working catalog `atlas-catalog` (`manifest.json` SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`, package `0.1.0`, `schema: 1`), `genetic-networks` release `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`, verified 45-panel bundle `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33` (`markers.snp` `8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0`, `panel.tsv` `2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302`, `panel.npz` `f5c8f489ee9fa5c58b0970fbf0a49df093371b66f1750d52e92f1b3e5c70d98a`), and the pinned Discovery toolkit (`genetic_network 0.8.5`, `genetic_kinship 0.2.5`, `adaptive_kinship 0.4.1`, commit `cf2993e9baef8b4f8733fd94149068c3627b5eda`). `atlas-catalog`, `studies/`, and package version `0.1.0` stay unchanged.

## Formal representation across Composition, Structure, and Genealogy

### Mixed-frequency constituent vocabulary and soft composite scoring

Hard binary intersections across rare patterns collapse under ancient sample sizes. In [biographies.json](biographies.json), held-out confident carriers (`P >= 0.8`, `n = 3,915` nuclear family representatives) have a median of `12` carriers for rare haplotypes and `16` for `local_combination`s—yielding `~0.049` expected joint carriers for an independent pair before partitioning by era. By contrast, `short_ld` templates carry median `134` (`p90 = 409`) confident carriers in `catalog` and `70` (`p90 = 215`) in held-out families, while upper-tail `local_combination`s reach `p90 = 162` (`92` held-out) and upper-tail rare clusters reach `p90 = 100` (`47` held-out). Multi-chromosome evolution therefore draws from all three local layers of `atlas-catalog` (`short_ld`, `local_combination`, and connected `rare_pair` clusters, excluding masked `chr6` MHC and `chr8p23` inversion windows) and scores composite patterns with **exact soft-posterior marginalization** rather than hard carriage cutoffs.

For individual $i$ in epoch $t$ and constituent pattern $u$ on chromosome $c(u)$, `pattern_atlas.models.recognition` supplies the local two-copy carrier posterior $p_{i,u} = P_{\text{global}}(Z_{i,u} \ge 1 \mid x_{i,u})$ computed under global prior $\pi_u$ (returning `NaN` when zero markers are observed at $u$). Consider a candidate composite module $M$ with latent individual indicator $Y_i \in \{0, 1\}$, epoch prevalence $\rho_M(t)$, carrier-conditional probability $\alpha_{u \mid M}(t, \text{PC}_i)$, and non-carrier baseline $\beta_u(t, \text{PC}_i)$. Because distinct chromosomes assort independently given $(Y_i, \text{PC}_i)$, Bayes' rule converts each local posterior $p_{i,u}$ into an exact marginal likelihood factor for $Y_i = y$:

$$\frac{P(x_{i,u} \mid Y_i = y, \text{PC}_i)}{P_{\text{global}}(x_{i,u})} = \frac{p_{i,u}}{\pi_u}\,\gamma_{u \mid y}(t, \text{PC}_i) + \frac{1 - p_{i,u}}{1 - \pi_u}\,\bigl(1 - \gamma_{u \mid y}(t, \text{PC}_i)\bigr),$$

where $\gamma_{u \mid 1} = \alpha_{u \mid M}(t, \text{PC}_i)$ and $\gamma_{u \mid 0} = \beta_u(t, \text{PC}_i)$. Unobserved loci ($p_{i,u} = \pi_u$) contribute factor `1.0` without inducing abstention; single-marker partial evidence inside a rare cluster propagates smoothly into the multi-chromosome posterior; and swapping $\beta_u(t, \text{PC}_i)$ between the epoch-marginal baseline $\beta_u(t)$ and a logistic `LOCO PC1..PC10` + assay/coverage baseline separates **raw composite evolution** from **beyond-PC residual structure** inside the same likelihood.

### Operational observables on each dimension

Every simulated and evaluated trajectory spans `T = 5` chronological epochs ($t \in \{0, 1, 2, 3, 4\}$). Within each epoch, we fit composite models strictly on the replicate's discovery split and score all likelihood gains and transition statistics on the strictly disjoint replication split.

#### 1. Composition metrics (anchored vs. unanchored turnover)

For a module $M(t)$ fitted in epoch $t$, define constituent $u$'s excess loading as $w_u(t) = \max\!\bigl(0,\, \hat{\alpha}_{u \mid M}(t) - \hat{\beta}_u(t)\bigr)$. Between any two epochs $(t, t')$, weighted compositional similarity is:

$$J_{\text{comp}}(t, t') = \frac{\sum_u \min\bigl(w_u(t),\, w_u(t')\bigr)}{\sum_u \max\bigl(w_u(t),\, w_u(t')\bigr)}.$$

We compute $J_{\text{comp}}$ at two granularities—**state-level** ($J_{\text{state}}$, requiring the same specific haplotype template/cluster state) and **locus-level** ($J_{\text{locus}}$, collapsing competing states at the same genomic window)—separating three distinct regimes of unanchored evolution:

1. **Locus-anchored, allele-unanchored turnover:** $J_{\text{locus}}(0, 4) > 0$ while $J_{\text{state}}(0, 4) = 0$ and $\min_t J_{\text{state}}(t, t+1) > 0$ (the same genomic network persists while every local haplotype state turns over).
2. **Transitively chained locus turnover (Ship-of-Theseus):** $J_{\text{locus}}(0, 4) = 0$ while $\min_t J_{\text{comp}}(t, t+1) \ge \tau_{\text{step}}$ along a replicated chain of adjacent epochs (no locus or state survives end-to-end, yet every adjacent transition retains substantial overlapping composition and structure). To rule out random-walk bridge-jumping across unrelated modules, any claimed transitive chain must beat a within-replicate **epoch-order permutation and bridge-rewiring null** (permuting middle epochs $t \in \{1, 2, 3\}$ and testing whether sequential overlap exceeds scrambled chains).
3. **Zero-bridge structural isomorphism:** no compositional path connects the two manifestations ($J_{\text{comp}}(t, t') = 0$ across the gap), placing the pair under **independent convergence** rather than continuous descent.

#### 2. Structure metrics (Tier S1 modular topology and Tier S2 conditional interactions)

- **Tier S1 (Modular co-occurrence, branching, fusion, and isomorphism):**
  - *Module cohesion* $\Delta \ell_{\text{mod}}(t)$: held-out mean log-likelihood gain per individual of the $K=1$ coupled composite model over conditionally independent constituents, computed both raw ($\Delta \ell_{\text{raw}}$) and `LOCO PC1..PC10`-adjusted ($\Delta \ell_{\text{adj}}$).
  - *Branching split* $\Delta \ell_{K=2\text{ vs }1}(t)$ and *cross-branch exclusivity* $\kappa_{\text{excl}}(t)$: held-out log-likelihood gain of a two-variant mixture ($K=2$, two daughter modules sharing overlapping ancestral loadings) over a single module ($K=1$), paired with the PC-adjusted posterior-weighted log-odds ratio between branch-private constituents (negative under mutually exclusive daughter branches).
  - *Fusion transition* $\Delta \kappa_{\text{fuse}}(t \to t')$: change in PC-adjusted posterior-weighted coupling between two disjoint constituent sets $(S_1, S_2)$ from $\kappa(S_1, S_2; t) \le 0$ (independent or anti-correlated) to $\kappa(S_1, S_2; t') > 0$ (jointly carried).
  - *Relational isomorphism* $\Phi_{\text{struct}}(t, t')$: similarity of the unlabeled excess-coupling subgraphs $W_M(t)$ and $W_{M'}(t')$ computed by maximizing cosine similarity over vertex permutations (exact for $L \le 6$ loci; spectral Laplacian alignment for larger sets). High $\Phi_{\text{struct}}$ with $J_{\text{comp}} = 0$ identifies preserved structure across completely replaced composition.

- **Tier S2 (Higher-order conditional interaction structure):**
  - Generalizing [studies/structures](../studies/structures/DESIGN.md) and [studies/guidance](../studies/guidance/README.md) across epochs, for any focal local core $X$ with left alternatives $(A, B)$, right alternatives $(C, D)$, and distant-chromosome partner $Y$, compute per-epoch soft posterior-weighted joint rates $\hat{r}_{AXC}(t), \hat{r}_{AXD}(t), \hat{r}_{BXC}(t), \hat{r}_{BXD}(t)$ via `chain_target_posterior` and `two_copy_carrier_posterior`:
    $$I(t) = \tfrac{1}{2}\bigl(\hat{r}_{AXC}(t) + \hat{r}_{BXD}(t)\bigr) - \tfrac{1}{2}\bigl(\hat{r}_{AXD}(t) + \hat{r}_{BXC}(t)\bigr),$$
    alongside the 14-partition best-fit contrast profile and minimum per-cell effective posterior mass $N_{\text{min}}(t) = \min_{c \in \{AXC, AXD, BXC, BXD\}} \sum_i p_{i,c}(t)$. Epochs with $N_{\text{min}}(t) < 4.0$ are flagged **S2-underpowered** and routed to explicit abstention rather than noisy sign calls.

#### 3. Along-chromosome *cis* flanking continuity

At any focal locus $u$ retained across non-adjacent epochs $t_a < t_b$, extract the soft carrier-weighted distribution $f_u(t)$ over adjacent flanking `short_ld` templates within `0.5–2.5 cM` on each side (measured strictly on individuals with high focal carrier weight $p_{i,u}$). Compute the flanking continuity log-odds ratio comparing observed flank overlap $S_{\text{flank}}(t_a, t_b)$ against two explicit expectations: (a) smooth recombination decay along one lineage ($P_{\text{intact}} = \exp(-g \cdot d_{\text{cM}} / 100)$ across $g$ intervening generations) and (b) independent redraw from epoch-$t_b$ non-carrier background flanks. This provides a quantitative *cis* signal separating **preserved-flank survival through a sampling gap** from **post-disintegration reassembly or recurrent origin on orthogonal flanks**—while remaining bounded whenever sparse coverage renders flanks uninformative.

## Seven competing evolutionary regimes

Every simulation replicate embeds a known generative truth across `T = 5` epochs (`H0` through `H4`, spaced by `~60` generations per transition to mirror `~1,700`-year archaeological horizon steps) over a candidate pool of `L` active chromosomes plus `D` uninvolved decoy chromosomes. The inference pipeline receives only the pooled marker observations, epoch labels, and `LOCO PC1..PC10` / assay covariates; it receives neither the active-vs.-decoy labels nor the regime identity.

| Regime | Subtypes | Generative mechanism (`H0 → H4`) | Expected signature (`Composition`, `Structure`, `Cis` flanks) | Target decision |
|---|---|---|---|---|
| **H1** Continuous descent with gradual replacement | **H1a** Core-anchored (`1–2` loci retained throughout; flanks/peripherals swap `1/epoch`)<br>**H1b-loc** Unanchored Ship-of-Theseus locus chain (`{1,2,3,4}→{2,3,4,5}→{3,4,5,6}→{4,5,6,7}→{5,6,7,8}`: `3/4` adjacent overlap, `0/4` endpoint overlap)<br>**H1b-all** Locus-anchored allele turnover (`L` loci fixed; `1` haplotype state replaced per epoch until `0/L` original states remain at `H4`) | Single composite lineage ($K=1$, prevalence $\rho$) transmitted across all `5` epochs with per-epoch stepwise substitution of one constituent and realistic recombination decay along retained *cis* flanks. | $\Delta \ell_{\text{adj}}(t) > 0$ in all `5` epochs; $K=1$ preferred over $K=2$; $\min_t J_{\text{comp}}(t, t+1)$ high; `H1b` passes epoch-order permutation null despite $J_{\text{state}}(0,4) = 0$. | `H1` (`H1a` / `H1b`) |
| **H2** Branching into diverging variants | **H2a** Compositional branching (single $M$ at `H0–H1` splits into two exclusive daughters $M_1, M_2$ acquiring distinct chromosome partners at `H2–H4`)<br>**H2b** Structural inversion at constant composition (Tier S2: fixed `(A,B,C,D,Y)` marginals and pairwise tables, while $I(t)$ flips sign $+0.6 \to -0.6$ or splits into opposite-sign branches at `H2–H4`) | Ancestral lineage bifurcates at `H2` into two diverging sub-lineages retaining shared ancestral loci while acquiring mutually exclusive new loci (`H2a`) or opposite conditional coupling (`H2b`). | `H2a`: $K=1$ at `H0–H1` $\to$ replicated $K=2$ split with $\kappa_{\text{excl}} < 0$ at `H2–H4`. `H2b`: constant marginals, significant replicated $I(t)$ sign inversion or branch divergence. | `H2` (`H2a` / `H2b`) |
| **H3** Fusion of previously separate patterns | **H3a** Full fusion (`M1={1,2,3}` and `M2={4,5,6}` disjoint at `H0–H1`, merged into `M12` at `H2–H4` with partial assortment retention `0.75–0.85` per parent)<br>**H3b** Asymmetric hybrid fusion (two `2`-chrom modules fuse into a `4`-chrom composite while uncoupled parent constituents persist in background) | Two isolated evolutionary lineages at `H0–H1` ($\kappa(M_1, M_2) \le 0$) undergo admixture/co-transmission at `H2`, establishing positive cross-module coupling across `H2–H4`. | Two replicated disjoint modules at `H0–H1` with $\kappa \le 0$ transitioning to $\Delta \kappa_{\text{fuse}} > 0$ and unified $K=1$ composite at `H2–H4`. | `H3` |
| **H4** Disintegration followed by reassembly | **H4a** Full-pool decoupling (`M` intact at `H0`; individual constituents stay at $\ge 50\%$ of `H0` frequency in `H1–H2` with zero cross-chrom excess; reassembled at `H3–H4` on freshly redrawn *cis* flanks)<br>**H4b** Tier S2 interaction decay and reassembly | Composite coupling collapses via free assortment in `H1–H2` while constituent variants remain well-sampled in the population; a renewed founder/co-selection pulse reassembles $M$ in `H3–H4`. | $\Delta \ell_{\text{adj}}(H0) > 0$; **well-powered** constituent presence ($\hat{\pi}_u > 0$) with $\Delta \ell_{\text{adj}}(H1, H2) \approx 0$; renewed $\Delta \ell_{\text{adj}}(H3, H4) > 0$; reshuffled *cis* flanks. | `H4` |
| **H5** Independent emergence (Convergence) | **H5a** Disjoint-locus structural convergence (isomorphic $L$-locus module or Tier S2 interaction arises at `H0–H1` on loci $S_A$ and independently at `H3–H4` on disjoint loci $S_B$)<br>**H5b** Same-locus recurrent origin (same focal core states arise at `H0–H1` and `H3–H4` on orthogonal *cis* flanking haplotypes with no intermediate lineage) | Two independent origins without common composite descent. `H5a` shares relational topology ($\Phi_{\text{struct}} \approx 1$) with zero compositional overlap; `H5b` shares core composition on independent flanking backgrounds. | `H5a`: $\Phi_{\text{struct}}$ high with $J_{\text{locus}} = 0$ across all transitions. `H5b`: orthogonal *cis* flanks between `H0–H1` and `H3–H4` beyond recombination decay. | `H5` (`H5a` / `H5b`) |
| **N1** Smooth macro-ancestry drift *(Null)* | **N1a** Synthetic PC-cline drift (each locus's haplotype probability follows a logistic function of real `atlas-catalog` `LOCO PC1..PC10` coordinates per epoch, matched in raw cross-chrom correlation to `H1–H4`, with chromosomes drawn conditionally independently given `PC1..PC10`)<br>**N1b** Empirical real-genome permutation null (real `atlas-catalog` individuals permuted across chromosomes within `(horizon, LOCO-PC stratum, assay)` cells) | Zero discrete composite-pattern evolution; all cross-chromosome correlation arises from smooth demographic turnover along macro-ancestry axes. | Raw $\Delta \ell_{\text{raw}}(t) > 0$ (mimicking real ancient demographic correlations), **but** PC-adjusted $\Delta \ell_{\text{adj}}(t) \approx 0$ across all `5` epochs. | `NULL_ANCESTRY` |
| **N2** Unsampled-refuge / Ghost-lineage gap *(Identifiability control)* | **N2a** Hard gap (continuous descent inside an unsampled sub-lineage during `H1–H2`: carrier lineage absent from sampled `H1–H2` cohorts, so lineage-specific constituents drop below callable power while any common background templates circulate uncoupled, re-entering at `H3–H4` with weak/sparse flanking markers)<br>**N2b** Flank-resolvable refuge (same sampling gap in `H1–H2`, but carriers at `H3–H4` retain dense, smoothly decayed original `H0` *cis* flanks) | True genealogy is continuous descent (`H1`), masked by missing regional sampling during `H1–H2`. Tests whether inference abstains when `H1–H2` lacks callable lineage-specific constituents or flank discrimination instead of mislabeling a sampling gap as Disintegration + Reassembly (`H4`). | `H0` and `H3–H4` match; `H1–H2` have near-zero effective count on lineage-specific constituents (`N_eff` below decoupling floor), while common-only loci remain genuinely ambiguous without flanks. `N2a` must trigger **`ABSTAIN_GAP`**; `N2b` measures how often preserved *cis* flanks recover continuity without falsely calling `H4`. | `ABSTAIN_GAP` (`N2a`); `H1` or `ABSTAIN_GAP` (`N2b`, never `H4`) |

### Anti-shortcut generative invariants

Three generative rules prevent the classifier from cheating on artifacts rather than real evolutionary signal:

1. **Matched marginal prevalence envelope across regimes.** Within each frequency tier, total carrier prevalence $\rho$ and single-locus marginal frequencies at matched active epochs are drawn from the same bounded intervals across `H1–H5`, `N1`, and `N2`, preventing a classifier from identifying regimes by single-locus frequency shifts alone.
2. **Exact marginal and pairwise invariance in `H2b` (Tier S2).** Following [studies/structures](../studies/structures/DESIGN.md), `H2b` constructs the four-cell $(A/B) \times (C/D) \times Y$ interaction tables so that every constituent's marginal frequency and every pairwise table among $(A, B, C, D, Y)$ remain identical before and after the structural inversion.
3. **Realistic multi-chromosome co-transmission decay and local template dispersion.** Inside active composite lineages (`H1–H3`, active endpoints of `H4–H5`, `N2`), carriers transmit each active constituent independently with imperfect fidelity $\alpha_{u \mid M} \in [0.65, 0.85]$ (rather than deterministic `1.0`), modeling partial assortment, incomplete penetrance, and background introgression so that real partial-carriage patterns appear in every regime. To prevent model-match optimism from generating markers directly out of the scoring model's exact `theta`, each replicate applies per-locus haplotype dispersion (drawing realized carrier sequences with `10%` independent allele perturbation relative to frozen `catalog` templates on `short_ld` / `local_combination` windows and `5%` on rare clusters, plus background mosaic mixing) before passing observations to the frozen recognizer. External validation on phased 1000 Genomes arrays remains reserved as an independent double-check for regimes that clear this benchmark.

## Grounding in `atlas-catalog`, observation ladders, and experimental grid

### Grounding in real catalog inputs and strict calibration/evaluation separation

All local haplotype profiles (`theta`, `p_ref`, marker coordinates, `cM` spans, and flanking `short_ld` neighborhoods) come directly from the frozen `atlas-catalog` `catalog` fits (`13,801` `short_ld` templates, `935` `local_combination`s, `3,204` rare haplotypes). Every replicate mirrors `atlas-catalog`'s strict two-split structure: a **discovery panel** and an independent **held-out replication panel**.

The `5` simulation epochs (`H0..H4`) are additive coarsenings of the `8` pre-registered eras in [BIOGRAPHIES_DESIGN.md](BIOGRAPHIES_DESIGN.md), preserving exact `atlas-catalog` sample counts (`13,152` total dated individuals):

| Epoch | Constituent eras (`mean_ce`) | Discovery (`catalog`) | Replication (`fit + reference` total) |
|---|---|---:|---:|
| `H0` | `Paleo_Meso` + `Neolithic_CA` (`< -3000`) | `1,290` | `707` |
| `H1` | `Bronze_Age` (`[-3000, -1000)`) | `1,393` | `766` |
| `H2` | `Iron_Age` (`[-1000, 0)`) | `1,414` | `696` |
| `H3` | `Roman_LateAnt` + `Early_Med` (`[0, 1000)`) | `2,474` | `1,790` |
| `H4` | `High_Late_Med` + `Post_Med` (`>= 1000`) | `1,702` | `920` |

*(Totals equal `13,152` dated individuals: `8,273` `catalog` + `4,879` `fit + reference`. In execution, replication draws match the exact unique nuclear-family representative count per horizon from `heldout_all`, totaling `3,915` independent family reps across `H0..H4`, while discovery draws match `catalog`'s `8,273` individuals.)*

To keep calibration strictly blind to evaluation, we partition both the **constituent locus pools** (within every chromosome and frequency tier) and the **real ancient missingness-mask / PC pools** (within every horizon, keeping nuclear `family_unit`s atomic) into two disjoint halves by deterministic SHA-256 hash: **Calibration half** (`50%`) and **Evaluation half** (`50%`). No locus, haplotype template, or real individual mask used to tune decision/abstention thresholds enters evaluation.

### Three observation ladders

Each replicate generates one phased diploid chromosome ground truth across `H0..H4` and evaluates the **exact same planted history** through three nested observation ladders (`e = 0.005` allele flip error throughout):

1. **`L1` (Phased diploid, 100% called):** Both chromosome copies observed directly at every marker. Measures theoretical identifiability under finite horizon sample sizes (`N(t)`) and imperfect co-transmission fidelity.
2. **`L2` (Complete pseudohaploid, 100% called):** One random chromosome copy sampled per marker independently. Isolates performance loss caused by copy ambiguity and loss of *cis* phase.
3. **`L3` (Authentic ancient sparsity):** Applies real marker-level callability masks drawn without replacement per replicate from actual `atlas-catalog` individuals in the corresponding horizon `H0..H4` (preserving exact site-level and assay-level missingness correlations, plus real `LOCO PC1..PC10` and assay covariates). Measures practical resolution on current ancient DNA.

### Experimental factorial grid

All seeds are deterministic SHA-256 hashes of `(split, grid_cell, regime, replicate_idx)`.

1. **Primary mixed-frequency multi-chromosome suite (`Grid M1` — Tier S1):**
   - `Mixed` frequency tier (`2` `short_ld` + `1` `local_combination` + `1` `rare_pair` cluster per `4`-chromosome active set), padded with uninvolved decoy chromosomes of matched frequency mix to a **uniform `C = 12` candidate chromosomes** across all `7` regimes (guaranteeing `>= 4` uninvolved decoy chromosomes even in `8`-locus `H1b-loc` and `H5a`, so candidate pool size cannot leak regime identity), with baseline carrier prevalence $\rho \in [0.06, 0.15]$.
   - Evaluated across all `7` regimes (`H1a, H1b-loc, H1b-all, H2a, H3a, H4a, H5a, H5b, N1a, N2a, N2b`) and all `3` ladders (`L1`, `L2`, `L3`).
   - **Calibration:** `32` replicates per regime (balanced across subtypes) → freezes all classification and abstention thresholds.
   - **Evaluation:** `64` replicates per top-level regime (`448` evaluation replicates per ladder; `1,344` total ladder-replicates), plus `64` empirical real-genome permutation replicates (`N1b`) on `L3`.
2. **Frequency-tier and chromosome-breadth resolution map (`Grid M2` — `L3` ancient sparsity):**
   - Evaluates the exact `7`-regime confusion/abstention matrix across a `3 × 3` resolution grid on `L3` (`32` evaluation replicates per regime per cell):
     - **Frequency tier:** `Common` (`short_ld`-only, $\rho \in [0.10, 0.25]$), `Mixed` (default blend, $\rho \in [0.06, 0.15]$), and `Rare` (`rare_pair`-only, baseline locus MAF `< 3%`, composite carrier prevalence $\rho \in [0.015, 0.04]$ — testing whether soft multi-locus pooling rescues rare patterns despite `< 0.05` independent pairwise expectation).
     - **Multi-chromosome breadth:** `L = 2` (uniform pool `C = 8`; `H1b-loc` replaces `1/epoch` across `6` chromosomes), `L = 4` (`C = 12`; `H1b-loc` replaces `1/epoch` across `8` chromosomes), and `L = 6` (`C = 16`; `H1b-loc` replaces `2/epoch` across `14` chromosomes to reach `0/6` endpoint overlap), directly testing whether pooling across `4–6` chromosomes resolves histories where `2`-locus pairs fail.
3. **Higher-order conditional interaction suite (`Grid M3` — Tier S2):**
   - Tests `H2b` (structural inversion at constant composition), `H5a-S2` (disjoint-locus isomorphic conditional interaction), `H4b` (interaction disintegration and reassembly), and `N1-S2` (PC-cline null) on `Common` and `Mixed` tiers across `L1`, `L2`, and `L3` (`64` evaluation replicates per regime per ladder), comparing `5`-horizon resolution against a coarsened `3`-horizon split (`Pre-1000 BCE`, `1000 BCE–500 CE`, `>= 500 CE`) to pinpoint the exact sample-size floor for Tier S2 interactions.
4. **Search-multiplicity and sparse-tail stress checks (`Grid M4` — `L3`):**
   - **Full-autosome decoy stress:** Expand the uniform candidate pool from `C = 12` to `C = 22` chromosomes (all `22` autosomes searched without knowing active coordinates) on `32` evaluation replicates per regime (`Mixed`, `L = 4`, `L3`), measuring how much search multiplicity shifts precision and abstention (paralleling [studies/guidance](../studies/guidance/README.md)).
   - **Unbalanced 8-era tail check:** Repeat `Grid M1` (`L3`, `32` evaluation replicates per regime) using unmerged `Paleo_Meso` (`349` catalog) and `Post_Med` (`374` catalog) endpoint counts to quantify resolution loss in sparse boundary eras.

## Inference pipeline and mandatory baselines

### Blinded inference pipeline (`EvolutionTracker`)

For every replicate, `EvolutionTracker` operates identically across `L1`, `L2`, and `L3` (with `L1` using exact two-copy haplotype state indicators and `L2`/`L3` using `pattern_atlas.models.recognition` two-copy posteriors):

1. **Local recognition:** Compute soft posteriors $p_{i,u}$ (and flanking *cis* state posteriors) for all candidate loci on both discovery and replication splits.
2. **Per-epoch module & structure discovery (discovery split) + replication scoring (replication split):**
   - Fit `LOCO PC1..PC10` + assay/coverage logistic baselines $\hat{\beta}_u(t, \text{PC}_i)$ on discovery.
   - Fit nested latent composite models ($K = 0$ independent, $K = 1$ single composite, $K = 2$ two-branch/two-module composite) via EM on discovery using the exact Bayes marginal likelihood factor above, and evaluate held-out $\Delta \ell_{\text{raw}}(t)$, $\Delta \ell_{\text{adj}}(t)$, $\Delta \ell_{K=2\text{ vs }1}(t)$, $\kappa_{\text{excl}}(t)$, and Tier S2 contrast $I(t)$ strictly on the replication split.
   - Retain only modules and structural contrasts clearing calibration-frozen replication thresholds.
3. **Cross-epoch trajectory and genealogy classification:**
   - Build the epoch-to-epoch transition graph linking replicated modules via $J_{\text{state}}(t, t+1)$, $J_{\text{locus}}(t, t+1)$, $\Phi_{\text{struct}}(t, t')$, $\Delta \kappa_{\text{fuse}}$, and *cis* flanking continuity $S_{\text{flank}}$.
   - Run `49` deterministic within-replicate epoch-order / bridge-rewiring permutations whenever a candidate chain spans `>= 3` epochs with low endpoint overlap ($J_{\text{state}}(0, 4) < 0.25$) to test whether sequential transitions beat scrambled orderings.
   - Apply a transparent, calibration-frozen hierarchical decision rule emitting `{H1, H2, H3, H4, H5, N1, ABSTAIN}` (with explicit subtype tags `H1a/H1b`, `H2a/H2b`, `H5a/H5b`, and `ABSTAIN_GAP` vs. `ABSTAIN_LOW_POWER`):
     - If no epoch clears PC-adjusted replication cohesion ($\max_t \Delta \ell_{\text{adj}}(t) < \theta_{\text{adj}}$ and no Tier S2 contrast clears $\theta_{S2}$), emit `NULL_ANCESTRY` (`N1`) if raw coupling is significant or `ABSTAIN_LOW_POWER` otherwise.
     - Explicitly distinguish **observed decoupling** (intermediate epochs have sufficient callable constituent mass $N_{\text{eff}}(t) \ge \theta_{\text{eff}}$ AND $\Delta \ell_{\text{adj}}(t) < \theta_{\text{decouple}}$ → evidence for `H4`) from **missing/unpowered intermediate epochs** ($N_{\text{eff}}(t) < \theta_{\text{eff}}$ → emit `ABSTAIN_GAP` unless *cis* flanking continuity clears $\theta_{\text{flank}}$ for continuity or orthogonality).
     - Classify replicated `K=1 → K=2` with negative cross-branch exclusivity (or replicated Tier S2 inversion) as `H2`; replicated disjoint-modules $\to$ positive fusion as `H3`; zero-bridge high-$\Phi_{\text{struct}}$ or orthogonal-flank recurrence as `H5`; and continuous single-lineage chains passing the epoch-order permutation test as `H1` (`H1a` if $J_{\text{state}}(0,4) > 0$, `H1b` if $J_{\text{state}}(0,4) = 0$).
     - Whenever top-two competing history log-evidence scores fall within the calibration-frozen ambiguity margin $\delta_{\text{abstain}}$, emit `ABSTAIN` rather than forcing a guess.

### Mandatory comparator baselines

Every evaluation cell compares `EvolutionTracker` against four ablations to attribute gains cleanly:

| Baseline | What it removes | Question it answers |
|---|---|---|
| **`HardBinary`** | Replaces soft posteriors $p_{i,u}$ with hard `P >= 0.8` binary indicators. | How much multi-chromosome resolution is recovered by soft partial-evidence propagation? |
| **`AnchoredCore`** | Restricts trajectories to chains retaining at least one fixed constituent from `H0` to `H4`. | How much continuous evolution (`H1b`) and structural convergence (`H5a`) is missed by core-anchored tracking? |
| **`SingleLocus_Marginal`** | Scores per-locus trajectories independently without cross-chromosome latent coupling (the current `Biographies` baseline). | Which histories (`H2`, `H3`, `H4`, `N1`) are fundamentally invisible to single-locus timelines? |
| **`Unadjusted_Raw`** | Removes `LOCO PC1..PC10` conditioning from $\beta_u(t, \text{PC}_i)$ and coupling scores. | How severely does smooth macro-ancestry drift (`N1`) inflate false evolutionary histories without ancestry adjustment? |

## Decision criteria, Phase 2 gate, and verification

### Calibration and pre-registered criteria

All numeric thresholds ($\theta_{\text{adj}}$, $\theta_{\text{step}}$, $\theta_{\text{eff}}$, $\theta_{\text{decouple}}$, $\theta_{\text{flank}}$, $\theta_{S2}$, $\delta_{\text{abstain}}$) are tuned **strictly on the calibration half** to target:
- `<= 2 / 32` (`<= 6.25%`) calibration false positives on `N1a` (smooth PC drift),
- `<= 1 / 32` (`<= 3.1%`) calibration false `H4` (reassembly) calls on `N2a` (hard unsampled refuge),
- `>= 90%` calibration precision among non-abstained calls on `H1–H5`.

Once sealed, the thresholds are frozen and applied untouched to the evaluation half. Every report gives raw counts (`k/n`), full `7 × 7` confusion + abstention matrices, subtype breakdowns, and paired `10,000`-resample bootstrap 95% intervals over whole replicates. On the evaluation half of `Grid M1` (`L3` ancient sparsity), pre-registered pass criteria are:

1. **Macro-ancestry control (`N1a`, `N1b`):** False-history rate (`H1–H5`) `<= 5%` (`<= 3 / 64`) on both synthetic PC-cline drift (`N1a`) and the empirical real-genome permutation null (`N1b`).
2. **Abstention discipline (`N2a`):** `>= 80%` (`>= 51 / 64`) proper `ABSTAIN_GAP` rate and `<= 5%` (`<= 3 / 64`) false `H4` reassembly calls on hard unsampled-refuge trials.
3. **Overall precision among called histories (`H1–H5`):** `>= 90%` precision across non-abstained calls, with `EvolutionTracker` beating `HardBinary`, `SingleLocus_Marginal`, and `Unadjusted_Raw` by `>= 10` percentage points in macro F1 or null specificity (positive lower bound of the paired 95% bootstrap interval).
4. **Unanchored / Ship-of-Theseus test (`H1b`):** Positive recall on `H1b` under `L3` (reported with raw counts `k/n` against `0%` for `AnchoredCore`) while maintaining `<= 5%` false chain calls under the epoch-order permutation null.

### Gate to Phase 2 (empirical `atlas-catalog` study)

This benchmark directly governs what we are permitted to claim when applying `EvolutionTracker` to real ancient genomes in Phase 2:
- **Admitted for empirical classification:** Only `(regime, frequency_tier, breadth_L, structural_tier)` cells that achieve `>= 90%` evaluation precision and `<= 5%` null false-positive rate on `L3` ancient sparsity.
- **Marked abstain-only / unresolvable on current data:** Any regime or tier that passes `L1`/`L2` yet falls below precision or recall floors on `L3` (quantifying whether the barrier is phase ambiguity in `L1 → L2` or coverage sparsity in `L2 → L3`).

### Runtime scaling, determinism, and stopping rule

Before launching the full evaluation grid, run a `< 30 s` timing and memory pilot (`4` replicates per regime on `L3`) to measure exact wall-clock scaling and peak RAM, and ask for approval if full execution would exceed `20 min` or write `> 10 GB` of temporary data. Run the final benchmark twice with distinct worker counts (`--workers 4` and `--workers 3`, `OPENBLAS_NUM_THREADS=1`, `-W error`) and require byte-identical JSON outputs (`cmp`). Verify `pattern_atlas` standard-library core isolation (`python3 -BS -c "import pattern_atlas, pattern_atlas.cli"`), `python3 -B verify.py`, and `python3 -B -W error -m unittest discover -s tests -v`. Stop after scoring the pre-registered grids without retuning thresholds or definitions after inspecting evaluation results.
