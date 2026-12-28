# Probabilistic Pattern Recognition and Matched Rare-Marker Controls

## Question and scope

Discovering recurring patterns in a large catalog and recognizing those patterns in a single sparse genome solve different statistical problems. The [local population search](POPULATION.md) required both minor alleles of a low-frequency pair—or posterior weights above one half across every part of a local combination—to appear simultaneously in the same person. That conjunction kept shuffled controls near zero (`0 / 769,254` low-frequency pairs, `2 / 128,144` template pairs, and `0 / 136,012` triples), yet on a sparse heterozygous ancient genome a strict conjunction discards partial observations, abstains on single-site missingness, and treats a `(minor, major)` draw from opposite chromosome copies as a non-match.

This design pre-registers two linked tests on the frozen working catalog (`atlas-catalog`, store manifest SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`, commit `9b93941`, package version `0.1.0`) and the pinned Tàrrega-inclusive 45-panel bundle (`8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`, release `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`):

1. **Matched rare-marker control:** Do the `8,425` unique `< 3%` MAF transversions selected by `atlas-catalog`'s `7,578` `rare_pair` vertices outperform equally sized collections of non-selected `< 3%` MAF transversions matched on reference frequency and call rate, and how do they compare with all `65,451` reference-eligible `< 3%` MAF transversions?
2. **Probabilistic copy-aware pattern recognition:** Keeping the stored `atlas-catalog` graph untouched, does probabilistic recognition that preserves partial evidence, models both chromosome copies, and rewards coherent multi-marker observations outperform both hard conjunctions and matched copy-aware single-SNP baselines—across unsupervised masked allele prediction, held-out ancient regional separation, and high-powered cold genome-wide recovery of sparse heterozygous tracts?

The working catalog, `studies/`, and all upstream releases remain read-only. No `ibd_clade` core vertices are evaluated or modified.

## Strict split isolation

Reuse the exact family-isolated person split recorded in `atlas-catalog` (`13,152` individuals across `3` roles):

- **`reference` (`2,069` individuals):** Sets marker eligibility, smoothed reference allele frequencies (`p_ref`), the `65,451`-marker `< 3%` MAF transversion pool, the frequency and call-rate matching strata for random rare-marker controls, and leave-one-chromosome-out (LOCO) `PC1..PC10`.
- **`catalog` (`8,273` individuals):** Discovered the `13,801` `short_ld` templates (`3,660` windows), `7,578` `rare_pair` vertices (`3,131` connected clusters), and `935` `local_combination` vertices; supplies all unsupervised rare-cluster haplotype fits, inter-window transition matrices, and supervised regional frequency or mixture parameters.
- **`fit` (`2,810` individuals, `1,853` unique nuclear family units):** Strictly held out from `reference` frequency/MAF selection, `catalog` pattern discovery, and `catalog` parameter fitting. Every evaluation draws at most one deterministic representative per `family_unit` (lowest `master_id`), preventing nuclear-family leakage across splits or within test sets.

## Probabilistic recognition models (`pattern_atlas.models.recognition`)

All models share the same genotyping error parameter (`e = 0.005`), accept both pseudohaploid single draws (`0`, `1`, `-1` missing) and diploid dosages (`0`, `1`, `2`, `-1` missing), marginalize missing sites cleanly without hard marker-count abstention floors, and distinguish `0`, `1`, and `2` carried copies.

### 1. Connected rare-cluster two-copy mixture (`RareCluster_CopyAware`)

The `15,341` `overlaps` edges among `atlas-catalog`'s `7,578` `rare_pair` vertices partition the `8,425` unique rare transversions into `3,131` local connected clusters (`2,064` isolated pairs and `1,067` multi-marker clusters of `3–20` markers; median span `0.0165 cM`, maximum `0.8838 cM`). Polarize every marker in cluster $C$ (`m` markers) so `1` denotes the stored minor draw and `0` denotes the major draw.

For each cluster $C$, fit a compact haplotype mixture strictly on `catalog` individuals:
- State `0` represents a non-carrier background chromosome with allele vector $p_0$ initialized from `reference` minor frequencies (`p_ref`).
- States $k = 1 \dots K$ represent rare haplotype profiles $h_k \in [0, 1]^m$ ($K = 1$ for $m \le 3$; allow $K \in \{1, 2\}$ selected by BIC on `catalog` when $m \ge 4$ so bridged clusters can separate two sub-haplotypes), initialized with high minor-allele weight and refined by two-copy EM under exact unordered copy pairs $(c_1, c_2) \in \{0 \dots K\}^2$.

Given two chromosome states $(c_1, c_2)$ with error-adjusted allele probabilities $\mu_{c,j} = e + (1 - 2e) \theta_{c,j}$:
- A pseudohaploid draw $x_j \in \{0, 1\}$ has emission probability $q_j = \frac{1}{2}(\mu_{c_1,j} + \mu_{c_2,j})$.
- A diploid genotype $g_j \in \{0, 1, 2\}$ has exact convolution probabilities $(1-\mu_{c_1,j})(1-\mu_{c_2,j})$, $\mu_{c_1,j}(1-\mu_{c_2,j}) + (1-\mu_{c_1,j})\mu_{c_2,j}$, and $\mu_{c_1,j}\mu_{c_2,j}$.

For any population or cohort $s$ (estimated strictly on `catalog`), EM with frozen `catalog` haplotype profiles $h_k$ estimates the cohort's chromosome-level haplotype weights $\pi_s = (\pi_{s,0}, \dots, \pi_{s,K})$ and smoothed non-carrier residual frequencies $p_{s,0}$ (shrunk toward `p_ref` with pseudocount $\alpha = 0.5$). The exact cluster marginal likelihood for an individual carrying one chromosome from cohort $s_1$ and one from cohort $s_2$ is:

$$P(x_C \mid s_1, s_2) = \sum_{c_1=0}^{K} \sum_{c_2=0}^{K} \pi_{s_1, c_1}\, \pi_{s_2, c_2} \prod_{j \in \text{obs}(C)} P_{\text{emit}}\!\left(x_j \mid \mu_{s_1, c_1, j},\, \mu_{s_2, c_2, j}\right).$$

Pure regional scoring evaluates $\log P(x_C \mid A, A) - \log P(x_C \mid B, B)$; heterozygous 1-copy carrier recognition evaluates $\log P(x_C \mid A, B) - \log P(x_C \mid B, B)$. By construction:
- Missing sites contribute `0` log-likelihood rather than collapsing the cluster.
- Observing one rare allele and one major allele (`(1, 0)`) under a 1-copy hypothesis preserves positive evidence rather than returning a binary non-match penalty.
- Observing multiple coupled rare alleles yields super-additive specificity when the haplotype is concentrated in cohort $A$ and uncoupled in cohort $B$, while preventing naive single-SNP double-counting inside large shared LD clusters.

### 2. Two-copy `short_ld` likelihood (`ShortLD_2Copy`) and `local_combination` chain HMM (`LC_HMM_2Copy`)

For every `short_ld` window (`3,660` windows, `K <= 4` frozen templates plus background), replace the 1-copy `MIN_OBS_WINDOW = 6` softmax with the exact unordered two-copy state model over $(c_1, c_2) \in \{0 \dots K\}^2$ (`<= 15` unique unordered states per window) with `MIN_OBS = 1` (zero markers yield `0.0` log-likelihood). On `catalog` training cohorts, estimate per-window chromosome-level state weights $\pi_s$ by EM using the frozen `atlas-catalog` template sequences `seq` and `p_ref`, then score pure $(A, A)$ vs. $(B, B)$ or heterozygous $(A, B)$ vs. $(B, B)$ marginal log-likelihood ratios.

For each `local_combination` vertex (`909` template pairs, `10` conditional triples, and `16` mixed `rare_pair + short_ld` pairs), form the ordered part chain $t = 1 \dots L$ (`L in {2, 3}`). Each part carries its copy-state emission table (`(K_t + 1)` chromosome states per copy for `short_ld`, or `2` chromosome states for a `rare_pair` cluster). Estimate chromosome-level part-to-part transition matrices $T_{t \to t+1}$ strictly on `catalog` via forward-backward EM regularized toward independent recombination (`r = 0.5 * (1 - exp(-2 * d_cM / 100))` transition toward marginal weights $\pi$), and evaluate the exact two-copy chain marginal likelihood over $(c_{1,t}, c_{2,t})$ by summing over both copies independently. Missing parts contribute uniform emissions (`1.0`) so the chain bridges gaps cleanly instead of abstaining.

### 3. Matched single-SNP and shuffled baselines

To separate copy-aware single-site math from multi-marker pattern lift, every comparison includes:
- **`SingleSNP_Naive`:** Independent single-marker Bayesian LLR (`AA vs. BB`, matching `pattern_atlas_v3_benchmark`), smoothed with $\alpha = 0.5$.
- **`SingleSNP_CopyAware`:** Exact 1-copy independent single-marker LLR (`q_1 = 0.5 p_A + 0.5 p_B` vs. `q_0 = p_B` for pseudohaploid draws; exact diploid convolution for diploid calls) on the **exact same deduplicated marker columns**.
- **`RP_Binary` / `LC_Binary` / `LC_Product` / `ShortLD_1Copy`:** Current conjunction and 1-copy `MIN_OBS = 6` baselines.
- **Within-class column/window shuffle (`RP_Cluster_Shuffled`, `LC_HMM_Shuffled`):** Permute held-out test individuals independently across markers within each rare cluster (or across windows within each `local_combination`) inside each evaluation class (`5` deterministic seeds), preserving exact per-marker marginal frequencies and missingness while breaking multi-marker coherence.

## Pre-registered evaluation modules

### Module 1: Matched rare-marker selection control

Identify the exact `65,451` reference-eligible `< 3%` MAF transversions using `estimate_reference_frequencies` and `reference_counts.smoothed` on `reference` (`2,069` individuals), matching `audits/population.json`. Partition them into `AtlasRare` (`8,425` unique columns in `rare_pair`), `NonAtlasRare` (`57,026`), and `AllRare` (`65,451`).

Generate `R = 5` deterministic SHA-256-seeded `MatchedRandomRare` draws of `8,425` markers from `NonAtlasRare`, matched 1-to-1 without replacement within each chromosome on `(ref_maf_bin, ref_cov_bin)` (`20` equal-count MAF bins × `10` equal-count call-rate bins computed strictly on `reference`, with deterministic nearest-bin expansion on the same chromosome if a cell has fewer non-atlas candidates). Verify and log achieved `reference` and held-out `fit` MAF/call-rate mean, median, and Kolmogorov–Smirnov deltas before scoring.

### Module 2: Unsupervised masked allele prediction on held-out `fit` families (`n = 1,853`)

Evaluate pure unsupervised pattern recognition with zero population labels across all `1,853` held-out `fit` family representatives:
1. **Rare clusters (`3,131` clusters, `8,425` markers):** Leave each observed rare marker $j$ out in turn and predict its draw from the remaining $m - 1$ markers in cluster $C$, comparing `RefFreq`, `BinaryPair` (empirical conditional rate on `catalog` given whether any remaining `rare_pair` in $C$ fired), and `RareCluster_CopyAware`. Report mean Brier score, log-loss, and AUC overall, split by `m = 2` vs. `m >= 3`, and stratified by observed minor-allele count among remaining cluster markers (`0`, `1`, `>= 2`).
2. **`short_ld` windows (`3,660` windows):** Leave each observed marker out in turn and predict its draw from the remaining window markers, comparing `RefFreq`, `ShortLD_1Copy` (`MIN_OBS = 6`, defaulting to `RefFreq` below `6`), `ShortLD_1Copy_NoFloor` (`MIN_OBS = 1`), and `ShortLD_2Copy` (`MIN_OBS = 1`), reporting both all calls and sparse `1–5`-remaining-marker strata.

### Module 3: Pure ancient regional separation on held-out `fit` families (`12` contrasts)

Train all models strictly on `catalog` and evaluate strictly on held-out `fit` family representatives across `12` pre-registered `owning_panel` pairs covering East Asia, Siberia, Americas, Oceania, South/Central Asia, Caucasus, Mediterranean, and Europe (every side has `>= 18` held-out `fit` families and `>= 36` `catalog` families):

| # | Panel A (`catalog` / `fit` fams) | Panel B (`catalog` / `fit` fams) |
|---|---|---|
| 1 | `east_asia_plains_ne_jp_kr` (`231` / `36`) | `east_asia_tibet_sw` (`185` / `53`) |
| 2 | `east_asia_plains_ne_jp_kr` (`231` / `36`) | `siberia_far_east` (`221` / `66`) |
| 3 | `east_asia_tibet_sw` (`185` / `53`) | `siberia_far_east` (`221` / `66`) |
| 4 | `siberia_far_east` (`221` / `66`) | `steppe_altai` (`183` / `26`) |
| 5 | `americas` (`724` / `138`) | `siberia_far_east` (`221` / `66`) |
| 6 | `oceania_isea` (`88` / `39`) | `pacific` (`36` / `60`) |
| 7 | `south_caucasus` (`205` / `40`) | `aegean_anatolia_ba` (`119` / `29`) |
| 8 | `central_europe_neolithic_ca` (`392` / `99`) | `central_europe_steppe_ba` (`361` / `138`) |
| 9 | `pontic_volga_steppe_ba` (`448` / `123`) | `central_europe_steppe_ba` (`361` / `138`) |
| 10 | `iron_age_nw_europe` (`697` / `124`) | `medieval_nw_europe` (`576` / `58`) |
| 11 | `roman_iberia` (`173` / `26`) | `punic_greek_med` (`237` / `18`) |
| 12 | `south_asia_himalayas` (`117` / `19`) | `central_asia_bmac_steppe` (`244` / `24`) |

For each contrast report held-out AUC, mean test log-likelihood, and LOCO-`PC1..PC10`-residualized AUC across all marker sets (`AtlasRare`, `MatchedRandomRare`, `AllRare`, `CommonTV`) and scoring models (`RP_Binary`, `RP_SingleSNP`, `RP_Cluster_CopyAware`, `RP_Cluster_Shuffled`, `ShortLD_1Copy`, `ShortLD_2Copy`, `LC_Binary`, `LC_Product`, `LC_Additive_1Copy`, `LC_Additive_2Copy`, `LC_HMM_2Copy`, `LC_HMM_Shuffled`, `LC_SingleSNP`).

### Module 4: Cold genome-wide heterozygous 1-copy tract rediscovery (`1,200` real-genotype trials)

Partition the 22 autosomes into non-overlapping `4 Mb` bins (`[4k, 4k + 4) Mb`, keeping bins containing `>= 1` `short_ld` window). Construct `200` deterministic SHA-256-seeded real-genotype heterozygous 1-copy trials for each of `6` held-out `(Donor D, Background B)` contrasts (`1,200` total pseudohaploid trials):

1. `EastAsia` (`east_asia_plains_ne_jp_kr` + `east_asia_tibet_sw`, `89` `fit` fams) in `NWEurope` (`iron_age_nw_europe` + `medieval_nw_europe`, `182` `fit` fams)
2. `SiberiaFarEast` (`siberia_far_east`, `66` fams) in `NWEurope` (`182` fams)
3. `Americas` (`americas`, `138` fams) in `NWEurope` (`182` fams)
4. `OceaniaPacific` (`oceania_isea` + `pacific`, `99` fams) in `NWEurope` (`182` fams)
5. `PonticVolgaSteppe` (`123` fams) in `CentralEuropeNeolithic` (`99` fams)
6. `EastAsiaPlains` (`36` fams) in `EastAsiaTibetSW` (`53` fams)

In each trial `(d, b, bin_t)`, every marker outside `bin_t` carries real held-out background individual `b`'s native draw (and native missingness); inside `bin_t`, each marker independently samples chromosome copy `1` (real donor `d`'s draw) or copy `0` (real background `b`'s draw) with probability `1/2`, preserving authentic ancient missingness and haplotype LD with zero synthetic allele simulation. Run an additional `200`-trial **diploid heterozygous** companion check (`EastAsia` in `NWEurope`, combining one draw from `d` and one from `b` into `g in {0, 1, 2}` where both are called).

Score every `4 Mb` bin cold across the full autosome and report tie-safe mid-rank of `bin_t` (median, mean, genome-wide AUC, Top-1, Top-10, Top-25 recall, and paired sign/Wilcoxon tests between competing methods), both across all `200` trials and stratified on trials whose `bin_t` contains `>= 1` `rare_pair` cluster (or `>= 1` `local_combination`). Evaluate individual layers and combined multi-scale scores (`CommonTV_CopyAware + {RP_SingleSNP_CopyAware, RP_Cluster_CopyAware, MatchedRandomRare_CopyAware, AllRare_CopyAware}`, `ShortLD_2Copy + RP_Cluster_CopyAware`).

## Decision criteria, verification, and stopping rule

- **Matched rare-marker control:** `AtlasRare` supports marker-selection value beyond the `< 3%` MAF tier if it beats the `5`-draw `MatchedRandomRare` mean on `>= 9/12` regional pairs or improves Top-10 recall and paired rank (`p < 0.05`) on `>= 4/6` cold rediscovery contrasts. If `AtlasRare` tracks `MatchedRandomRare` while `AllRare` improves further, report that the gain reflects the `< 3%` MAF tier rather than co-occurrence selection.
- **Probabilistic rare-cluster recognition:** `RareCluster_CopyAware` must improve unsupervised masked Brier/log-loss over `RefFreq` and `BinaryPair` in Module 2, beat `RP_Binary` across Modules 3–4, and—to claim pattern-level lift over additive single SNPs on identical markers—outperform **both** `RP_SingleSNP_CopyAware` and `RP_Cluster_Shuffled` consistently (`p < 0.05`).
- **Probabilistic `short_ld` / `local_combination` recognition:** Measure both recovery over `ShortLD_1Copy` / `LC_Binary` / `LC_Product` and any remaining gap relative to `LC_SingleSNP_CopyAware`, separating inference gains from `K <= 4` common-TV representation limits.
- **Determinism and repository checks:** Run the full audit twice with different worker counts (e.g., `4` and `3`), verify byte-identical JSON output (`cmp`), verify stdlib-only core isolation (`python3 -BS -c "import pattern_atlas, pattern_atlas.cli"`), and pass `python3 -B verify.py` and `python3 -B -W error -m unittest discover -s tests -v`. Stop after completing the four pre-registered modules; do not tune hyperparameters or thresholds after viewing held-out `fit` results.
