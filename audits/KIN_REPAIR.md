# Copy-Constrained Single-Chromosome Sparsity Repair Using Close Kin

Combining close relatives improves sparse single-chromosome reconstruction when biological inheritance and local linkage align, yet blind kinship pooling can hurt accuracy where a compact core already predicts itself well. Across contiguous parental chromosome blocks, pooling multiple children under an exact diploid model beats both the best-covered single child and unrelated cemetery neighbors, and conditioning on a recorded co-parent adds a further gain by separating which parent supplied each allele. Inside sparse predictive haplotype cores, however, the value of kin repair depends sharply on core width and local copy compatibility: wider regional extensions benefit substantially from relatives who overlap the locus on a shared segment or pass a flanking opposite-copy check, whereas tight, near-deterministic cores see no squared-error gain from external relatives. On parent-child trios, multi-marker deep cores recover more parent-of-origin calls while suffering far fewer false inconsistencies under sequencing error than frequency-matched single markers, whereas hard imputation from outside relatives rescues no missingness-blocked trio calls.

[Pre-registered design](KIN_REPAIR_DESIGN.md) · [Complete numerical ledger](kin_repair.json) · [Runner](kin_repair.py) · [Standalone verifier](verify_kin_repair.py)

---

## Study scope, inputs, and verification

This audit executes **deferred Module C** from [PERSISTENCE_SCALE_DESIGN.md](PERSISTENCE_SCALE_DESIGN.md) under the pre-registered protocol committed in [KIN_REPAIR_DESIGN.md](KIN_REPAIR_DESIGN.md) (`SHA-256` `dfc3ad4b3a9003a29373919b5073ee99a3152866f0e6db9ddc47cc9df8716625`). Every primary calculation ran strictly read-only on frozen `atlas-catalog` (`91f503e7...`, `13,152` dated people), `genetic-networks` release `5b5f6c49...`, genotype bundle `8baa81f0...`, Study 73 `all_rare_haplotypes.tsv` (`66fc51eb...`), Study 91 `core_triage.tsv` (`7656b95b...`), and Study 92 `locus_inventory.tsv` (`b278d184...`).

- **Strict split isolation and non-Carpathian controls:** Two-copy haplotype models (`fit_rare_cluster`) were fitted strictly on `catalog` (`8,273` people) and reference allele frequencies (`p_ref`) strictly on `reference` (`2,069` people). Every focal individual, multi-child parent, co-parent, child, trio, and close-kin donor comes strictly from held-out `fit` (`2,810` people). Disjoint-component unrelated comparators were drawn deterministically from `fit + reference`, never `catalog` (same-site matching succeeded for `137 / 159` multi-child parents and `2,311 / 2,808` single-comparator focal people; the remaining `22 / 159` and `497 / 2,808` used same-panel disjoint-component fallback). Primary inference uses component-equalized weights with `1,000` component-clustered block bootstraps across `leave_carpathian_out`, `excl_top2_carpathian` (dropping components `51` and `8235`), and `all_fit`.
- **Confirmatory split and minor protocol note:** Because an exploratory feasibility pass inspected chromosomes `21–22`, Module C1 evaluates the `20` strictly unpeeked autosomes (`chr 1–20`) as its primary confirmatory endpoint alongside all `22` autosomes (`chr 1–22`). One bounded scope difference from the initial design text remains: Module C1b evaluates all `35` M+F multi-child couples across genome-wide held-out single-draw transversions rather than adding a separate Karasuk-3 diploid heterozygote table.
- **Verification and determinism:** All five planted-truth unit tests in [test_kin_repair.py](../tests/test_kin_repair.py) and all three boundary tests in [test_architecture.py](../tests/test_architecture.py) passed under `-W error` before empirical scoring. The full 22-autosome run (`6` workers, `OPENBLAS_NUM_THREADS=1`, `124.3 s`) matched byte-identical per-chromosome digests against in-process serial re-scoring on chromosomes `21` and `22` (`serial_determinism.all_byte_identical == true`). All pins, counts, and decision-gate flags reconcile under `python3 -B -W error audits/verify_kin_repair.py` (`kin_repair.json` `SHA-256` `9ea271d4fc17d9ec1864a1cfabf78a242808465764ee950cc6ba4ea8011a3c66`).

### Pre-registered decision gate summary

| Gate | Pre-registered criterion | Observed outcome | Status |
|---|---|---|---|
| **Gate C1a** | `sib_exch` beats `best_child` and `unrel_k` on unpeeked `chr 1–20`, `2 cM`, `leave_carpathian_out` (all `4` whole & gap pairs: $p \le 0.01$ and component win rate $\ge 70\%$) | Whole `-3.43%` vs. `best_child` (`34/34`, $p = 0.001$) and `-12.79%` vs. `unrel_k` (`34/34`, $p = 0.001$); gap `-7.58%` vs. `best_child` (`34/34`, $p = 0.001$) and `-10.26%` vs. `unrel_k` (`33/34`, $p = 0.001$) | **Passed (`4/4`)** |
| **Gate C1b (co-parent)** | Co-parent-conditioned `coparent_exch` beats unconditioned `sib_exch` on `chr 1–20`, `2 cM`, `leave_carpathian_out` ($p \le 0.01$) | Whole `-1.25%` (`7/7` comps, $p = 0.001$); both-observed `-1.86%` (`7/7`, $p = 0.001$); `-5.09%` vs. `best_child` | **Passed** |
| **Gate C1b (copy-state)** | Ordered `sib_copy` beats exchangeable `sib_exch` on marginal parental draws (unconditioned and co-parent-conditioned, $p \le 0.01$) | Unconditioned `+0.004%` ($p = 0.870$); co-parent-conditioned `+0.020%` ($p = 0.922$) — exact marginal symmetry tie | **Null recorded** |
| **Gate C2a** | Ungated `focal_plus_ibd` beats BOTH `focal_em` and `focal_unrel` on BOTH Brier and log-loss across `reg29` and `s73_tier1` (`leave_carpathian_out`, `ALL` & `CAR`, `16` tests at $p \le 0.01$) | `4 / 16` pass at $p \le 0.01$ (`reg29` `CAR` log-loss vs. `focal_em` $p = 0.007$ and `focal_unrel` $p = 0.001$; `s73_tier1` `ALL`/`CAR` log-loss vs. `focal_unrel` $p = 0.009, 0.010$); Brier misses on `reg29` ($p = 0.016–0.088$) and `s73_tier1` ($p = 0.030–0.396$) | **Not met (`4/16`)** (gating & `kin1` contrast below) |

---

## Module C1 — Contiguous withheld parental block reconstruction (`1 cM` and `2 cM`)

Across the `20` strictly unpeeked autosomes (`chr 1–20`), `159` held-out multi-child parents in `42` independent components yield `244,289` qualifying `2 cM` blocks (`20,641,912` whole-block and `1,515,858` gap-site transversion observations). Removing all `carpathian_migration` individuals leaves `62` multi-child parents across `34` independent components (`91,986` blocks, `7,700,006` whole-block and `568,797` gap observations; mean strongest-child block coverage `80.2%`).

### 1. Exchangeable multi-child pooling beats `best_child` and unrelated controls across every component

| Stratum · scale (`blocks / parents / comps`) | Slice (`n` sites) | `ref_freq` Brier | `unrel_k` Brier | `best_child` Brier | `sib_exch` Brier | `sib_exch` vs. `best_child` (`p`; wins) | `sib_exch` vs. `unrel_k` (`p`; wins) | Log-loss vs. `best_child` (`p`) |
|---|---|---:|---:|---:|---:|---|---|---|
| `leave_carpathian_out` · `2 cM` (`91,986 / 62 / 34`) | `whole` (`7,700,006`) | `0.07325` | `0.07621` | `0.06882` | **`0.06646`** | **`-3.43%`** (`0.001`; `34/34`) | **`-12.79%`** (`0.001`; `34/34`) | **`-3.48%`** (`0.001`) |
| `leave_carpathian_out` · `2 cM` | `gap` (`568,797`) | `0.07866` | `0.08102` | `0.07867` | **`0.07271`** | **`-7.58%`** (`0.001`; `34/34`) | **`-10.26%`** (`0.001`; `33/34`) | **`-6.84%`** (`0.001`) |
| `leave_carpathian_out` · `2 cM` | `both` (`4,543,949`) | `0.07202` | `0.07527` | `0.06642` | **`0.06298`** | **`-5.17%`** (`0.001`; `34/34`) | **`-16.33%`** (`0.001`; `34/34`) | **`-5.38%`** (`0.001`) |
| `leave_carpathian_out` · `1 cM` (`140,071 / 62 / 34`) | `whole` (`6,847,317`) | `0.07311` | `0.07606` | `0.06870` | **`0.06634`** | **`-3.43%`** (`0.001`; `34/34`) | **`-12.77%`** (`0.001`; `34/34`) | **`-3.47%`** (`0.001`) |
| `leave_carpathian_out` · `1 cM` | `gap` (`509,208`) | `0.07952` | `0.08212` | `0.07954` | **`0.07318`** | **`-8.00%`** (`0.001`; `34/34`) | **`-10.89%`** (`0.001`; `34/34`) | **`-7.40%`** (`0.001`) |
| `excl_top2_carpathian` · `2 cM` (`104,463 / 70 / 40`) | `whole` (`8,671,248`) | `0.07207` | `0.07534` | `0.06781` | **`0.06542`** | **`-3.53%`** (`0.001`; `40/40`) | **`-13.17%`** (`0.001`; `40/40`) | **`-3.59%`** (`0.001`) |
| `all_fit` · `2 cM` (`244,289 / 159 / 42`) | `whole` (`20,641,912`) | `0.07180` | `0.07513` | `0.06756` | **`0.06516`** | **`-3.56%`** (`0.001`; `42/42`) | **`-13.28%`** (`0.001`; `42/42`) | **`-3.63%`** (`0.001`) |
| `all_fit` · `2 cM` (`chr 1–22`, `253,494 / 159 / 42`) | `whole` (`21,226,627`) | `0.07182` | `0.07515` | `0.06756` | **`0.06517`** | **`-3.55%`** (`0.001`; `42/42`) | **`-13.29%`** (`0.001`; `42/42`) | **`-3.62%`** (`0.001`) |

Two mechanisms explain why this multi-child gain is consistent across all `42 / 42` components (`34 / 34` outside the Carpathian Basin) and practically identical between `chr 1–20` and `chr 1–22`. First, on sites missing in the strongest child (`gap`), additional children carry Mendelian copies of the parent's withheld alleles, lowering Brier error by `-7.58%` (`2 cM`) to `-8.00%` (`1 cM`) relative to falling back to reference frequencies. Second, even where the strongest child already has a call (`both`), observing another child constrains the parent's unobserved second chromosome copy and reduces pseudohaploid sampling noise, cutting Brier error by `-5.17%` (`leave_carpathian_out`) to `-5.26%` (`all_fit`).

Matched disjoint-component unrelated comparators fail completely as biological substitutes. Feeding unrelated same-site $k$-groups through the Mendelian likelihood (`unrel_k`) worsens Brier error above `ref_freq` (`0.07621` vs. `0.07325` whole-block, `+4.0%`), and empirical-Bayes shrinkage of unrelated site allele counts (`unrel_shrink`) still loses to `ref_freq` (`0.07479` vs. `0.07325`, `+2.11%`, winning in only `5 / 34` non-Carpathian components) because small finite-sample variance swamps local allele-frequency drift. The parental recovery lift therefore tracks true Mendelian inheritance rather than shared cemetery ancestry.

### 2. Module C1b — Co-parent conditioning sharpens reconstruction while unphased copy-splitting ties exchangeable Bayes

Across the `35` held-out M+F multi-child couples (`70` couple-parents in `11` components; `20` couple-parents in `7` components outside the Carpathian Basin; `103,767` blocks on `chr 1–20`, `107,627` on `chr 1–22`), conditioning each child's Mendelian emission on the recorded co-parent's observed call resolves which allele could have arrived from the other parent:

| Stratum (`blocks / couple-parents / comps`, `chr 1–20`) | Slice (`n` sites) | `best_child` Brier | `sib_exch` Brier | `coparent_exch` Brier | `coparent_exch` vs. `sib_exch` (`p`; wins) | `coparent_exch` vs. `best_child` (`p`; wins) | `coparent_copy` vs. `coparent_exch` (`p`) |
|---|---|---:|---:|---:|---|---|---|
| `leave_carpathian_out` (`28,860 / 20 / 7`) | `whole` (`2,519,204`) | `0.06795` | `0.06531` | **`0.06449`** | **`-1.25%`** (`0.001`; `7/7`) | **`-5.09%`** (`0.001`; `7/7`) | `+0.020%` (`0.922`) |
| `leave_carpathian_out` | `both` (`1,727,219`) | `0.06578` | `0.06250` | **`0.06134`** | **`-1.86%`** (`0.001`; `7/7`) | **`-6.74%`** (`0.001`; `7/7`) | `+0.034%` (`0.974`) |
| `leave_carpathian_out` | `gap` (`187,992`) | `0.08769` | `0.08196` | `0.08229` | `+0.40%` (`0.684`; `5/7`) | **`-6.16%`** (`0.001`; `6/7`) | `+0.009%` (`0.980`) |
| `excl_top2_carpathian` (`34,923 / 24 / 9`) | `whole` (`3,081,751`) | `0.06656` | `0.06389` | **`0.06309`** | **`-1.25%`** (`0.001`; `9/9`) | **`-5.22%`** (`0.001`; `9/9`) | `+0.018%` (`0.953`) |
| `all_fit` (`103,767 / 70 / 11`) | `whole` (`8,912,143`) | `0.06581` | `0.06321` | **`0.06240`** | **`-1.28%`** (`0.001`; `11/11`) | **`-5.19%`** (`0.001`; `11/11`) | `+0.017%` (`0.980`) |

Co-parent conditioning lowers Brier error in every single independent couple component (`7 / 7` non-Carpathian, `11 / 11` overall, $p = 0.001$), cutting whole-block error by a further `-1.25%` (`-0.90%` log-loss, $p = 0.001$) and both-observed error by `-1.86%` (`-1.34%` log-loss, $p = 0.001$) beyond unconditioned multi-child pooling. On `gap` sites (`187,992` observations, where only `1` or a few non-primary children cover the site), co-parent conditioning improves `5 / 7` non-Carpathian components (`8 / 11` overall) yet shows a slight mean Brier uptick (`+0.40%`, $p = 0.684$) because noisy single-draw co-parent calls occasionally pull sparse single-child likelihoods slightly too hard.

By contrast, **Gate C1b's sibling copy-state test records an exact symmetry null** in both unconditioned (`sib_copy` vs. `sib_exch`: `+0.004%`, $p = 0.870$ on `chr 1–20` `2 cM`) and co-parent-conditioned modes (`+0.020%`, $p = 0.922$). When the scoring target is an unphased random single draw from a diploid parent, chromosomes $A$ and $B$ contribute symmetrically ($P(y_j = 1 \mid g_{A,j}, g_{B,j}) = \tfrac{1}{2}(g_{A,j} + g_{B,j})$), so labeling two siblings as same-copy versus opposite-copy changes almost nothing about the marginal single-site parental allele probability once total sibling counts enter the Mendelian likelihood. Copy-state resolution matters for phasing two parental haplotypes apart, not for unphased single-site allele expectation.

---

## Module C2 — Copy-constrained sparse mini-Y and regional-extension repair

### 1. Module C2a — Why formal Gate C2a missed, and the mechanistic split across core widths

Evaluating masked single-marker prediction across all `31` deep mini-Y loci (`deep31`), all `29` regional extension loci (`reg29`), and all `122` Study 73 Tier-1 regional rare clusters (`s73_tier1`) exposes three distinct regimes (`leave_carpathian_out`, component-equalized bootstrap):

| Pattern set · kin mode (`n` sites `ALL` / `CAR`; comps) | `focal_em` vs. `ref` Brier (`ALL`) | `focal_kin` vs. `focal_em` Brier (`ALL`) | `focal_kin_gated` vs. `focal_em` Brier (`ALL`) | `focal_kin` vs. `focal_em` Brier (`CAR`) | `focal_kin_gated` vs. `focal_em` Brier (`CAR`) | `focal_kin_gated` vs. `focal_em` LL (`CAR`) | Flanking pairs abstained |
|---|---|---:|---:|---:|---:|---:|---:|
| **`reg29` · `ibd_spanning`** (`3,244 / 315`; `143 / 61`) | `-4.66%` (`0.021`) | `-10.42%` (`0.022`) | **`-13.22%`** (`0.001`) | `-14.68%` (`0.016`) | **`-16.56%`** (`0.001`) | **`-18.61%`** (`0.001`) | `910 / 2,909` (`31.3%`) |
| **`reg29` · `kin1`** (`13,885 / 1,872`; `290 / 224`) | `-4.12%` (`0.002`) | **`-7.75%`** (`0.001`) | **`-6.81%`** (`0.001`) | **`-10.58%`** (`0.001`) | **`-6.82%`** (`0.002`) | **`-7.58%`** (`0.001`) | `6,976 / 16,584` (`42.1%`) |
| **`s73_tier1` · `ibd_spanning`** (`24,106 / 1,781`; `260 / 65`) | `-24.12%` (`0.001`) | `-1.81%` (`0.396`) | `+2.81%` (`0.919`) | `-3.88%` (`0.219`) | `+0.62%` (`0.558`) | `-1.78%` (`0.321`) | `4,604 / 15,373` (`29.9%`) |
| **`s73_tier1` · `kin1`** (`106,426 / 3,910`; `300 / 233`) | `-20.86%` (`0.001`) | **`-3.49%`** (`0.001`) | **`-2.99%`** (`0.001`) | **`-4.54%`** (`0.011`) | **`-6.11%`** (`0.001`) | **`-13.16%`** (`0.001`) | `37,551 / 91,274` (`41.1%`) |
| **`deep31` · `ibd_spanning`** (`6,445 / 771`; `154 / 51`) | `-31.65%` (`0.001`) | `+0.71%` (`0.513`) | `+2.15%` (`0.688`) | `-3.66%` (`0.257`) | `+0.61%` (`0.525`) | `-2.07%` (`0.250`) | `1,315 / 4,206` (`31.3%`) |
| **`deep31` · `kin1`** (`31,046 / 3,021`; `292 / 241`) | `-36.06%` (`0.001`) | `+1.02%` (`0.704`) | `+1.31%` (`0.818`) | `-0.01%` (`0.514`) | `+0.28%` (`0.563`) | `-5.00%` (`0.026`) | `11,390 / 27,273` (`41.8%`) |

*Note: On `deep31`, ungated `focal_kin` still lowers carrier-context log-loss (`CAR` `ibd_spanning`: `-8.41%`, $p = 0.039$, `-9.99%` vs. `focal_unrel`, $p = 0.022$; `kin1`: `-7.40%`, $p = 0.005$, `-8.52%` vs. `focal_unrel`, $p = 0.002$) even while Brier stays near null. Full `excl_top2_carpathian` and `all_fit` strata match these directions throughout [kin_repair.json](kin_repair.json).*

Pre-registered **Gate C2a was not met (`4 / 16` required comparisons at $p \le 0.01$; `passed: false`)** because ungated `ibd_spanning` cleared $p \le 0.01$ only on `reg29` `CAR` log-loss (vs. `focal_em` `-18.31%`, $p = 0.007$; vs. `focal_unrel` `-19.91%`, $p = 0.001$) and `s73_tier1` log-loss vs. `focal_unrel` (`ALL` `-9.11%`, $p = 0.009$; `CAR` `-12.20%`, $p = 0.010$). On Brier score, ungated `ibd_spanning` fell short of $p \le 0.01$ on `reg29` (`ALL` `-10.42%`, $p = 0.022$ vs. `focal_em`, $p = 0.088$ vs. `focal_unrel`; `CAR` `-14.68%`, $p = 0.016$) and carried wide component-level variance on `s73_tier1` (`ALL` `-1.81%`, $p = 0.396$; `CAR` `-3.88%`, $p = 0.219$). Inspecting all three sets alongside the flanking opposite-copy gate and `kin1` clarifies the mechanism:

1. **Wide regional extensions (`reg29`, weak internal LD) gain the most from copy-gated `IBD` kin.** Because `reg29` loci span wider flanking intervals where `focal_em` improves over `ref_freq` by only `-4.66%` (`ALL`), adding an `IBD`-spanning relative supplies strong external signal (`-10.42%` `ALL`, `-14.68%` `CAR`), and adding the `±1 cM` flanking opposite-copy abstention gate (abstaining on `910 / 2,909` tested pairs, `31.3%`) cuts outlier mis-transfers and sharpens the gain to **`-13.22%` `ALL` ($p = 0.001$) and `-16.56%` `CAR` ($p = 0.001$, log-loss `-18.61%`, $p = 0.001$)**. On `reg29`, even broader `kin1` without measured `IBD` passes at $p = 0.001$ (`-7.75%` `ALL`, `-10.58%` `CAR`).
2. **Moderate regional rare clusters (`s73_tier1`) show a sample-size and gating trade-off.** Requiring measured `IBD` restricts `s73_tier1` `CAR` calls to just `65` components (`1,781` sites), where a handful of single-locus components dominate component-equalized Brier variance and over-abstention drops too many true carriers. Across the larger `kin1` sample (`233` `CAR` components, `3,910` sites; `300` `ALL` components, `106,426` sites), close kin consistently beat both `focal_em` (`-3.49%` `ALL` $p = 0.001$; `-4.54%` `CAR` $p = 0.011$) and `focal_unrel` (`-7.47%` `ALL`, `-5.36%` `CAR`, $p \le 0.008$), and **adding the flanking opposite-copy abstention gate (abstaining on `37,551 / 91,274` pairs, `41.1%`) strengthens `CAR` Brier recovery to `-6.11%` ($p = 0.001$, log-loss `-13.16%`, $p = 0.001$)**.
3. **Tight ancient mini-Y cores (`deep31`) are already near-saturated internally.** Because `focal_em` alone cuts Brier error by `-31.65%` to `-36.56%` over `ref_freq` (`233 / 292` components win), adding external relatives cannot reduce average Brier error (`+0.71%` `ibd_spanning`, `+1.02%` `kin1` on `ALL`; `-3.66%` and `-0.01%` on `CAR`). External relatives help `deep31` only in rare tail surprises where log-loss penalizes overconfident focal errors (`-7.40%` `kin1` `CAR` $p = 0.005$; `-8.41%` `ibd_spanning` `CAR` $p = 0.039$), indicating that tight `0.01 cM` cores should rely primarily on their own markers rather than blind kin updates.

### 2. Module C2b — Frequency-matched single-SNP trio benchmark and external IBD rescue

Directly resolving Study 92's open single-SNP control gap across all `141` held-out M+F trios (`5b5f6c49`) shows that selecting a single constituent SNP from an enriched core previously inflated single-SNP apparent yield. Comparing multi-marker cores against `20` strictly frequency-matched same-chromosome transversions per locus (`|p_ref - median(p_ref_core)| <= 0.005`, averaged across `20` error seeds each) separates yield from error resistance:

| Locus set · error rate | Multi-marker core: PO labels | Freq-matched single SNP (`mean20`): PO labels | Enrichment-selected constituent SNP: PO labels | Multi-marker core: `T_0` rate (`pos / den`) | Freq-matched single SNP: `T_0` rate (`pos / den`) | Enrichment-selected SNP: `T_0` rate (`pos / den`) | Parent dropout: Core vs. Freq-matched |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`deep31` · `0%`** | **`40.0`** | `22.45` | `47.0` | **`0.334%`** (`6.0 / 1,799.0`) | `1.910%` (`21.4 / 1,120.2`) | `1.902%` (`30.0 / 1,577.0`) | **`7.59%`** vs. `47.08%` |
| **`deep31` · `1%`** | **`39.55`** | `23.07` | `47.80` | **`0.389%`** (`6.6 / 1,696.5`) | `2.897%` (`31.8 / 1,099.0`) | `2.919%` (`45.1 / 1,543.5`) | **`8.26%`** vs. `56.16%` |
| **`deep31` · `2%`** | **`36.85`** | `23.96` | `48.45` | **`0.488%`** (`7.8 / 1,598.0`) | `3.834%` (`41.3 / 1,077.9`) | `3.809%` (`57.9 / 1,519.9`) | **`9.71%`** vs. `61.48%` |
| **`reg29` · `0%`** | `2.0` | `8.20` | `5.0` | **`0.000%`** (`0.0 / 817.0`) | `0.859%` (`9.2 / 1,065.7`) | `0.182%` (`2.0 / 1,101.0`) | **`0.00%`** vs. `52.44%` |
| **`reg29` · `1%`** | `1.85` | `8.50` | `5.20` | **`0.064%`** (`0.5 / 775.9`) | `1.844%` (`19.3 / 1,045.3`) | `1.233%` (`13.3 / 1,078.7`) | **`6.25%`** vs. `68.89%` |
| **`reg29` · `2%`** | `1.90` | `9.44` | `6.20` | **`0.176%`** (`1.3 / 738.0`) | `2.849%` (`29.2 / 1,024.8`) | `2.040%` (`21.6 / 1,056.4`) | **`14.05%`** vs. `75.06%` |

On **`deep31`**, replacing the enrichment-selected constituent SNP with strictly frequency-matched single SNPs reverses the apparent yield trade-off: multi-marker deep cores achieve **both `1.78×` higher parent-of-origin yield (`40.0` vs. `22.45` at `0%` error) and `5.7×–7.9×` lower `T_0` parent-negative inconsistency (`0.334%` vs. `1.910%` at `0%`; `0.488%` vs. `3.834%` at `2%` error)**, while keeping parent dropout share at `7.59%–9.71%` versus `47.08%–61.48%` for single SNPs. On sparser **`reg29`** extensions, requiring `>= 2` minor calls cuts absolute yield (`2.0` vs. `8.20` single-SNP calls) yet suppresses `T_0` inconsistency by more than an order of magnitude (`0.000%–0.176%` vs. `0.859%–2.849%`) and cuts parent dropout from `52.44%–75.06%` down to `0.00%–14.05%`.

Finally, **external `IBD` hard-imputation rescues zero new parent-of-origin trio labels** under Study 92's calling thresholds:
- On `deep31`, across `203` missingness-blocked `(trio, locus)` pairs carrying at least one minor call (beside `40` baseline resolved calls), filling missing core sites unanimously from outside `IBD`-spanning relatives yields **`0` new PO labels**, while introducing `4` `T_0` parent-negative calls and `1` both-parents-positive conflict.
- On `reg29`, across `358` missingness-blocked pairs (beside `2` baseline resolved calls), external `IBD` hard-filling yields **`0` new PO labels**, `0` `T_0` additions, and `0` conflicts.

Hard-imputing missing core sites from outside relatives therefore should not be used to force deterministic trio calls; close kin contribute probabilistic marker likelihoods (as in Modules C1 and C2a), not hard-called genotype substitutions.

---

## Separate read-only `5d425938` refit sensitivity slice

Running the exact family-structure enumeration read-only on the separate `5d425938...` refit (`+63` Rákóczifalva Study 37/66 windows, never merged into primary `5b5f6c49` scoring) leaves every multi-child and trio denominator identical (`159` multi-child parents, `35` M+F multi-child couples, `141` M+F trios) and increases multi-IBD focal individuals only modestly (`398 -> 411` overall; `252 -> 255` excluding the top-2 Carpathian components). Primary conclusions are therefore invariant to the `5d425938` refit.

---

## Synthesis and open limits

Modules C1 and C2 answer the open question left after [PERSISTENCE_SCALE.md](PERSISTENCE_SCALE.md): close kin do repair single-chromosome sparsity, yet only where the physical observation still contains unresolved uncertainty that a relative's inherited segment can inform.

- **Use exact Mendelian multi-child pooling (and co-parent conditioning when available) for parental block reconstruction.** Pooling children cuts Brier error on every independent family component (`34 / 34` outside the Carpathian Basin), both by filling coverage gaps (`-7.58%` to `-8.00%`) and by sharpening diploid uncertainty on shared sites (`-5.17%`), while unrelated cemetery neighbors degrade accuracy even below global frequencies.
- **Pair close-kin core repair with core width and flanking copy gating.** On wide, lower-LD regional extensions (`reg29`), `IBD`-spanning relatives paired with a `±1 cM` flanking opposite-copy gate reduce masked-marker Brier error by `-13.22%` (`ALL`) to `-16.56%` (`CAR`, $p = 0.001$). On moderate regional clusters (`s73_tier1`), copy-gated `kin1` reduces `CAR` Brier error by `-6.11%` ($p = 0.001$). On already tight `deep31` cores, `focal_em` captures nearly all recoverable squared-error signal on its own; external kin improve only tail log-loss, and hard genotype substitution fails to rescue missingness-blocked trios (`0` rescued PO calls).
- **Retain `deep31` multi-marker cores over single SNPs for ancient parent-of-origin tracing.** Under fair frequency-matched single-SNP controls, `deep31` wins simultaneously on coverage-adjusted yield (`1.78×`), false-positive control (`5.7×–7.9×` lower `T_0`), and resilience to parent dropout.

One practical limit remains: because pseudohaploid calls observe only one parental draw per site, ordered sibling copy-state splitting cannot beat exchangeable Mendelian Bayes on unphased single-site targets. Testing whether multi-child sibling copy states recover phased *two-copy* parental haplotypes—and evaluating phased diploid heterozygote calls on high-coverage ancient parents—requires diploid genotypes rather than single-draw pseudohaploid truth.

---

## Reproduction

Run the standalone standard-library verifier from the repository root:

```sh
python3 -B -W error audits/verify_kin_repair.py
```

To regenerate [kin_repair.json](kin_repair.json) on a Linux compute host using the pinned Discovery toolkit (`adaptive_kinship 0.6.0`, `genetic_kinship 0.2.7`, `genetic_network 0.10.0`), supply the pinned read-only input paths as explicit arguments:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
nice -n 15 python3 -B -W error -m audits.kin_repair \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --study73-tsv "$STUDY73_TSV" --core-triage-tsv "$CORE_TRIAGE_TSV" \
  --locus-inventory-tsv "$LOCUS_INV_TSV" \
  --refit-store "$REFIT_STORE" --refit-release-dir "$REFIT_RELEASE" \
  --chroms 1-22 --verify-serial-chroms 21,22 --workers 6 --n-boot 1000 \
  --out work/kin_repair.json
```
