# Two-Copy Parental Phasing and Heterozygote Recovery on the Karasuk-3 Ancient Diploid Quartet

Evaluating close-kin parental reconstruction against true diploid genomes separates what multi-child pooling already achieves on its own from where sibling copy-state splitting actually breaks new ground. Pooling multiple children and conditioning on a recorded co-parent substantially sharpen full diploid genotype and heterozygote recovery from sparse pseudohaploid inputs, outperforming both the best-covered child and unrelated regional neighbors. Splitting siblings by which parental chromosome copy they inherited cannot improve unphased allele guesses, yet it unlocks ordered parental haplotype phasing across blocks where siblings received opposite parental chromosomes—a regime where exchangeable models are completely blind by symmetry. At the same time, noisy copy-state calls from sparse child sequences penalize blocks where siblings inherited the same parental copy, showing that reliable long-range copy-state inference is the binding bottleneck between current sparse-input accuracy and near-ceiling diploid phasing.

[Primary close-kin repair audit](KIN_REPAIR.md) · [Numerical ledger](diploid_kin_phasing.json) · [Runner](diploid_kin_phasing.py) · [Standalone verifier](verify_diploid_kin_phasing.py)

---

## Archive census, scope, and quartet quality control

[KIN_REPAIR.md](KIN_REPAIR.md) showed that across `159` held-out multi-child parents (`42` independent family components), ordered sibling copy-state splitting (`sib_copy`, `coparent_copy`) ties exchangeable Mendelian Bayes (`sib_exch`, `coparent_exch`) on unphased pseudohaploid parental draws because marginalizing over an unphased parent is invariant to swapping its two chromosome copies. Testing whether sibling copy states recover **true three-state diploid genotypes ($Z \in \{0, 1, 2\}$)** and **ordered two-copy parental phase $(g_A, g_B)$** requires a multi-child ancient family with diploid truth genotypes.

An archive-wide census of all `159` held-out multi-child parents in frozen release `5b5f6c49...` identifies exactly **`2 / 159` parents (`1` independent family component)** with true diploid `.DG` genotypes across parents and multiple children: the Bronze Age Siberian **Karasuk-3 nuclear quartet** (`I3950.DG` father + `I3388.DG` mother $\rightarrow$ `I3949.DG` and `I6714.DG` offspring). Because this family also carries independent sparse pseudohaploid 1240K capture (`.AG`) and shotgun pseudohaploid (`.SG`) rows in the pinned AADR v66.p1 `2M` matrix (`GRID = 8ded7425...`), it provides a direct cross-assay testbed—reconstructing each parent's `.DG` diploid genotype and `.DG`-phased haplotypes strictly from sparse `.AG` or `.SG` child and co-parent draws. **Scope boundary:** all empirical metrics below represent a worked single-family dossier (`n = 1` independent nuclear quartet across `22` autosomes), not a multi-component population generalization.

| Family member | `.DG` diploid TVs (`het %`) | `.AG` capture TVs (`het`) | `.SG` shotgun TVs (`het`) | `.DG` trio Mendelian error rate |
|---|---:|---:|---:|---:|
| `I3950` (parent) | `301,740` (`13.28%`) | `175,401` (`0`) | `303,597` (`0`) | — |
| `I3388` (parent) | `280,205` (`12.00%`) | `192,581` (`0`) | `293,588` (`0`) | — |
| `I3949` (child 1) | `300,229` (`13.16%`) | `176,775` (`0`) | `302,961` (`0`) | `1,217 / 278,591` (**`0.437%`**) |
| `I6714` (child 2) | `302,798` (`13.45%`) | `195,420` (`0`) | `304,137` (`0`) | `1,196 / 278,939` (**`0.429%`**) |

Reference allele frequencies (`p_ref`) were fitted strictly on frozen `reference` (`2,069` people), and two disjoint-component unrelated `siberia_far_east` comparators (`I1058`, `I20314`) were drawn deterministically from `fit + reference`. Across all `22` autosomes, `3,512` qualifying non-overlapping `2 cM` parent-blocks supply **`581,791` diploid parental transversion sites** (`73,708` true parental heterozygotes). Using exact `.DG` Mendelian transmission at sites where one parent is heterozygous and the co-parent is homozygous (`>= 5` informative sites per block), the `3,512` blocks partition into **`1,552` true opposite-copy blocks** (`276,046` sites, `36,338` hets; sibling transmitted-allele agreement $\le 10\%$), **`1,387` true same-copy blocks** (`236,151` sites, `31,249` hets; agreement $\ge 90\%$), and **`573` mixed or recombinant blocks** (`69,594` sites, `6,121` hets). All pins and invariants reconcile offline via `python3 -BS -W error audits/verify_diploid_kin_phasing.py` (`diploid_kin_phasing.json` `SHA-256` `d5e91a22...`).

---

## Diploid three-state genotype and heterozygote recovery

We evaluate eight models through the exact 4-state ordered parental likelihood (`ordered_two_copy_parent_posterior`, tested on synthetic planted-truth quartets in [test_kin_repair.py](../tests/test_kin_repair.py)): `ref` (Hardy–Weinberg prior), `unrel_k` (`2` unrelated Siberian comparators), `best_child`, `sib_exch`, `sib_copy` (inferred `2 cM` pseudohaploid copy state, `switch_prob = 0.05`), `coparent_exch`, `coparent_copy` (inferred copy state + co-parent draw), and `coparent_oracle_copy` (upper bound using ground-truth `.DG` block copy-sharing state, `switch_prob = 0.02`). Uncertainty is quantified with `2,000` paired `2 cM` block bootstraps.

### 1. Overall accuracy across all `3,512` `2 cM` blocks (`581,791` diploid sites, `73,708` true heterozygotes)

| Model | `capture_AG` 3-state Brier | `capture_AG` Het Brier | `capture_AG` 3-state log-loss | `capture_AG` Marginal Brier | `shotgun_SG` 3-state Brier | `shotgun_SG` Het Brier | `shotgun_SG` 3-state log-loss | `shotgun_SG` Marginal Brier |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `unrel_k` | `0.217487` | `0.090115` | `0.373697` | `0.072785` | `0.217487` | `0.090115` | `0.373697` | `0.072785` |
| `ref` | `0.205452` | `0.086258` | `0.352619` | `0.069706` | `0.205452` | `0.086258` | `0.352619` | `0.069706` |
| `best_child` | `0.195024` | `0.083349` | `0.334833` | `0.066699` | `0.187829` | `0.081555` | `0.322650` | `0.064453` |
| `sib_exch` | `0.187875` | `0.081004` | `0.323063` | `0.064877` | `0.175336` | `0.077450` | `0.302467` | `0.061271` |
| `sib_copy` | `0.188079` | `0.081118` | `0.323373` | `0.064893` | `0.175643` | `0.077605` | `0.302928` | `0.061306` |
| `coparent_exch` | `0.185695` | `0.080134` | `0.319866` | `0.064445` | `0.170727` | `0.075688` | `0.295466` | `0.060302` |
| `coparent_copy` | `0.186063` | `0.080358` | `0.320374` | `0.064461` | `0.171442` | `0.076145` | `0.296462` | `0.060313` |
| **`coparent_oracle_copy`** | **`0.184926`** | **`0.079680`** | **`0.318833`** | **`0.064401`** | **`0.169062`** | **`0.074739`** | **`0.293323`** | **`0.060180`** |

### 2. Paired block-bootstrap contrasts: true opposite-copy blocks vs. all blocks

| Paired comparison | Regime | All `3,512` blocks: 3-state Brier diff (`95% CI`; $p$) | All `3,512` blocks: Het Brier diff ($p$) | `1,552` true opp-copy blocks: 3-state Brier diff (`95% CI`; $p$) | `1,552` true opp-copy blocks: Het Brier diff ($p$) |
|---|---|---:|---:|---:|---:|
| `sib_exch` vs. `best_child` | `capture_AG` | **`-0.007082`** (`[-0.00747, -0.00671]`; `0.0005`) | **`-0.002339`** (`0.0005`) | **`-0.009418`** (`[-0.00996, -0.00886]`; `0.0005`) | **`-0.003522`** (`0.0005`) |
| `coparent_exch` vs. `sib_exch` | `capture_AG` | **`-0.002316`** (`[-0.00252, -0.00210]`; `0.0005`) | **`-0.000895`** (`0.0005`) | **`-0.003252`** (`[-0.00354, -0.00294]`; `0.0005`) | **`-0.001383`** (`0.0005`) |
| `sib_copy` vs. `sib_exch` | `capture_AG` | `+0.000246` (`[+0.00012, +0.00036]`; `1.0`) | `+0.000141` (`1.0`) | **`-0.000495`** (`[-0.00068, -0.00031]`; `0.0005`) | **`-0.000321`** (`0.0005`) |
| `coparent_copy` vs. `coparent_exch` | `capture_AG` | `+0.000422` (`[+0.00031, +0.00054]`; `1.0`) | `+0.000256` (`1.0`) | **`-0.000243`** (`[-0.00040, -0.00008]`; `0.001`) | **`-0.000135`** (`0.001`) |
| **`coparent_oracle_copy` vs. `coparent_exch`** | `capture_AG` | **`-0.000761`** (`[-0.00086, -0.00067]`; `0.0005`) | **`-0.000448`** (`0.0005`) | **`-0.001276`** (`[-0.00144, -0.00112]`; `0.0005`) | **`-0.000734`** (`0.0005`) |
| `sib_exch` vs. `best_child` | `shotgun_SG` | **`-0.012276`** (`[-0.01280, -0.01177]`; `0.0005`) | **`-0.004049`** (`0.0005`) | **`-0.016875`** (`[-0.01761, -0.01613]`; `0.0005`) | **`-0.006271`** (`0.0005`) |
| `coparent_exch` vs. `sib_exch` | `shotgun_SG` | **`-0.004624`** (`[-0.00496, -0.00429]`; `0.0005`) | **`-0.001750`** (`0.0005`) | **`-0.006950`** (`[-0.00740, -0.00648]`; `0.0005`) | **`-0.002925`** (`0.0005`) |
| `sib_copy` vs. `sib_exch` | `shotgun_SG` | `+0.000415` (`[+0.00020, +0.00062]`; `1.0`) | `+0.000224` (`1.0`) | **`-0.001512`** (`[-0.00182, -0.00118]`; `0.0005`) | **`-0.000934`** (`0.0005`) |
| `coparent_copy` vs. `coparent_exch` | `shotgun_SG` | `+0.000797` (`[+0.00060, +0.00099]`; `1.0`) | `+0.000504` (`1.0`) | **`-0.000974`** (`[-0.00124, -0.00068]`; `0.0005`) | **`-0.000508`** (`0.0005`) |
| **`coparent_oracle_copy` vs. `coparent_exch`** | `shotgun_SG` | **`-0.001618`** (`[-0.00178, -0.00147]`; `0.0005`) | **`-0.000922`** (`0.0005`) | **`-0.002887`** (`[-0.00312, -0.00265]`; `0.0005`) | **`-0.001579`** (`0.0005`) |

Three findings clarify the exact mechanism separating diploid truth from pseudohaploid truth:

1. **Multi-child pooling and co-parent conditioning produce the largest diploid gains.** On sparse `.AG` capture inputs, pooling two children (`sib_exch`) lowers 3-state diploid Brier from `0.195024` (`best_child`) to `0.187875` (`-3.67%`, $p = 0.0005$), and conditioning on the co-parent's `.AG` draw (`coparent_exch`) lowers it further to `0.185695` (`-4.78%` vs. `best_child`, `-1.16%` vs. `sib_exch`; het Brier `0.083349 -> 0.081004 -> 0.080134`). On higher-coverage `.SG` inputs, the same hierarchy widens (`0.187829 -> 0.175336 -> 0.170727`, `-9.11%` vs. `best_child`; het Brier `0.081555 -> 0.077450 -> 0.075688`), while unrelated Siberian comparators (`unrel_k`, `0.217487`) degrade diploid accuracy above the reference prior (`0.205452`).
2. **True copy-state splitting beats exchangeable Bayes on diploid genotypes across every block type.** Whereas expected marginal single-draw Brier stays virtually tied (`coparent_oracle_copy` `0.064401` vs. `coparent_exch` `0.064445` on `.AG`), true copy-state splitting (`coparent_oracle_copy`) reduces 3-state genotype and heterozygote Brier significantly across all `3,512` blocks (`-0.000761` on `.AG`, `-0.001618` on `.SG`, $p = 0.0005$). Crucially, it improves accuracy on **both** `true_opp_copy` blocks (`.SG` `0.163670` vs. `0.166555`, knowing discordant sibling calls expose a true heterozygote directly) **and** `true_same_copy` blocks (`.SG` `0.179538` vs. `0.180269`, avoiding over-counting two copies of the same parental chromosome as two independent draws).
3. **Copy-state classification noise from isolated `2 cM` pseudohaploid blocks explains why inferred `sib_copy` and `coparent_copy` split across regimes.** Against `.DG` truth on the `2,939` non-mixed blocks, the local single-block child–child classifier (`classify_sibling_copy_groups`) achieves **`1,986 / 2,939` (`67.6%`)** accuracy on `capture_AG` (`1,127 / 1,552` = `72.6%` recall on `true_opp_copy`; `859 / 1,387` = `61.9%` specificity on `true_same_copy`). On `shotgun_SG`, accuracy rises modestly to **`2,057 / 2,939` (`70.0%`)** (`1,249 / 1,552` = `80.5%` recall; `808 / 1,387` = `58.3%` specificity). On `true_opp_copy` blocks, both `sib_copy` and `coparent_copy` beat their exchangeable counterparts significantly in both `.AG` ($p \le 0.001$) and `.SG` ($p = 0.0005$). Across all `3,512` blocks, however, misclassifying `38.1%–41.7%` of `true_same_copy` blocks as `opp_copy` penalizes those blocks (`0.182614` vs. `0.180269` on `.SG`), leaving inferred `coparent_copy` slightly behind `coparent_exch` overall (`+0.000422` on `.AG`, `+0.000797` on `.SG`).

---

## Ordered two-copy parental haplotype phasing

Where copy-state splitting breaks symmetry qualitatively is **cis/trans phasing of heterozygous pairs inside opposite-copy blocks**. On each of the `1,552` `true_opp_copy` blocks, we score label-invariant pairwise concordance (`block_het_pair_phase_concordance`) between predicted ordered states $P(g_A = 1, g_B = 0 \mid \text{het})$ and the exact `.DG` Mendelian transmitted haplotype across confidence thresholds $|\phi - 0.5| \ge \tau$:

| Model | `capture_AG` `conf >= 0.05` (`pairs`) | `capture_AG` `conf >= 0.15` (`pairs`) | `capture_AG` `conf >= 0.25` (`pairs`) | `shotgun_SG` `conf >= 0.05` (`pairs`) | `shotgun_SG` `conf >= 0.15` (`pairs`) | `shotgun_SG` `conf >= 0.25` (`pairs`) |
|---|---|---|---|---|---|---|
| `sib_exch` | — (`0 / 0`) | — (`0 / 0`) | — (`0 / 0`) | — (`0 / 0`) | — (`0 / 0`) | — (`0 / 0`) |
| `coparent_exch` | — (`0 / 0`) | — (`0 / 0`) | — (`0 / 0`) | — (`0 / 0`) | — (`0 / 0`) | — (`0 / 0`) |
| **`sib_copy`** | **`69.66%`** (`39,148 / 56,200`) | **`71.11%`** (`37,279 / 52,423`) | **`83.57%`** (`18,018 / 21,560`) | **`80.71%`** (`57,360 / 71,072`) | **`86.06%`** (`52,672 / 61,201`) | **`89.06%`** (`50,508 / 56,714`) |
| **`coparent_copy`** | **`69.33%`** (`39,046 / 56,318`) | **`69.84%`** (`38,238 / 54,748`) | **`82.36%`** (`18,464 / 22,418`) | **`80.18%`** (`56,909 / 70,975`) | **`81.94%`** (`55,118 / 67,268`) | **`85.21%`** (`52,631 / 61,764`) |
| **`coparent_oracle_copy`** | **`77.03%`** (`34,885 / 45,286`) | **`77.04%`** (`34,882 / 45,281`) | **`95.36%`** (`17,105 / 17,938`) | **`98.08%`** (`48,372 / 49,318`) | **`98.08%`** (`48,332 / 49,278`) | **`98.08%`** (`48,271 / 49,217`) |

*(Unfiltered `conf > 0` scores across all `99,277` `.AG` and `198,245` `.SG` heterozygous pairs sit at `61.5%–63.9%` because sites where neither child or only one ambiguous read distinguishes the copies contribute near-random `0.5` draws.)*

Two structural properties emerge from this table:

1. **Exchangeable models have exact zero phasing power (`0 / 0`), while inferred copy-state models recover `82%–89%` high-confidence phase concordance directly from sparse pseudohaploid calls.** Because `sib_exch` and `coparent_exch` enforce $\phi = 0.50$ identically at every site, they cannot link alleles across heterozygous sites. Splitting children into inferred opposite-copy states (`sib_copy`, `coparent_copy`) immediately unlocks tens of thousands of phased heterozygote pairs on Karasuk-3—reaching **`83.6%` (`18,018 / 21,560`)** from sparse `175k–195k` `.AG` capture calls and **`89.1%` (`50,508 / 56,714`)** from `.SG` shotgun draws at `conf >= 0.25`.
2. **Co-parent conditioning trades a slight concordance dip for higher phased-pair yield, while accurate long-range IBD segmentation lifts concordance to `95%–98%`.** At `conf >= 0.25`, `coparent_copy` phases `+4.0%` more pairs on `.AG` (`22,418` vs. `21,560`) and `+8.9%` more pairs on `.SG` (`61,764` vs. `56,714`) than `sib_copy` because a homozygous co-parent draw can orient a single child's allele even when the second child is missing; conversely, `sib_copy` reaches slightly higher purity (`83.6%` vs. `82.4%` on `.AG`; `89.1%` vs. `85.2%` on `.SG`) because high confidence without a co-parent occurs mainly where both siblings directly disagree, implicitly filtering misclassified blocks. Replacing the isolated `2 cM` child–child classifier with exact block copy-sharing states (`coparent_oracle_copy`) removes misclassified same-copy contamination and lifts high-confidence phase concordance to **`95.4%`** on sparse `.AG` and **`98.1%`** on `.SG` (`48,271 / 49,217` pairs).

---

## Implications and practical boundaries

Together with [KIN_REPAIR.md](KIN_REPAIR.md), this worked Karasuk-3 quartet dossier defines clear operating rules for close-kin parental reconstruction:

- **For unphased parental genotype or heterozygote recovery from sparse single-draw siblings**, use `coparent_exch` (or `sib_exch` when no co-parent is available) unless long-range multi-megabase sibling IBD segmentation (`IBD0` / `IBD1` / `IBD2` transitions, rather than isolated `2 cM` windows) is first computed to suppress the `~30%` local block-classification error rate.
- **For ordered two-copy parental haplotype phasing**, copy-state splitting is indispensable: exchangeable pooling produces zero phased pairs, whereas sibling copy-state splitting already recovers `83.6%` (`.AG`) to `89.1%` (`.SG`) cis/trans concordance at `conf >= 0.25` and scales toward `95.4%–98.1%` as sibling copy-state segmentation improves.
- **Evidence boundary:** Because Karasuk-3 is the sole ancient diploid multi-child nuclear quartet inside frozen `5b5f6c49` `fit` (`2 / 159` parents), expanding diploid validation across multiple independent archaeological families will require additional high-coverage ancient multi-child pedigrees beyond the current release.

---

## Reproduction

Run the standalone standard-library verifier from the repository root:

```sh
python3 -BS -W error audits/verify_diploid_kin_phasing.py
```

To regenerate [diploid_kin_phasing.json](diploid_kin_phasing.json) on a Linux compute host using the pinned Discovery toolkit (`adaptive_kinship 0.6.0`, `genetic_kinship 0.2.7`, `genetic_network 0.10.0`), supply the pinned AADR v66.p1 `2M` matrix and frozen release paths:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
nice -n 15 python3 -B -W error -m audits.diploid_kin_phasing \
  --aadr-dir "$AADR_2M_DIR" --quartet-cache work/karasuk_quartet_aadr.npz \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --out work/diploid_kin_phasing.json
```
