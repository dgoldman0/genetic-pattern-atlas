# Cross-scale AtlasStore (schema v2) and *cis* integration on chromosomes 20–22

Generalizing the graph store (`cross_scale/store.py`, schema v2) to separate vertex fit provenance from downstream projection cohorts enabled **`2,260` leak-free cross-scale edges** connecting `190` multi-cM IBD founder cores (`ibd_clade_v2`) to `631` 0.5 cM population-scale haplotypes (`short_ld_v1`) learned on an independent non-IBD catalog, reproducing byte for byte across six-worker and three-worker runs. **Four of six pre-registered criteria passed.** Copy-resolved scoring (`ibd_v2_copy`) lifted same-network carrier AUC over single-consensus `ibd_v1` (`0.8367` vs. `0.8033`) and beat strict leave-one-block-out `max_pair` on held-out allele prediction (`+0.002036` Brier gain), while adding flanking `short_ld` haplotypes rescued 50%-masked sparse cores (`0.7913` $\to$ `0.8182` same-network AUC, winning `10/19` cores; `2` ties, `7` losses) and raised full-coverage cores (`0.8367` $\to$ `0.8444`). General-population core-to-flank Brier tests missed family-wise permutation significance (`min p_max = 0.110`), and zero two-copy cores carried enough held-out evaluation carriers of both copies on three chromosomes to test copy differentiation (`C1`).

## Summary of pre-registered decisions

The [study design](DESIGN.md) partitioned `11,215` eligible reviewed individuals into five globally disjoint roles (`1,821` non-IBD reference, `1,868` non-IBD short-LD catalog, `3,799` fit [`770` chr20–22 IBD], `1,877` discovery [`351` IBD], `1,798` evaluation [`325` IBD]; `52` extra catalog component peers excluded), keeping every nuclear-family unit (`parent_child`/`full_sibling`) atomic so zero evaluation individuals or close relatives entered any fit block. Out-of-chromosome ancestry PCs (`PC1..PC10`) used `11,911` thinned chromosomes 1–19 transversions; all `1,877` discovery and `1,798` evaluation individuals remained exchangeable inside PC-stratified permutations.

| Criterion | Status | Held-out chr20–22 evidence |
|---|---:|---|
| **Store v2 cross-scale integrity** | **Pass** | `1,147` blocks, `867` vertices, `302,611` incidences, `2,283` edges (`2,260` cross-scale: `960` `contains_scale`, `973` flanking short-LD, `327` `cross_scale_branch`), `860` profiles; identical manifest SHA-256 (`500383f6...`) across 6 and 3 workers |
| **A1 Copy-resolved carrier recovery** | **Pass** | `19` evaluated cores (`25` non-close held-out carriers); same-network AUC `0.8367` (`ibd_v2_copy`) vs. `0.8033` (`ibd_v1`), `0.7928` (`pc_tech`), `0.8817` (`max_pair`, `11/19` cores `v2 >= max_pair`); interior short-LD composite `0.8364` |
| **A2 Cross-scale interior alleles (LOO)** | **Pass** | Strict leave-one-1cM-block-out allele Brier: `0.092088` (`cross_scale`, frozen `alpha = 0.15`) vs. `0.097751` (`pc_tech`, gain `+0.005663`), `0.094060` (`ibd_v1`, `+0.001973`, `10/19` wins), `0.094053` (`max_pair_loo`, `+0.001965`, `12/19` wins), and `0.092017` (`ibd_v2_loo`, `-0.000072`, `9/19` wins) |
| **B1 Core $\to$ flanking short-LD** | Miss | `60` frozen links across `54` unique cores (vs. `5` evaluable single-scale IBD flanks); `25/60` beat `pc_tech`, mean Brier gain `+0.004730` vs. `pooled` and `-0.000046` vs. `pc_tech`; `0/60` cleared 199 PC-stratified permutations (`min p_max = 0.110`) |
| **B2 Flanking short-LD sparse core rescue** | **Pass** | Under 50%-masked core coverage across `19` cores, adding flanking `short_ld` raised same-network AUC from `0.7913` to `0.8182` (`+0.0269`, `10/19` wins, `2` ties, `7` losses); flanking short-LD alone (`0%` core markers) reached `0.6962` |
| **C1 Flanking short-LD copy differentiation** | Miss | `0` of `23` two-copy cores met the evaluation minimum (`>= 2` confident held-out carriers of each copy on chr20–22); `0` cores met the `C2` carrier floor (`>= 10` evaluation carriers with both flanks) |

## What each component contributed

### 1. Copy resolution—not interior short-LD blending—drove the allele flip over `max_pair`

In the [first pilot](../atlas/README.md), single-consensus `ibd_v1` trailed `max_pair` on held-out allele prediction by `-0.002098` Brier. Once `ibd_clade_v2` replaced the single consensus with an integrated unordered two-copy mixture (`copies/partition.py`) and evaluated all methods under strict leave-one-1cM-block-out donor/copy selection, the ordering reversed cleanly across `19` evaluated cores ([summary_a.tsv](evidence/summary_a.tsv)):

| Predictor (strict leave-one-1cM-block-out) | Mean allele Brier | Gain vs. `reference` | Gain vs. `pc_tech` | Gain vs. `max_pair_loo` |
|---|---:|---:|---:|---:|
| `reference` allele frequency | `0.099239` | `0.000000` | `-0.001488` | `-0.005186` |
| `pc_tech` (`chr1–19` `PC1..PC10` + technical) | `0.097751` | `+0.001488` | `0.000000` | `-0.003698` |
| `sld_core` (non-IBD 0.5 cM mosaic alone) | `0.096987` | `+0.002252` | `+0.000764` | `-0.002934` |
| `ibd_v1` (single consensus) | `0.094060` | `+0.005179` | `+0.003691` | `-0.000007` |
| `max_pair_loo` (best single fit donor) | `0.094053` | `+0.005186` | `+0.003698` | `0.000000` |
| `cross_scale` (`0.85 * ibd_v2_loo + 0.15 * sld_core`) | `0.092088` | `+0.007151` | `+0.005663` | `+0.001965` |
| `ibd_v2_loo` (copy-resolved two-copy mixture) | `0.092017` | `+0.007222` | `+0.005734` | `+0.002036` |

The non-IBD `short_ld_v1` mosaic (`sld_core`) predicted core alleles better than `chr1–19` ancestry PCs (`+0.000764`) without using any cluster-specific marker frequencies, and blending `15%` into `ibd_v2_loo` won `9/19` cores (`-0.000072` mean delta vs. `ibd_v2_loo` alone). On well-covered cores, multi-copy IBD resolution supplies nearly all of the interior allele gain over `max_pair_loo` (`+0.002036`) and `ibd_v1` (`+0.002043`), while same-network carrier AUC still leaves a gap between `ibd_v2_copy` (`0.8367`) and `max_pair` (`0.8817`).

### 2. Flanking `short_ld` haplotypes genuinely rescue sparse cores, while general-population Brier dilutes rare-core signal

Attaching 0.5 cM `short_ld_v1` haplotypes within 6 cM of each core expanded evaluable flanking coverage eleven-fold (`54` unique cores with B1 links vs. `5` evaluable single-scale IBD flanks; `183/190` cores received flanking short-LD edges). Because each 10 cM founder core is carried by only `1–4` of `1,798` evaluation individuals, scoring Brier loss across all `1,798` people diluted the carrier signal (`B1` mean gain `-0.000046` vs. `pc_tech`; top link `chr20:84–94 cM` $\to$ `chr20:97.0 cM` right flank gained `+0.000912`, `z = 1.92`, `p_max = 0.110`).

Evaluating on actual same-network carriers (`B2`) exposed the cross-scale gain directly ([summary_bc.tsv](evidence/summary_bc.tsv)):

| Same-network carrier recovery (`19` cores) | Mean AUC | Delta vs. `sparse_v2` / `full_v2` | Wins / Ties / Losses |
|---|---:|---:|---:|
| `flank_short_ld` alone (`0%` core markers) | `0.6962` | — | — |
| `pc_tech` (`chr1–19` `PC1..PC10`) | `0.7928` | — | — |
| `sparse_v2` (`50%`-masked core, no flanks) | `0.7913` | `0.0000` | — |
| `sparse_v2 + flank_short_ld` (cross-scale) | `0.8182` | `+0.0269` | `10 / 2 / 7` |
| `full_v2` (`100%` core, no flanks) | `0.8367` | `0.0000` | — |
| `full_v2 + flank_short_ld` (cross-scale) | `0.8444` | `+0.0076` | `6 / 5 / 8` |

Flanking short-LD haplotypes learned strictly on unrelated non-IBD genomes recovered more than half of the carrier discrimination lost to 50% core masking (for example, `chr20` core 70 rose from `0.5139` to `0.7242`, core 67 from `0.7937` to `0.9861`, and `chr22` core 156 from `0.8182` to `0.9921`), while also nudging 100%-covered cores upward (`+0.0076` AUC).

### 3. Three chromosomes remain too small for two-copy sub-branching (`C1`/`C2`) and cross-site clade tests

All `25` non-close held-out evaluation carriers across the `19` evaluated cores came from the same recorded site as at least one fit contributor (`0` cross-site carriers), and `0` of `23` two-copy cores had two or more confident held-out evaluation carriers of each copy (`C1 = 0`, `C2 = 0`). Testing whether flanking short-LD extensions separate competing sub-branches (`C1`), couple left-to-right across a shared core (`C2`), or route cross-chromosome IBD clades requires all 22 autosomes (`41,309` regional intervals vs. `3,098` on chr20–22).

[Study design](DESIGN.md) · [Reproduction and archive checks](REPRODUCE.md) · [Decisions table](evidence/decisions.tsv) · [Summary A](evidence/summary_a.tsv) · [Summary B/C](evidence/summary_bc.tsv)
