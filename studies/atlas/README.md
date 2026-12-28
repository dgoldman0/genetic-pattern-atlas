# Shared atlas store and dual-builder pilot on chromosomes 20–22

One inference-agnostic graph store (`atlas/schema.py`, `atlas/store.py`) hosted both biologically distinct vertex builders on chromosomes 20, 21 and 22, passing every provenance and split-isolation check and reproducing byte for byte across six-worker and three-worker runs. **Two of six pre-registered criteria passed.** Shrinking multi-block haplotypes from 22 cM to 1.5 cM resolved the prior empirical support collapse (`115/154` compound branches supported vs. `0/8,878` in `empirical/`), and local multi-marker vertices beat out-of-chromosome ancestry PCs at within-window allele prediction (`99/167` short-LD windows; `13/19` IBD cores) and within-network carrier recovery (`0.8985` vs. `0.8156` AUC). Across chromosomes, however, **0 of 150** short-LD nominations survived adjustment for chromosomes 1–19 ancestry PCs (`PC1..PC10`) and `0` IBD core pairs reached the eight-carrier floor on three chromosomes.

## Summary of pre-registered decisions

The [pilot design](DESIGN.md) froze chromosomes 20, 21 and 22 *a priori* (243.8 cM, 16,156 transversions) and computed 10 continuous ancestry PCs strictly from thinned chromosomes 1–19 transversions (`11,975` markers in View 1; `11,920` in View 2) via observed-marker ridge projection. All 2,710 discovery and 2,680 evaluation individuals in View 1, and all 2,041 discovery and 2,066 evaluation individuals in View 2, remained exchangeable inside the PC-stratified permutation controls.

| Criterion | Status | Pilot evidence |
|---|---:|---|
| Store integrity and determinism | Pass | `870` blocks, `1,136` vertices, `1,433,510` incidences (`1,178,582` supported), `751` edges, `834` profiles; identical manifest SHA-256 across 6 and 3 workers |
| 1A IBD core recovery (global AUC and alleles) | Miss | `19` evaluated cores; global AUC `0.9033` (`pattern_hmm`) vs. `0.9512` (`pc_tech`) and `0.9436` (`max_pair`); allele Brier gain `+0.002514` over `pc_tech` (`13/19` cores) and `-0.002098` vs. `max_pair` (`6/19`) |
| 1C IBD cross-chromosome co-occurrence | Miss | `0` discovery pairs met the pre-registered `>= 8` carrier floor on chr20–22 (largest single core had `4` held-out discovery carriers) |
| 2A Short-LD local coherence (`> 80%` windows) | Miss | Mean masked-marker Brier gain `+0.008975` over `reference` and `+0.001463` over `pc_tech`; `99/167` windows (`59.3%`) beat `pc_tech` |
| 2B Short-LD 1.5 cM multi-block support | Pass | `115/154` (`74.7%`) 1.5 cM compound branches met the `>= 15` effective-carrier threshold on discovery |
| 2C Short-LD beyond-PCA cross-chromosome | Miss | `0/45` PC-adjusted pairs (`min p_max = 1.000`) and `0/60` compound-branch pairs (`min p_max = 0.805`) cleared `pc_tech` and 199 PC-stratified permutations |

## What the two builders established

### Builder 1 (`ibd_clade_v1`): multi-cM IBD cores and branches

From `4,309` fit individuals (`761` carrying chr20–22 regional intervals, separated from discovery and evaluation by atomic nuclear-family units), `ibd_clade_v1` reconstructed `208` multi-cM cores (`87` on chr20, `55` on chr21, `66` on chr22), identified `19` competing two-copy splits (`38` competing copy vertices linked by `competing_copy` edges), and emitted `178` variable-length flanking branches (`73` left, `105` right) with explicit boundary uncertainty intervals.

Nineteen cores carried held-out non-close evaluation members (`28` total held-out carriers, all `28` from the same recorded archaeological site as at least one fit contributor; `0` cross-site non-close carriers occurred on this three-chromosome slice). Comparing global controls against same-network controls isolates where haplotype cores add information beyond macro-ancestry:

| Metric on 19 evaluated IBD cores | `pc_tech` (chr1–19 PCs) | `max_pair` (best single donor) | `atlas_core` (`pattern_hmm` / posterior) |
|---|---:|---:|---:|
| Carrier AUC vs. all outside controls | `0.9512` | `0.9436` | `0.9033` |
| Carrier AUC vs. same-network controls | `0.8156` | `0.9300` | `0.8985` |
| Held-out allele Brier gain vs. `reference` | `+0.002017` | `+0.006629` | `+0.004531` |

Across all Eurasia, chr1–19 ancestry PCs already identify which regional cohort a clade belongs to (`0.9512` AUC). Within the same source network, chr1–19 PCs drop to `0.8156` while `atlas_core` rises to `0.8985` (`+8.3` percentage points) and `max_pair` reaches `0.9300`. On held-out allele prediction, `atlas_core` improved over `reference` (`+0.004531`) and over `pc_tech` (`+0.002514`, winning `13/19` cores), while trailing `max_pair` (`-0.002098`, winning `6/19`) because pooling up to 12 cluster contributors averages across heterogeneous copies unless split per copy. Only `6` variable-length flanking branches reached evaluation support (`2/6` beat `pc_tech`, mean Brier gain `-0.000005`), and `0` cross-chromosome IBD pairs met the eight-carrier floor on three chromosomes. Full tables live in [ibd_summary.tsv](evidence/ibd_summary.tsv) and the archived ledger.

### Builder 2 (`short_ld_v1`): 0.5 cM local haplotypes and 1.5 cM branches

Across `2,593` disjoint archaeological sites (one representative per connected component), `short_ld_v1` populated `167` non-overlapping 0.5 cM windows with `597` multi-marker local haplotypes learned on the `844`-person catalog split. Masking every fourth marker (`25%`) on the `2,680` evaluation profiles showed that local templates predict held-out alleles inside the window better than reference frequencies (`+0.008975` mean Brier gain) and better than chr1–19 ancestry PCs (`+0.001463` mean gain, winning `99/167` windows), confirming real local LD structure beyond global ancestry, though falling short of the `> 80%` window-consistency bar. Combining three consecutive 0.5 cM windows produced `115/154` supported 1.5 cM `compound_branch` vertices (`>= 15` discovery carriers).

Unrestricted cross-chromosome testing across `20–21`, `20–22` and `21–22` separated raw cross-site predictability from structure above genome-wide ancestry PCs:

| Track (`short_ld_v1`) | Tested | Beat `pooled` (raw) | Beat `pc_tech` | Pass 2C (`p_max <= 0.05`) | Mean raw gain vs. `pooled` | Mean `pc_tech` gain vs. `pooled` | Mean vertex gain over `pc_tech` | Min `p_max` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Raw (`Track R`) | `45` | `45/45` | `16/45` | `0` | `+0.008736` | `+0.033849` | `-0.000058` | `1.000` |
| PC-adjusted (`Track A`) | `45` | `4/45` | `0/45` | `0` | `-0.000285` | `+0.004141` | `-0.000586` | `1.000` |
| 1.5 cM branch (`Track B`) | `60` | `7/60` | `6/60` | `0` | `-0.000485` | `+0.004086` | `-0.000567` | `0.805` |

All `45/45` raw nominations predicted held-out sites better than pooled prevalence (`+0.008736`), reproducing the raw cross-site replication seen in `empirical/`. Yet chr1–19 ancestry PCs alone accounted for nearly four times as much variance on those exact pairs (`+0.033849`), leaving zero net gain when adding the short-LD vertex on top of `PC1..PC10` (`-0.000058`). Directly searching for residual cross-chromosome associations above `PC1..PC10` (`Track A`) or above `PC1..PC10 + core` (`Track B`) yielded `0/105` survivors under 199 PC-stratified permutations (`perm_max_p95 = 2.83` for Track A, `2.22` for Track B).

## Implications before scaling to 22 autosomes

1. **The inference-agnostic four-record store is ready.** Both vertex regimes populated one shared `AtlasStore`, enforced split and provenance isolation automatically, caught two duplicate-block/edge hazards before scoring, and reproduced byte for byte.
2. **Macro-ancestry accounts for unrelated cross-chromosome correlation on chr20–22.** Short-LD 0.5 cM haplotypes carry real *local* multi-marker LD beyond chr1–19 PCs and sustain 1.5 cM branches (`115/154`), but cross-chromosome co-occurrence among unrelated ancient sites did not improve on genome-wide ancestry PCs.
3. **Scaling `ibd_clade_v1` needs three concrete adjustments.** Because multi-cM IBD clades among non-close relatives are sparse (`max 4` discovery carriers per core on 3 chromosomes; `0` cross-site carriers on chr20–22), a full-autosome IBD atlas requires (a) all 22 autosomes and a lower cross-chromosome support floor (or clade-module pooling across loci), (b) within-network and continuous-PC controls rather than global-only AUC, and (c) copy-resolved scoring (`competing_copy` vertices) so heterogeneous clades do not underperform `max_pair`.

[Pilot design](DESIGN.md) · [Reproduction and archive checks](REPRODUCE.md) · [Decisions table](evidence/decisions.tsv) · [Short-LD tracks](evidence/sld_tracks.tsv)
