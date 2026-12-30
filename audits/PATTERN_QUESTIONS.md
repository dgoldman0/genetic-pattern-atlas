# Pattern-Centered Questions for the Autosomal Atlas

## Deferred research decision — continuous pattern differentiation

> This suggests that pattern differentiation itself might be worth studying as a continuous process. Our current framework imposes a discrete distinction that the observations cannot always resolve.

**Use the present methods for empirical pattern biographies first.** Revisit this question when a real biography reaches a limit because we cannot distinguish one pattern with variable membership from two diverging patterns. Record the pattern, the dates, which parts it shares, which parts vary, the competing histories and the conclusion that depends on choosing between them. A gap in sampling alone cannot establish differentiation.

The [overlap experiment](OVERLAP.md#testing-one-variable-pattern) shows why the question matters. A future study should use the recorded empirical cases, compare gradual and discrete explanations on withheld observations and establish how well the available data resolve intermediate states. This is a substantial follow-up to the empirical work. The current methods remain fixed.

The [first 28 empirical biographies](PATTERN_LIVES.md#which-apparent-splits-or-mergers-can-we-describe) give two cases to keep in view. One proposed core had no flagged families at either member. The other had none at one member, and the proposed split involved different groups from those assessed by the stricter check. Both cases leave more basic questions about joint observations unresolved. Keep the continuous study deferred.

## Research tracks

The [recognition audit](RECOGNITION.md) evaluated `atlas-catalog` on two-population regional classification and cold `4 Mb` heterozygous tract screening—questions where summing marginal allele-frequency shifts across all transversions (`CommonTV + AllRare`) is close to Bayes-optimal. Treating the stored patterns themselves (`3,131` connected rare clusters, `13,801` short-LD templates, `935` mesoscale combinations, and `14,766` copy-resolved IBD cores across `13,152` dated ancient individuals) as the primary objects of inquiry opens six questions that single-SNP marginal frequencies and pairwise `>= 12 cM` IBD screens cannot formulate alone.

Every question below operates read-only on the frozen working catalog (`atlas-catalog`, store manifest SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`) and requires explicit controls for ancient sampling density across eras and regions, assay/coverage variation, and genome-wide ancestry (`LOCO PC1..PC10`).

| # | Track | Primary atlas objects | Discriminating observable | Primary confounds to control | Status |
|---|---|---|---|---|---|
| 1 | **Haplotype biographies across time** | `3,131` rare clusters, `935` local combinations, `14,766` IBD cores + flanking `short_ld` | Birth era, temporal persistence, geographic diffusion, cross-scale fragmentation (`core -> combo -> cluster`), and extinction/turnover | Uneven era/region sampling, coverage drift by era, site clustering, and assay type | Complete ([BIOGRAPHIES.md](BIOGRAPHIES.md); multi-chromosome: [EVOLUTION_BENCHMARK.md](EVOLUTION_BENCHMARK.md), [EVOLUTION.md](EVOLUTION.md); hierarchical: [HIERARCHICAL.md](HIERARCHICAL.md); branch longevity: [AUTOSOMAL_BRANCHES.md](AUTOSOMAL_BRANCHES.md)) |
| 2 | **Unsupervised outlier-to-source discovery** | Connected `m >= 3` rare clusters and `local_combination` chains | Patterns with high copy-aware posterior in a target burial or site, near-zero local/temporal background, and localized presence elsewhere in the catalog | Damage/error false positives, single-site ascertainment, and reference-bias alleles | Queued |
| 3 | **Selection, sweeps, and conserved divergent polymorphisms** | High-degree rare cliques (`6–20` SNPs), `73` `K = 2` bridged rare clusters, `local_combination` chains, `cross_scale_branch` asymmetry | Rapid time-localized rise of intact long patterns (sweeps) or deep trans-continental non-recombining `K = 2` persistence across millennia (balancing selection / structural variants) | Demographic expansion mimicking sweeps, local recombination deserts, and SNP density | Queued |
| 4 | **Admixture clocks and branching topology** | Conditional triples (`A–X–C` vs. `B–X–D`), `local_combination` persistence, `1,142` multi-copy `ibd_clade` hubs | Rate of `cis` decay across `1–2.5 cM` by era/horizon and ancestry-stream separation across competing copies at the same hub | Background LD differences, coarse map resolution, and phase ambiguity | Queued |
| 5 | **Ancient-only haplotype diversity absent from modern reference panels** | `3,131` rare clusters and `3,660` `short_ld` windows evaluated alongside modern reference panels (`1000G`) | Recurring ancient multi-marker haplotypes absent or decoupled in living reference panels; masked-allele reconstruction without modern imputation bias | Panel overlap, strand polarity, and array-vs-capture ascertainment | Queued |
| 6 | **Autosomal pattern-coherence forensics** | Per-sample and per-locus leave-one-marker-out residuals from `pattern_atlas.models.recognition` | Excess within-cluster masked log-loss relative to coverage and incompatible multi-haplotype mixtures inside a single `0.5 cM` locus | True recent admixture, extreme low coverage, and untreated UDG damage | Queued |

## 1. Haplotype biographies across time

Single-SNP allele trajectories blend together chromosomes that recombined millennia apart. A coupled multi-marker rare cluster (`3–20` rare transversions within `< 0.9 cM`), a `1–2.5 cM` local combination, or a `6–12 cM` `ibd_clade` core with flanking `short_ld` links tracks a coherent chromosome segment. Computing copy-aware two-copy posteriors across all dated individuals in `atlas-catalog`—separating discovery (`catalog`) from strictly held-out validation (`fit` + `reference` family representatives)—allows direct tests of four biographical phenomena:

- **Temporal emergence and turnover:** Which rare clusters and `local_combination`s arise or expand sharply in specific archaeological horizons (Neolithic, Steppe/Bronze Age, Iron Age, Historical/Medieval) after controlling for regional sampling and genome-wide ancestry (`LOCO PC1..PC10`), and which earlier Paleolithic/Mesolithic or Neolithic haplotypes disappear?
- **Cross-scale fragmentation across time:** Do `ibd_clade` cores (`6–12 cM`) and `local_combination` chains (`1–2.5 cM`) concentrate in shorter temporal windows than their nested `< 0.5 cM` `short_ld` templates and `rare_pair` clusters, and can copy-aware scoring trace a specific haplotype from an intact long core down to shorter constituent remnants in earlier or later centuries?
- **Geographic spread and confinement:** How do geographic span and pairwise spatial distance among carriers evolve with haplotype length (`rare_pair` cluster vs. `local_combination` vs. `ibd_clade`) and with calendar age?
- **Held-out replication of temporal trajectories:** Every temporal trend, earliest-era boundary, and geographic range discovered on `catalog` must replicate on independent held-out `fit` + `reference` nuclear families rather than relying on in-sample catalog carriers.

### Follow-up on persistent autosomal branches

The completed [autosomal branch longevity audit](AUTOSOMAL_BRANCHES.md) ([design](AUTOSOMAL_BRANCHES_DESIGN.md)) tested across all `22` autosomes whether two variants sharing a core (`C+A` and `C+B`) predict withheld hidden alleles across `1,000` years or longer at local (`<= 0.9 cM`), longer linked (`<= 2.5 cM`), and widened cross-chromosome (`2–22` chromosomes) scales. Across `14` local/mesoscale tiers and `99,592` widened cross-chromosome evaluations, `0` splits meet the `1,000`-year criteria: genuinely rare (`< 3%` MAF) splits remain underpowered at current ancient sample density, while powered intermediate-MAF, `2.5 cM`, and cross-chromosome tests show persistent cores alongside outer-flank recombination and partner exchange, with one exploratory `500`-year local split (`iv_c10_g0_s0_b0055`) that loses bootstrap and dating support at `1,000` years. Tracks 3 and 4 retain their separate questions on selection and admixture.

### Which constituents remain associated across time?

The [pattern history graph](../HISTORY.md) records shared parts and proposed descent separately. The [concordance study](CONCORDANCE.md) tests how well an earlier grouping of four parts predicts their association in later families. It compares local, linked, distant and cross-chromosome scales and checks the named diagnostics of the branch candidate separately.

The [simulation stress test](CONCORDANCE_STRESS.md) separates three questions. Do the same parts stay paired, can we follow the group as members change, and can we identify its predecessors? With simulated replacement and ancient gaps, providing true ancestry left most moderate pairings unresolved. Strong overlapping groups could remain traceable through complete turnover. Joint ancestry at a fusion remained unreliable even when the initial pairing recurred.

In the [within-period investigation](OVERLAP.md), the original search recognized the shared pair at every simulated transition. It seldom verified all eight links to the other members. Testing the two groups together recovered many balanced splits and mergers. The follow-up reduced confusion with a single group whose members participated independently. When the two private pairs participated together less often, the single group could still mimic two groups. Distinguishing these alternatives remains an open problem for historical interpretation.

The [empirical census](PATTERN_LIVES.md) applies those methods to all 28 named multichromosome histories. The [interactive biographies](pattern_lives.html) show the members of each pattern, changes through five periods, sampling locations, associations and competing explanations. Repeated associations had joint family evidence in multiple passing periods for 44 of 45 pairs of local combinations or short templates and three of 512 pairs of rare clusters.

## 2. Unsupervised outlier-to-source discovery

Supervised regional screening requires naming a candidate donor and background population beforehand. Because every rare cluster and `local_combination` carries an empirical distribution across all 45 ancient panels and eras, the atlas supports reverse lookup without a pre-specified donor: given a burial or cemetery, identify carried multi-marker patterns whose copy-aware posterior is high in that burial yet near zero in its matched local/temporal neighborhood, then retrieve the ancient horizons where those exact patterns recur. Controls must separate genuine carried haplotypes (`>= 2` minor calls or strong cluster posterior across transversions) from single-marker sequencing errors and assay-specific artifacts.

## 3. Selection, sweeps, and conserved divergent polymorphisms

Excluding the masked `chr6` MHC and `chr8p23` inversion regions, the remaining autosomal pattern graph can screen for two opposite evolutionary regimes without pre-labeling populations:
- **Rapid sweeps / adaptive expansions:** Long `local_combination` chains or high-degree rare cliques whose copy-aware frequency jumps rapidly within a region across successive time bins beyond matched `LOCO PC1..PC10` demographic shifts, compared against known positive controls (e.g., `LCT`/`MCM6`, `SLC24A5`, `EDAR`, `FADS`).
- **Deeply conserved divergent polymorphisms / structural variants:** The `73` bridged `K = 2` rare clusters and deep multi-template `short_ld` windows where two distinct multi-marker haplotypes persist simultaneously across multiple continents and millennia without recombining (testing against known structural controls such as `chr17q21.31` and genome-wide neutral recombination-rate controls).

## 4. Admixture clocks and branching topology

The atlas explicitly represents branching loci—`local_combination` triples whose outer flanks associate only conditional on the middle template, `cross_scale_branch` edges separating competing flanking continuations, and `1,142` multi-copy `ibd_clade` hubs where `2–4` competing haplotypes share coordinates. Measuring how `cis` coupling across `1–2.5 cM` varies by era and admixture horizon, and testing whether competing copies at the same hub correspond to distinct ancestral source streams, uses the graph's branching topology directly rather than flattening loci into marginal frequencies.

## 5. Ancient-only haplotype diversity absent from modern reference panels

Imputation pipelines built on living reference panels pull sparse ancient DNA toward modern haplotypes and can miss haplotypes that went extinct after the Paleolithic, Mesolithic, or Bronze Age. Comparing `atlas-catalog`'s recurring ancient rare clusters and `short_ld` templates against public modern reference panels (`1000 Genomes`) quantifies how much recurring ancient haplotype structure survives intact versus breaks down or vanishes in living populations, and identifies where ancient-native two-copy prediction outperforms modern-panel imputation.

## 6. Autosomal pattern-coherence forensics

Because two-copy cluster recognition predicts held-out masked rare alleles at `AUC 0.81–0.86` across sparse ancient genomes, physical violations of local haplotype coherence carry diagnostic signal. Individuals or libraries with elevated coverage-adjusted masked log-loss across `3,131` rare clusters and `3,660` `short_ld` windows—or excess incompatible three-allele-pattern evidence within single `0.5 cM` loci—can be audited against recorded contamination, UDG status, and assay metadata as an autosomal, sex-independent QC check.
