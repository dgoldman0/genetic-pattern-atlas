# Genetic Pattern Atlas

Genetic Pattern Atlas asks which allele patterns recur together in sparse ancient DNA and how well those patterns predict withheld observations.

**[Explore 28 empirical pattern biographies](audits/pattern_lives.html)** or read the [study report](audits/PATTERN_LIVES.md). In 25 patterns, at least one pair of constituents passed the adjusted association test in two or more periods. The biographies show when the same families also had evidence for both members, which sites contributed and how the interpretation changes with ancestry adjustment.

In a [test of regional mini-Ys](audits/MINI_Y.md), two members of a three-chromosome pattern did not reliably identify the third. Complete triples recurred more often than expected when matched chromosome exchanges could change each person’s total number of mini-Ys. [Keeping those totals fixed](audits/MINI_Y_FORMATION.md) accounted for the observed recurrence. The earlier comparison across periods and sites also fell within its control range.

The [genome-wide mini-Y survey](audits/MINI_Y_SURVEY.md) found **46 new local allele patterns across 34 intervals** without requiring a geographic concentration. Each pattern predicted every constituent allele in turn in separate ancient families. All 46 included a marker that the original 3% frequency limit had excluded. Phased modern chromosomes supported 21 of the patterns. [Ancient diploid genotypes and family transmissions](audits/MINI_Y_DIPLOID.md) place ten of the 46 on individual chromosome copies. The independent sample lacks later carriers to test branch continuity. The [supplement](GUIDE.md#query-the-mini-y-survey) records the evidence for each pattern alongside the original catalog.

**[Explore the shapes inside and between patterns](audits/topology.html).** Across five periods, the worldwide sample showed 12 of 14 connected forms on four chromosomes. In one pattern a loop filled in as another appeared, leaving the count unchanged. The [topology study](audits/TOPOLOGY.md) found only five comparisons on entirely different chromosomes when the two samples used separate marker halves. Whether forms recur preferentially as their members change remains open.

Extending that analysis with an exact 8-state latent binary model, the [weighted hypergraph audit](audits/HYPERGRAPH.md) ([design](audits/HYPERGRAPH_DESIGN.md)) separates linked `cis` blocks from unlinked `trans` constellations. Across `865` linked `4`-window `cis` blocks (`3,460` triples), pairwise LD captures virtually all reproducible multi-window prediction (`+2,429` / `+4,310` nats vs. `−169` / `−97` nats for 3-way hyperedges), while parity-matched trajectories track gradual recombination decay. Along the continuously sampled `16`-country `WestEurasia` Holocene transect (`35` patterns, `16,244` triples) and `11`-panel `Global` comparator (`324` patterns, `62,183` triples), multi-chromosome centralization drops specifically in `0–999 CE` (`−0.151` `Tier 2`, `−0.157` `Tier 3`, `p_hperm = 0.05`), and 3-way excess beyond pairwise coupling and `PC10` flags unmodeled discrete sub-populations (Avar-period Austria/Hungary cemeteries and intra-continental `americas` sub-structure, with `16/83` and `528/799` surviving `PC20 + panel/country` escalation).

The [cumulative history query](HISTORY.md#query-the-cumulative-biographies) retrieves each biography alongside earlier interpretations. You can also follow a pair of constituents through all five periods. In [two ancient cases](audits/INTERNAL_PATTERNS.md), the smaller worldwide group helped predict its own members but lost accuracy when predicting the rest of the larger group.

The [first backward search](audits/MODERN_BACKWARD.md) began with three groups discovered in modern genomes. Additional loci improved five of six measurable predictions in earlier samples. Matched alternatives did as well or better, and sparse observations left every step short of the required shuffled controls. The [group histories](HISTORY.md#find-the-new-groups-and-follow-a-candidate) let you follow all ten candidate expansions and the West Eurasian subgroup on chromosomes 8, 13 and 22. The [research plan](audits/PATTERN_QUESTIONS.md#what-a-backward-search-can-miss) describes how a forward search could reveal other combinations missing from modern samples.

Three linked pattern-dynamics audits test how internal organization, temporal direction, and constituent turnover operate across `cis` (linked single-chromosome) and `trans` (unlinked multi-chromosome) regimes. The [prospective modularity and partner-reuse audit](audits/MODULARITY_FATE.md) ([design](audits/MODULARITY_FATE_DESIGN.md)) shows that early `cis` LD modularity predicts late held-out coupling well beyond map distance and beats physical adjacency on `4`-window sub-blocks (`59.6%–65.5%` vs. `46.7%–47.3%`), whereas `trans` continuity tracks fixed-geography global demography while inverting under West Eurasian admixture dissolution, and detached fragments show no elevated new-partner formation above horizon permutations in either regime. The [symmetric forward-versus-backward retrodiction audit](audits/RETRODICTION.md) ([design](audits/RETRODICTION_DESIGN.md)) shows under matched sample sizes that surviving late `cis` LD retrodicts early coupling slightly better than forward forecasting and identifies older inner cores (`60.0%–61.4%` vs. `35.6%–36.4%` for physical gap), while late `trans` structure recovers stable global divisions (`ARI = 1.000` on `hpat_e7a7b55f1bc9` under fixed geography) yet collapses where admixture dissolved an early regional signature (`hpat_47457fdc7b69`). The [constituent-replacement and identity-horizon audit](audits/IDENTITY_HORIZON.md) ([design](audits/IDENTITY_HORIZON_DESIGN.md)) separates resilient peripheral dropout (`f_null = 72.5%`, with core loci carrying `+4.42` percentage points more adjusted identity at `50%` dropout) from distractor replacement (`f_null = 22%–33%`, including `33%` for `hpat_a23560e85d63`), and maps the turnover-versus-false-bridge frontier across `128` paired simulations.

Testing biological and social persistence directly across nested scales (`S0` chromosome copy through `S5` regional population) on the `13,152`-genome archive (`10,529` connected components, `623` held-out parent–child edges, `441` full-sibling pairs, `7,024` IBD segments), the [pattern persistence scale audit](audits/PERSISTENCE_SCALE.md) ([design](audits/PERSISTENCE_SCALE_DESIGN.md)) separates linked single-chromosome regimes from unlinked multi-chromosome constellations. All three `cis` regimes (`47` mini-Y cores, `123` Study 73 Tier-1 clusters, `919` `local_combination`s) localize to `S0_copy` in raw and `LOCO PC1..PC10`-adjusted modes across all sensitivity slices, keeping `3.6×–6.0×` stronger adjusted cross-half coherence among relatives buried at different sites (`S3_cross_site`) than among unrelated cemetery neighbors (`S4`). Unlinked `trans` biographies show no nuclear or kin-network excess above `S4`, localizing either to `S5_population` or—where marriage boundaries sort ancestries across adjacent cemeteries (`hpat_45081b20fea5`, `hpat_685c92bd9ef3`)—to ancestry-driven `S4_community` that collapses under `PC10`. Across `159` held-out multi-child parents (`142` qualifying cases), pooling offspring lifts `>= 2`-constituent recovery (`61/142` vs. `29.8/142` single-child) and beats unrelated same-site groups (`p = 0.001`), yet aligns with passive Mendelian gene-dropping (`Null 3a`/`Null 3b`) and matched uncorrelated chromosome sets; `3+`-generation reassembly stays underpowered (`9.7%` max synthetic power across `5` components), and a read-only Study 37/Study 66 Rákóczifalva sensitivity check reproduces `508` original plus `63` date-corrected pairs (`62` in Atlas, `0` merging distinct frozen components).

**Deferred research question.** Revisit [continuous pattern differentiation](audits/PATTERN_QUESTIONS.md#deferred-research-decision--continuous-pattern-differentiation) when an empirical biography reaches a limit because the present methods cannot distinguish one variable pattern from two diverging patterns.

A short stretch of DNA can occur inside several longer haplotypes. People who share the middle may differ on either flank. The atlas searches for combinations directly by asking how often both flanks occur among people who match the middle. Each qualifying combination becomes a pattern in its own right, with links to its parts and the observations behind it. The search can start anywhere with enough observations, including stretches where no pair of relatives has been identified.

The [descriptive catalog](audits/POPULATION.md) covers all 22 autosomes. It records 13,801 short templates, 7,578 pairs of low-frequency alleles, 935 local combinations and 14,766 fitted components of longer shared segments. A person can contribute observations from both parental copies. Recurrence alone leaves phase, transmission and geographic origin open. The [recognition audit](audits/RECOGNITION.md) tests probabilistic two-copy recognition against matched rare-marker controls on 1,853 held-out families, and the [haplotype biographies audit](audits/BIOGRAPHIES.md) (first of [six pattern-centered tracks](audits/PATTERN_QUESTIONS.md)) tracks multi-scale lifespans, ancestry-controlled temporal trajectories, recombination decay, and core fragmentation across all 13,152 dated individuals. Extending that work across chromosomes, the [multi-chromosome evolution benchmark](audits/EVOLUTION_BENCHMARK.md) maps identifiability and abstention limits across seven competing histories, the [empirical evolution audit](audits/EVOLUTION.md) ([design](audits/EVOLUTION_DESIGN.md)) applies the frozen tracker across all 13,152 genomes with competing-history ledgers and fine-deme sensitivity checks, the [hierarchical self-nesting audit](audits/HIERARCHICAL.md) ([design](audits/HIERARCHICAL_DESIGN.md)) recursively decomposes multi-chromosome constellations, promotes shared cores, and tests whether enclosing patterns outlast or precede their own internal cross-chromosome and `cis` relationships, and the [autosomal branch longevity audit](audits/AUTOSOMAL_BRANCHES.md) ([design](audits/AUTOSOMAL_BRANCHES_DESIGN.md)) tests across local (`<= 0.9 cM`), longer linked (`<= 2.5 cM`), and widened cross-chromosome (`2–22` chromosomes) scales whether two distinguishable branches sharing a common core predict withheld alleles across a millennium. Completing Track 3, the [cis-hitchhiking, sweeps, and divergent-haplotype audit](audits/SWEEPS.md) ([design](audits/SWEEPS_DESIGN.md)) controls for local `1240K` transversion density and recombination rate across all `3,131` rare clusters, `919` unmasked `local_combination`s, and `73` `K = 2` bridged clusters: canonical Tier A sweeps and archaic haplotypes enrich well above matched controls while `30` strictly uninspected Tier B selection loci stay at background, multi-locus trajectories match or trail supervised multi-SNP baselines and show no class-wide excess `ΔJ_AB` retention, while disjoint cross-block cis-hitchhiking (`159/286` rare clusters, `410/919` combinations) and monotonic diploid homozygote phase-pinning (`590/757` posterior-weighted, `82/134` strict `P >= 0.80`, `46` loci spanning `>= 2,000` years) replicate genome-wide alongside `23/73` regionally exclusive `K = 2` loci.

The [pattern history graph](HISTORY.md) links catalog entries to dated observations across studies. It records which components a pattern shares with others and keeps competing explanations of descent separate. In the [comparison of associations across time](audits/CONCORDANCE.md), only short local windows met the transfer criterion. Physical order predicted their later groupings more often than the pairing learned in earlier families.

[Simulations of population replacement](audits/CONCORDANCE_STRESS.md) show why a weak pairing result can leave the pattern's history open. The test often missed a moderate association even with known ancestry. Following overlapping groups through successive periods could recover continuity after all the original parts changed. [Comparing two groups together](audits/OVERLAP.md) also recovered some splits and mergers that the first search missed. A much less common group was difficult to recognize, and one pattern with variable membership could resemble two.

The [22-autosome benchmark](audits/AUTOSOMES.md) contains 2,152 long cores and 3,389 short windows. On 230 evaluated cores, combining the two scales lowered mean masked allele error by about 2.9% against a single consensus and 0.1% against the strongest individual donor. The blend beat that donor on 109 cores. These results concern prediction within previously screened regions. Coverage varies by locus, and the benchmark supplies no independent confirmation of transmission.

Use the [current catalog](OPERATIONS.md#local-pattern-catalog) for numerical queries. Cite the SHA-256 digest of its manifest to identify the exact build. In older archives, identical rounded sequences at different loci could retrieve the wrong markers. The [input audit](audits/POPULATION_INPUTS.md) explains the correction and its precision.

## Package architecture

The repository separates queries, numerical builds and the historical validation record.

- **Core** (`pattern_atlas`). The `AtlasStore` class and the seven read-only commands verify and query the records with the Python 3.10+ standard library.
- **Compute extra** (`genetic-pattern-atlas[compute]`). The three Discovery packages read public inputs, fit local mixtures and estimate ancestry controls. The atlas fits short templates and longer segments, searches for local combinations, records evidence and evaluates predictions.
- **Historical validation.** [Sixteen studies](STUDIES.md) document the development and tests of these methods. Each retains its own input pins and decisions.

## Installation

Install the zero-dependency core for verifying and querying built stores:

```sh
pip install .
```

For numerical builds, set `TOOLKIT` to the [pinned Discovery source tree](OPERATIONS.md#numerical-environment) and install all three packages with the compute extra.

```sh
python3 -m pip install "$TOOLKIT" "$TOOLKIT/genetic_kinship" "$TOOLKIT/adaptive_kinship" '.[compute]'
```

Supply the verified public release and packed genotype panel as read-only inputs. See [GUIDE.md](GUIDE.md) and [SCOPE.md](SCOPE.md).

## Quickstart

Verify a built `schema: 1` store directory (SHA-256 digests, row counts, split isolation, and reference integrity) without NumPy:

```sh
pattern-atlas verify path/to/store
pattern-atlas verify path/to/store --json
```

Find combinations of three or more templates in the full catalog and check one against its observations. The [guide](GUIDE.md#query-local-patterns-and-their-evidence) explains how to include nonmatches and missing data.

```sh
STORE=work/archives/atlas-catalog/store
pattern-atlas find "$STORE" --builder local_combination --min-parts 3
pattern-atlas inspect "$STORE" --vertex vtx_a1e3c82564d74155
pattern-atlas observations "$STORE" --vertex vtx_a1e3c82564d74155 --role catalog
```

Search for longer shared segments by locus and builder.

```sh
pattern-atlas find path/to/store --chrom 20 --start-cm 10 --end-cm 30 --builder ibd_clade
```

Inspect one vertex alongside its competing copies and incident same-scale or cross-scale edges:

```sh
pattern-atlas inspect path/to/store --vertex vtx_...
```

List supported long-segment incidences for a biological individual (`master_id`):

```sh
pattern-atlas person path/to/store --person-id M...
```

## Build a store

For the full local graph, follow the [population and verification procedure](OPERATIONS.md#local-pattern-catalog). The example below builds just the short templates and longer segments on three chromosomes.

With `.[compute]` installed, set `REGISTRY` to the Genetic Networks checkout and `COLLECTION` to the [pinned collection digest](OPERATIONS.md#reproduce-the-autosomal-benchmark). The registry maintains a separate genotype bundle for numerical work.

```sh
set -eu
RELEASE="$REGISTRY/releases/$COLLECTION"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE")
python3 -m pattern_atlas.builders.run_build \
  --release-dir "$RELEASE" \
  --panel-dir "$PANEL" \
  --expected-collection "$COLLECTION" \
  --chroms 20-22 \
  --out-dir work/build_chr20_22
```

Reserve `--include-evaluation` for a prespecified evaluation or an exact replay. See [GUIDE.md](GUIDE.md) for partition rules and interpretation.

## Repository layout

```text
pattern_atlas/
  format.py          Canonical schema: 1 dataclasses and deterministic IDs (stdlib)
  store.py           AtlasStore validation, anti-leakage checks, deterministic I/O (stdlib)
  projections.py     Indexed observations for local patterns and their components (stdlib)
  cli.py             Read-only queries and verification (stdlib)
  adapters/          Single narrow read-only boundary to Discovery, Registry, and panels
  models/            Short templates, copy-aware recognition, multi-chromosome evolution, self-nesting hierarchies, persistence scale, and prediction
  builders/          Family partitions, multi-scale fitting and local pattern discovery
  research/          Verified catalog cohorts, chromosome indexes, observations and ancestry controls
audits/              Study designs, runners, evidence checks and results
studies/             16 digest-sealed historical validation studies (frozen)
tests/               Unit tests for pattern_atlas and archive verification
verify.py            Compact manifest verifier and published-study replay tool
```

## Documentation map

| Document | Purpose |
|---|---|
| [SCOPE.md](SCOPE.md) | Project boundaries across `genetic-network-discovery`, `genetic-networks`, and this repository |
| [DESIGN.md](DESIGN.md) | Scientific questions, haplotype ambiguities, and multi-scale graph architecture |
| [FORMAT.md](FORMAT.md) | Canonical `schema: 1` store specification, record definitions, and invariants |
| [GUIDE.md](GUIDE.md) | Workflow guide for querying stores, interpreting outputs, and running builds |
| [OPERATIONS.md](OPERATIONS.md) | Release layout, compute discipline, archive storage, and study replay procedures |
| [CONTRIBUTING.md](CONTRIBUTING.md) | Architecture rules, pre-1.0 schema discipline, and verification checklist |
| [STUDIES.md](STUDIES.md) | Thematic index of the 16 historical validation studies under `studies/` |

## Verification

From the repository root, run the standard-library manifest verifier and the unit tests. Install the compute extra for the numerical tests.

```sh
python3 -B verify.py
python3 -B -W error -m unittest discover -s tests
```

See [OPERATIONS.md](OPERATIONS.md) for full numerical replay of archived study bundles.
