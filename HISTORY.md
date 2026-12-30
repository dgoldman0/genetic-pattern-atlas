# Pattern histories

The history graph attaches dated evidence and proposed relationships to a specific Genetic Pattern Atlas catalog. A study can follow overlapping patterns across chromosomes, including several loci on one chromosome. Each analysis retains its own sampling scope and ancestry adjustment.

## Verification design

The question for this build is whether the graph preserves what the source studies can distinguish. The unit of comparison is one pattern in one analysis and time interval. These checks test representation and retrieval. They do not score ancient genomes again or estimate the accuracy of the original classifiers.

* **Composition.** Build synthetic patterns with repeated chromosomes, nested sets, overlapping sets and complete turnover of components. Reordering the same members must preserve their identifier. Changing a member must change it. Follow references back to the correct catalog vertices, including a non-leading template and a cluster spanning several marker pairs.
* **Time and ancestry.** Compare known diagrams for a split, fragmentation, joint fusion, two alternative single parents, convergence and reassembly. Only a joint contribution to one successor adds extra parents. A gap with insufficient observations must remain distinguishable from an observed absence. Two different analyses of the same pattern must stay separate.
* **Failure cases.** Reject missing references, duplicated or contradictory events, invalid probabilities, overlapping or backward generations, and mismatched source, graph or catalog digests. No comparison may silently discard a failing record.
* **Replay.** Compare the current hierarchy, evolution and branch reports with the imported observations, structural links, competing explanations and unresolved results. Require exact agreement on every imported row. Repeat the build in fresh directories and require byte-identical outputs. Check that reading the graph leaves the catalog unchanged and works without numerical packages.

Any discrepancy fails the check. A repeated report of the same pattern supplies no independent genetic confirmation.

## Two kinds of relationship

A pattern is a set of catalog constituents. Its identifier depends on the chromosome and state of each member, regardless of order. Each set can contain several loci from one chromosome and from different chromosomes. The sets form a hypergraph. A structural link records that one set strictly contains another. The same smaller set can occur in several larger ones.

A timeline gives one study's assessments of a definition. A dated node represents one assessment, including its start and exclusive end in astronomical years. A proposed history can link nodes with different definitions, even after every component changes. Each scenario gives one directed acyclic network of such proposals. The source studies measured associations. None established the descent of a particular copy.

| Record | What a query returns |
| --- | --- |
| Constituent | A catalog vertex, a local combination, a ranked short template or a fitted rare-cluster state. A short-template token names a window by its first vertex and selects the actual vertex by rank. The cluster's marker pairs identify the underlying vertices. Only a fit can establish which cluster states were observed. |
| Timeline | The analysis context, definition, source report and path to the original row, dates, strength of evidence and any reported alternatives. A study can distinguish variants by name. |
| Period | `strong` and `weak` identify active periods. `inactive` means the hierarchy did not mark the period active. `absent` and `unpowered` preserve separate source judgments. `tested` records a branch comparison. A null list of active members means the report gave no list. |
| Structural link | A subdivision, shared core or upward extension between two timelines in one analysis. Multiple derivations can support the same inclusion. |
| Event | A continuation, branch, fragmentation or joint fusion proposes descent. Recurrence, convergence and reassembly compare observations without placing them on an ancestral path. |
| Scenario | A separate set of events in one analysis. When a study supplies weights they apply to whole scenarios and sum to one. Class scores on individual patterns remain on the timelines. |

## Build and query

Use Python 3.10 or later and the [verified catalog](OPERATIONS.md#local-pattern-catalog). The builder needs only the standard library. It checks the catalog and the three report digests, then writes a fresh directory. A local archive may already contain the verified build. In that case start with the manifest comparison.

```sh
STORE=work/archives/atlas-catalog/store
GRAPH=work/archives/history/dba7db2d304fc990842299159bccbf3332fd66b031c75b37813227a7d0367a39
python3 -BS -m pattern_atlas.research.history --store "$STORE" --reports audits --out-dir "$GRAPH"
cmp "$GRAPH/manifest.json" audits/history_manifest.json
python3 -BS -m pattern_atlas.cli history "$STORE" "$GRAPH" --sources audits
```

Use `pattern-atlas history` in an installed environment. Every query checks the catalog, graph digest, references and chronology. Adding `--sources audits` verifies the report files. The [expected manifest](audits/history_manifest.json) identifies this exact graph. Its source catalog is recorded at `9b93941`, evolution at `51beb05`, hierarchy at `d5a35f9` and autosomal branches at `59906d4`.

```sh
# Start at a catalog vertex or at one constituent state.
pattern-atlas history "$STORE" "$GRAPH" --vertex vtx_5f8aa2edc1c5800a
pattern-atlas history "$STORE" "$GRAPH" --member sld:vtx_5f8aa2edc1c5800a:s1

# Inspect the six named diagnostics and the two study adjustments.
pattern-atlas history "$STORE" "$GRAPH" --pattern hpat_e8c28b2b2ba6

# Trace one proposed continuation, confined to its analysis.
pattern-atlas history "$STORE" "$GRAPH" --context evolution:Global_PoolM_TrackB \
  --node evolution:Global_PoolM_TrackB/hpat_3684f879b22c@0 --scenario strong_class_projection
```

In Python, `HistoryGraph.load(folder, Catalog.open(store), sources=reports)` reads a verified graph. Import the classes from `pattern_atlas.history`. Use `graph.define(members)` and `graph.add_timeline(...)` for new observations. Give each source file a digest in the graph's source mapping. Use `timeline.node(i)` to address a period. Save to a fresh directory with `graph.save(folder)`. This checks all scenarios together, including their weights and dates.

For example, suppose two earlier nodes `a` and `b` and a later node `c` belong to the same context. These alternative parent assignments would keep the identity of the parent open.

```python
from pattern_atlas.history import Event, Scenario

for parent, name in [(a, "first"), (b, "second")]:
    graph.add_scenario(Scenario(context, name, (
        Event("continuation", (parent,), (c,), evidence_record),
    )))
```

A joint origin would require a distinct hypothesis, `Event("fusion", (a, b), (c,), evidence_record)`. The scenario's reticulation number counts the extra parents of each descendant within that scenario. The alternatives above each give zero. A joint origin adds one. A scenario without any descent hypothesis has no estimate. These figures describe the proposed graph, including any limitations on the relationships the study could resolve.

## What the reports support

The import includes all 650 [hierarchy](audits/HIERARCHICAL.md) records, 28 named [evolution](audits/EVOLUTION.md) calls with complete component lists and two [branch](audits/AUTOSOMAL_BRANCHES.md) assessments of the same diagnostic set. Unnamed candidates without component identities stay in the original reports. Together the records describe 605 distinct sets of 1,012 constituents in 15 analysis contexts. They contain 3,396 dated assessments and 2,929 structural links between 2,920 pairs of records.

For instance, `hpat_45081b20fea5` belongs to 18 different enclosing patterns in one West Eurasian analysis. Its only active interval runs from year 0 through 999 and its history remains unresolved. The branch diagnostic `hpat_e8c28b2b2ba6` includes two loci on chromosome 2 among six named parts on five chromosomes. Its source group had 24 loci on 15 chromosomes. The graph preserves the distinction between the measured subset and that group.

The importer projects events only when the source classifies both existence and history as strong. It proposes continuity (H1) between adjacent active periods, or records reassembly (H4) and convergence (H5) across gaps as comparisons. All projected events come from analyses that retain population structure. A class suggesting a split or merger without named endpoints supplies no edge. No current report identifies joint parents. Consequently the number of fusions in the underlying histories remains unknown.

Run `python3 -BS -W error -m unittest discover -s tests -p test_history.py` to replay the report checks and synthetic examples. The portable test derives chromosome labels from the reports. A build using the real catalog additionally resolves all constituent tokens against the verified vertices.
