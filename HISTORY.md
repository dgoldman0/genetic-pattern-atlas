# Pattern histories

The history graph attaches dated evidence and proposed relationships to a specific Genetic Pattern Atlas catalog. A study can follow overlapping patterns across chromosomes, including several loci on one chromosome. Each analysis retains its own sampling scope and ancestry adjustment.

## Query the cumulative biographies

The [current graph](audits/candidate_history_manifest.json) contains 725 timelines for 619 definitions. A pattern query brings together the evidence from successive studies. Alongside the [28 empirical biographies](audits/PATTERN_LIVES.md) and [three prediction comparisons](audits/INTERNAL_PATTERNS.md), the graph follows the West Eurasian subgroup, three groups found in modern genomes and ten candidate expansions. Each definition has a stable identity even when its history remains unresolved.

From the repository root, set `ARCHIVE` to the Atlas archive root. To restore a graph, copy its digest directory from `genetic-pattern-atlas/archives/history` in the compute archive. Use the earlier [three-study graph](#build-and-query) when a study pins that digest.

```sh
set -eu
ARCHIVE=work/archives
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
GRAPH="$ARCHIVE/history/d447b2b9338fa55b037248c49cf382784698de7a27bd3b0ac7bdef37413c3d1e"
cmp audits/candidate_history_manifest.json "$GRAPH/manifest.json"
python3 -BS -m pattern_atlas.cli history "$STORE" "$GRAPH" --sources audits \
  --pattern hpat_e7a7b55f1bc9 --pair 7 12
```

For the smaller group, use `--pattern hpat_a23560e85d63 --context prediction:Global` in place of the final line. The prediction timeline lists the exact predictor and target states and compares gains with control ranges. Its `full_definition_counts` refer to the enclosing sixteen-member pattern. For the other twelve members, query `hpat_e7a7b55f1bc9` in that same context. Use `hpat_685c92bd9ef3` and `prediction:WestEurasia` for the comparison with the early three.

Omit `--pair 7 12` to see the complete history of this sixteen-member pattern. Add `--context biographies:Global` to see only the later worldwide assessment. The other scope is `biographies:WestEurasia`. The pair shortcut applies to the 28 census definitions and to the West Eurasian subset with inherited pair evidence. A different definition can use different states on the same chromosomes. Both state identifiers accompany each pair result.

In this example, the earlier model included both members in the second and fifth periods. In the third period it included neither, yet six of 253 observable replication families had evidence for both. The adjusted association passed on separate marker blocks in that period. These observations describe a pair and its membership in a larger group, two distinct questions.

* `measured` counts families with observations at both loci. `both_flagged` counts those meeting both member criteria using all markers. `both_minor` counts families with two observed minor calls at each of two rare clusters. `sites` counts the sites contributing families with both flags.
* `adjusted_split` and `unadjusted_split` compare disjoint marker blocks across separate sets of families. `adjusted_full` allows both sets to use all markers. Each result is `passed`, `below` the threshold or `unsupported` for insufficient evidence. The last state leaves the association unresolved.
* The new timeline state `tested` records an assessment. Its `evolution_timeline` identifies the earlier fit. A present member flag, a correlation and a proposed historical relationship have different meanings. The later study adds no descent edges or class probabilities.
* The timeline source is the [verified study summary](audits/pattern_lives.json). Its digest identifies the external archive. The record gives the file and JSON pointer for this observation. The summary binds the family counts, the supplementary pair counts and the full network and control ledger. The graph retains the min, median and max across the 20 date draws and 16 shuffles. Use the [full recount](audits/PATTERN_LIVES.md#recount-without-genomes) for individual trials.

### Find the new groups and follow a candidate

The West Eurasian subgroup on chromosomes 8, 13 and 22 has its own identity, `hpat_4433e5183003`. In years 0–999, ten of 535 replication families had flags at two or more of these three states and two had all three. The 45 families with two or more flags anywhere in the sixteen-member pattern are a wider group. The subgroup record keeps these counts separate and gives the results after excluding the largest contributing site. Its pair queries identify the original census as their source. Reusing those observations adds no independent confirmation.

The [backward search](audits/MODERN_BACKWARD.md) has a separate context. List its 13 records, open a group or follow the link from a group to an expanded set. The `whole` and `part` fields give the two timeline keys. The pattern identifier comes after the slash.

```sh
query_history() {
  python3 -BS -m pattern_atlas.cli history "$STORE" "$GRAPH" --sources audits "$@"
}
query_history --pattern hpat_4433e5183003
query_history --pattern hpat_4433e5183003 --pair 8 22
query_history --context backward:Global
query_history --pattern hpat_94915a6e2496
query_history --pattern hpat_6930a4bea0b0
```

| Modern group | Pattern identifier | Anchor chromosomes | Target chromosomes | Complete carriers among 541 validation donors |
|---|---|---|---|---:|
| 1 | `hpat_58a36ad05852` | 1, 15 | 9, 14 | 170 |
| 2 | `hpat_b4a3fb28c0bb` | 2, 18 | 4, 11 | 116 |
| 3 | `hpat_94915a6e2496` | 7, 11 | 16, 19 | 115 |

The last query follows the addition of chromosome 18 and 21 states to group 3. The same six-member definition gained 0.038 in correlation in years 0–999 and lost 0.165 in years −3000 to −1001. Separate periods preserve both results. Across all groups, twelve transitions yielded ten distinct expanded sets. Each expansion links to its original four members by containment. The extra loci were nominated in later historical families. Whether all six states form an intact modern or historical pattern remains open.

* The modern carrier counts and within-population controls belong to the undated `modern` evidence. The modern groups all fell within their control ranges. The historical scores measure partial allele agreement on separate marker blocks. They cannot establish phase. The context preserves country and assay in the exchanges and leaves genome-wide ancestry unadjusted.
* The date on an expansion identifies the earlier replication families. Each comparison names the later nomination period, ordered additions, family support, gain and both sets of controls. A `tested` period has an observed statistic. An `unpowered` period lacks one. Compare `evaluable` with `attempts` before interpreting any control range. No expansion had all 99 shuffled controls. Neither a failed comparison nor an omitted period implies absence.
* To follow one exact modern state across definitions, copy its `state_` identifier from `members` and use `--member`. For example, `query_history --member state_0f4ca3e8096f51e4` finds the chromosome 11 state in group 3 and three expansions. Twenty of the 23 retained windows participated. The first placement produced no four-member group. The graph preserves its source. The study measured group correlations, so individual historical pair queries are unavailable for these groups.

### Rebuild the cumulative graph

Use the same `ARCHIVE` and `STORE` as above. The input archive is the one used for the empirical census. Rebuilding requires neither genotypes nor the presentation files.

```sh
set -eu
BIO="$ARCHIVE/pattern-lives/c741fd49bbc06e897d87bde45ece96a08e1e58ff03691c0e6dbf7ba759bd4a59"
OUT=$(mktemp -d "$PWD/work/history.XXXXXXXX")
for build in primary repeat
do
  python3 -BS -m pattern_atlas.research.history --store "$STORE" --reports audits \
    --biographies "$BIO" --predictions --candidates --out-dir "$OUT/$build"
  cmp "$OUT/$build/manifest.json" audits/candidate_history_manifest.json
done
diff -qr "$OUT/primary" "$OUT/repeat"
```

Omit `--candidates` for the [711-timeline graph](audits/prediction_history_manifest.json) with digest `7c063243dd75480ec958526776f3dfe8f7113fc9436a87d88bac333003ee96cb`. To reproduce the [708-timeline input](audits/biography_history_manifest.json) used by the prediction study, omit both `--predictions` and `--candidates`. Its graph digest is `f77344056d877460301d2c17b28b0122cee5df5254a5ff83a65c8658a02c0f6f`. Compare each build with its corresponding manifest.

The [candidate importer](pattern_atlas/research/candidates.py) checks the 711-timeline digest and three additional source files. Two independent builds matched. They preserved all 605 prior definitions, 711 timelines, 2,929 structural links and seven ancestry scenarios. The new records add 14 definitions, 32 assessments and 11 containment links. Run `python3 -BS -W error -m unittest discover -s tests -p test_candidate_history.py` for portable checks of identities, counts, control results, reused evidence and failed comparisons.

The importer first reproduces the original graph digest. It verifies all four files of the census archive and checks the pattern, period, original assessment, members and chromosome order before attaching each timeline. Two builds produced identical files. Comparison with the archive verified all 140 new periods, 12,480 pair counts by period, 37,440 association decisions and 960 overlap checks. All 680 earlier timelines, structural links and proposed scenarios were unchanged. The prediction study contributes 15 further period assessments in three timelines with the original pattern identifiers.

## Verification design

The question for this build is whether the graph preserves what the source studies can distinguish. The unit of comparison is one pattern in one analysis and time interval. These checks test representation and retrieval. They do not score ancient genomes again or estimate the accuracy of the original classifiers.

* **Composition.** Build synthetic patterns with repeated chromosomes, nested sets, overlapping sets and complete turnover of components. Reordering the same members must preserve their identifier. Changing a member must change it. Follow references back to the correct catalog vertices, including a non-leading template and a cluster spanning several marker pairs.
* **Time and ancestry.** Compare known diagrams for a split, fragmentation, joint fusion, two alternative single parents, convergence and reassembly. Only a joint contribution to one successor adds extra parents. A gap with insufficient observations must remain distinguishable from an observed absence. Two different analyses of the same pattern must stay separate.
* **Failure cases.** Reject missing references, duplicated or contradictory events, invalid probabilities, overlapping or backward generations, and mismatched source, graph or catalog digests. No comparison may silently discard a failing record.
* **Replay.** Compare the current hierarchy, evolution and branch reports with the imported observations, structural links, competing explanations and unresolved results. Require exact agreement on every imported row. Repeat the build in fresh directories and require byte-identical outputs. Check that reading the graph leaves the catalog unchanged and works without numerical packages.

Any discrepancy fails the check. A repeated report of the same pattern supplies no independent genetic confirmation.

## Two kinds of relationship

A pattern is a set of constituents. Its identifier depends on the chromosome and state of each member, regardless of order. Each set can contain several loci from one chromosome and from different chromosomes. The sets form a hypergraph. A structural link records that one set strictly contains another. The same smaller set can occur in several larger ones.

A timeline gives one study's assessments of a definition. A dated node represents one assessment, including its start and exclusive end in astronomical years. A proposed history can link nodes with different definitions, even after every component changes. Each scenario gives one directed acyclic network of such proposals. The source studies measured associations. None established the descent of a particular copy.

| Record | What a query returns |
| --- | --- |
| Constituent | A catalog vertex, a local combination, a ranked short template or a fitted rare-cluster state. A short-template token names a window by its first vertex and selects the actual vertex by rank. The cluster's marker pairs identify the underlying vertices. Only a fit can establish which cluster states were observed. |
| Marker state | An exact sequence on a reference build, chromosome and ordered physical positions. The graph keeps its assay grid digest, column indices, allele coding and source row in the optional `marker_states` field. Rank and sample frequencies do not define identity. A coordinate overlap with a fitted catalog state cannot establish equality. |
| Timeline | The analysis context, definition, source report and path to the original row, dates, strength of evidence and any reported alternatives. A study can distinguish variants by name. |
| Period | `strong` and `weak` identify active periods. `inactive` means the hierarchy did not mark the period active. `absent` and `unpowered` preserve separate source judgments. `tested` records a branch comparison. A null list of active members means the report gave no list. |
| Structural link | A subdivision, shared core or upward extension between two timelines in one analysis. Multiple derivations can support the same inclusion. |
| Event | A continuation, branch, fragmentation or joint fusion proposes descent. Recurrence, convergence and reassembly compare observations without placing them on an ancestral path. |
| Scenario | A separate set of events in one analysis. When a study supplies weights they apply to whole scenarios and sum to one. Class scores on individual patterns remain on the timelines. |

## Build and query

Use Python 3.10 or later and the [original catalog](OPERATIONS.md#original-catalog-and-linked-studies). The builder needs only the standard library. It checks the catalog and the three report digests, then writes a fresh directory. A local archive may already contain the verified build. In that case start with the manifest comparison.

```sh
STORE=work/archives/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store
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
