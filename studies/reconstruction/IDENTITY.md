# Identity evidence in family reconstruction

A pair of records from Radovesice illustrates why excluding a direct link is insufficient. Their published skeletal codes both include museum number `16312`, and the original network places the pair on hold. Each record has links to the same four other people. Following those links from any one of the four people would return two records whose independence remains unresolved.

The [project design](../DESIGN.md#when-do-two-observations-come-from-different-people) applies the same identity decision wherever those records occur. Genetic Pattern Atlas consumes the original network's decisions. The [family input check](independence.py) reads the pinned release and public assay roster. It does not classify specimens, revise source evidence or score genetic observations.

## Which source decisions apply?

| Source in the [regional release](https://github.com/dgoldman0/genetic-networks/tree/54269ddeeae25526fe0505a2d7bea7450c0b0098) | Use in reconstruction |
|---|---|
| `merged.jsonl` and `identities.tsv` | Verify the canonical person, master identifier, assay and panel memberships for the 295 people listed in multiple panels. Count a person once across repeated paths. |
| Panel-specific `duplicate_clusters.tsv` | Use only the 74 source representatives. The 81 dropped assay records supply no additional observations. Cluster numbers are local to each source. |
| Merged `pedigrees.jsonl` and `validation.jsonl` | Require agreement on the 39 held pairs. Withhold all 76 endpoints from automatic support, even when the other endpoint belongs to another cohort. |

The merged decisions govern use across panels. Local screening labels, specimen numbers and shared neighbors can motivate review. They cannot establish equivalence on their own. The check found five held pairs with common neighbors and eleven pair–neighbor combinations. Those paths remain available for inspection in the original network.

## What changes for the family pilot?

The [original selection](DESIGN.md) excluded held people from family roles. The 83 children belonged to 36 families. All 241 distinct people who served as children, parents or contributors passed the identity check. The original reference pools excluded connected relatives but could still include held profiles outside those groups.

Two such profiles entered the original Carpathian migration reference pool. In each case the other endpoint was outside that pool. This audit found no pair counted twice there. Excluding both profiles under the [new admission rule](evidence/independence.tsv) reduces that pool from 977 to 975 people. The other three pools remain at 685, 697 and 168 people. The original scores and decision remain as recorded. The effect of changing the reference frequencies on marker eligibility and prediction error is untested.

## Prepare the inputs for a subsequent fit

Use the [pilot reproduction guide](REPRODUCE.md) to set NETWORKS, WORK, R, PANEL, rev and release and to regenerate the original nomination plan in working storage. Export the identity crosswalk and duplicate ledgers from the same commit into that working copy of the release. The release inventory authenticates each input.

```sh
git -C "$NETWORKS" archive "$rev" "releases/$release/identities.tsv" \
    "releases/$release/context/*/duplicate_clusters.tsv" > "$WORK/identity.tar"
tar -xf "$WORK/identity.tar" -C "$WORK"
python3 -B reconstruction/independence.py "$R" "$WORK/selection/plan.json" "$PANEL/panel.tsv" \
    --out "$WORK/independent.json"
python3 -B -m unittest discover -s reconstruction
```

Omit `--out` for an audit alone. The screened plan retains the family choices and carries the enlarged reference exclusions, policy version and input digests. Keep it in working storage. Its SHA-256 is recorded in the [audit table](evidence/independence.tsv). For a new analysis, bind that plan to the verified roster with [panel.bind](panel.py). The frozen pilot replay accepts only its original plan. A change to the identities or reference pools needs a separately identified fit.
