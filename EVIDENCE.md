# Verifying Genetic Pattern Atlas evidence

Choose a check according to the question you want to answer. Run the commands from the repository root.

| Check | What it establishes | Requirements |
|---|---|---|
| `python3 -B verify.py` | The compact records match their study digests, the archive indexes agree and selected counts reconcile. | Python 3.10 or later, standard library only |
| `python3 -B cross_scale/audit.py --archive work/archives/cross-scale-5e0650c` | The populated schema-v2 CrossScaleStore (`2,260` cross-scale edges), ledgers and pre-registered decisions reconcile. | Python, NumPy and the [cross-scale archive](cross_scale/REPRODUCE.md) |
| `python3 -B atlas/audit.py --archive work/archives/atlas-7ac894e` | The populated chr20–22 AtlasStore, digest-checked profiles, dual-builder ledgers and pre-registered decisions reconcile. | Python, NumPy and the [atlas pilot archive](atlas/REPRODUCE.md) |
| `python3 -B empirical/audit.py --archive work/archives/empirical-0a7d0f8` | The sealed historical predictions, four-cell rates, prediction errors, shuffled comparisons and graph summaries reconcile. | Python and the [historical pattern archives](empirical/REPRODUCE.md) |
| `python3 -B guidance/results.py work/archives/guidance-798ad41` | The effects of supplied clues, alternative groupings, agreement and two-step discovery reproduce from the paired searches. | Python, NumPy and the [starting point archive and viewer](guidance/REPRODUCE.md) |
| `python3 -B structures/results.py work/archives/structures-5c949d1` | Search cutoffs, joint discovery, single-flank comparisons and decisions reproduce from the hidden relationships and controls. | Python, NumPy and the [pattern discovery archive](structures/REPRODUCE.md) |
| `python3 -B multilocus/results.py work/archives/multilocus-4af2570` | Local calibration, competing family assignments, removal checks and decisions reproduce from the cross-chromosome searches. | Python, NumPy and the [multi-locus archive](multilocus/REPRODUCE.md) |
| `python3 -B copies/summary.py work/archives/copies-4301542` | Ranks, paired changes, outside nominations and decisions reproduce from the two-copy searches. | Python, NumPy and the [two-copy archive](copies/REPRODUCE.md) |
| `python3 -B extent/results.py work/archives/extent-c31c3eb` | Left and right extension calls, prediction errors, intervals and decisions reproduce from both trial tables. | Python, NumPy and the [neighboring-span archive](extent/REPRODUCE.md) |
| `python3 -B flanks/summarize.py work/archives/flanks-013bdee --replay` | The known pairings, historical predictions, uncertainty estimates and decisions reproduce from two trial tables. | Python, NumPy and the [flank study archive](flanks/REPRODUCE.md) |
| `python3 -B reconstruction/audit.py --archive work/archives/reconstruction-e579164` | The family eligibility counts, prediction errors, controls and decisions reproduce from the separate pilot archive. | Python, NumPy and the four compressed pilot tables |
| `python3 -B expansion/audit.py --archive work/archives/expansion-abe1376` | All six 45-panel rare-marker tables and decisions reproduce from the separate expansion archive. | Python, NumPy and the four compressed expansion tables |
| `python3 -B carriers/audit.py --archive work/archives/carriers-1228b9c` | All six multi-contributor carrier-search tables, controls and decisions reproduce from the separate carriers archive. | Python, NumPy and the three compressed carrier-search tables |
| `python3 -B verify.py --replay benchmark` | The original verifier can derive the cutoffs and result tables from individual trials. | Python, NumPy and the archived results |
| Full regeneration | The original public inputs produce the same trials, controls and summaries. | Public datasets and the runtime pinned by each study |

The compact check works in a source download with no Git metadata. It checks the recorded results without recalculating individual scores. To test archive handling, run `python3 -B -m unittest discover -s tests` on a machine with Git installed.

Each later study has a separate archive. For comparisons on the same people, follow the [original carrier selection](carriers/REPRODUCE.md), the [two-copy comparison](copies/REPRODUCE.md) and the [neighboring-span check](extent/REPRODUCE.md) in that order. The guides include an exact comparison of the original scores and an independent recount of the simulated calls and historical prediction errors. The [sibling and pairing study](flanks/REPRODUCE.md), [rare-marker expansion](expansion/REPRODUCE.md) and [parental reconstruction pilot](reconstruction/REPRODUCE.md) have their own selection rules and source versions.

For the published snapshot, choose `benchmark`, `sparse_anchors`, `calibration` or `tracking` to replay one study. The `all` option replays all four original studies. Tracking also needs the [pinned Discovery imports](tracking/REPRODUCE.md#source-pins-and-offline-checks). Use absolute paths in `PYTHONPATH` because each audit runs in temporary storage. For the network census, pass the pinned historical registry with `--release "$WORK/merged.jsonl"`.

## Getting the archived trials

The [published evidence snapshot](https://github.com/dgoldman0/genetic-pattern-atlas/commit/933d405171fe5ac0945f4e6b500593dd6803f2e1) contains the first four studies. A checkout with that commit in local history can replay them directly or export a portable ZIP. The verifier reads only the named records and checks each SHA-256 digest against the original study manifest.

```sh
python3 -B verify.py --export work/archives/atlas-evidence-933d405.zip
python3 -B verify.py --replay calibration
```

A shallow clone can obtain the snapshot with the following command if its `origin` points to the Genetic Pattern Atlas repository.

```sh
git fetch --depth=1 origin 933d405171fe5ac0945f4e6b500593dd6803f2e1
```

For a source download or offline computer, copy the ZIP from a checkout that has the snapshot. Supply its path explicitly to check it or run a study.

```sh
python3 -B verify.py --bundle "$ZIP"
python3 -B verify.py --bundle "$ZIP" --replay sparse_anchors
```

An explicit bundle takes precedence over the local cache. Otherwise the verifier uses `work/archives/atlas-evidence-933d405.zip` if present, then local history. Missing, unexpected, duplicate or mismatched records in a supplied ZIP stop the check. Export and restore require new destinations.

## What a replay reads

The ZIP contains 107 compressed tab-separated tables, about 74.6 MiB in total. They contain simulation scores and outcomes, prediction losses and historical ranking results. They include no genotype arrays. The chromosome 22, chromosome 21 and autosomal manifests also cover their original reproduction guides. The ZIP preserves those three documents so the original audits can check them unchanged. The live guides describe the current commands.

The verifier combines the archived records with the checked source files, manifests and summaries from this checkout. The study-specific scripts expect that assembled directory structure. To keep a copy for comparison with regenerated outputs, use the following command.

```sh
python3 -B verify.py --restore work/replay
```

The restored files follow the paths in each study's `checksums.sha256`. The study designs and decision tables remain the scientific record. The guides for [chromosome 22](benchmark/REPRODUCE.md), [chromosome 21](sparse_anchors/REPRODUCE.md), [autosomal calibration](calibration/REPRODUCE.md) and [tracking](tracking/REPRODUCE.md) specify the inputs and full regeneration commands.

## Keeping new studies reproducible

Keep the question, design, code, tests, input identifiers, file digests, decision tables and compact results in Git. Write generated trial tables and caches under an ignored `work/` directory or a separate data store. Keep a durable copy of each completed archive outside Git. Record its retrieval location, file names, sizes and SHA-256 digests with the study. Check the copy against the original and run the replay before retiring working files.

The Git snapshot above is a recovery source for these four studies. New archives should be distributed separately. For a small checkout without the published binary history, use a shallow clone of a revision that contains this guide.
