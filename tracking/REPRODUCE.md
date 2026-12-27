# Reproducing the tracking experiments

The [evidence guide](../EVIDENCE.md) explains how to supply the archived scores from a local ZIP or the published Git snapshot. The replay command assembles a temporary copy, checks the original file digests and leaves the checkout untouched. For a source download or shallow clone, pass `--bundle PATH` to both replay and restore commands.

Run from the Genetic Pattern Atlas root. The archived results include all candidate scores and simulated truth lengths, network-level prediction losses, family window errors, anonymized retrieval ranks and grouped summaries. The external projects provide public inputs and read-only calculations. No script writes to their checkouts, panels, queues or registers.

## Source pins and offline checks

Use the [Discovery source](https://github.com/dgoldman0/genetic-network-discovery/tree/f52336dbb1191c93cae9d7acfa62d5f33b835cd1) and [historical registry](https://github.com/dgoldman0/genetic-networks/tree/7a71a8367dfecdfef36e384aff0ea6b48cf2db9b). Set DISCOVERY and NETWORKS to local Git checkouts of these projects and WORK to a fresh directory. Export the exact files below. The toolkit stays outside the atlas. Genetic Kinship supplies the per-step transmission probability, Genetic Network Discovery inventories loci and reads the pinned panel, and the experimental profile tools read packed observations and compute the directional marker contrast. This experiment invokes individual functions from those components. It does not run the full release workflow or a population-wide search.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$WORK/toolkit"
toolrev=f52336dbb1191c93cae9d7acfa62d5f33b835cd1
netrev=7a71a8367dfecdfef36e384aff0ea6b48cf2db9b
release=cdf547bc42e35c12c6c73db7c172854750ee4291c9e349a49b2ebdcac312e4c3
git -C "$DISCOVERY" archive "$toolrev" genetic_network genetic_kinship \
    tools/experimental/profile_inputs.py tools/experimental/profile_scores.py \
    tools/experimental/profile_snowball.py tools/experimental/prescreen_global.py \
    tools/experimental/backward-snowball-v1.json > "$WORK/toolkit.tar"
tar -xf "$WORK/toolkit.tar" -C "$WORK/toolkit"
git -C "$NETWORKS" show "$netrev:releases/$release/merged.jsonl" > "$WORK/merged.jsonl"
export PYTHONPATH="$WORK/toolkit/tools/experimental:$WORK/toolkit"
python3 -B -W error -m unittest discover -s tracking -v
python3 -B -W error verify.py --replay tracking --release "$WORK/merged.jsonl"
```

The [audit](audit.py) checks the archive hashes and bindings. It independently reconstructs the seven cutoffs with tied scores kept together, counts full and partial calls from each record and regenerates the tables. It checks each family window against the previous calibration and recomputes the historical inventory. Omitting the optional release argument skips only the graph inventory rerun. The audit requires Python and NumPy but no genotype arrays.

## Full regeneration

Use the [previous calibration inputs and preparation](../calibration/REPRODUCE.md) at atlas revision `293879ff5261142447999216ef7d821d62a20274`. Set PANEL to the directory containing its [215 arrays](../calibration/evidence/panel/arrays.tsv), and BUNDLE to the original `target_32panel_dated` directory with the [three Study 63 inputs](../calibration/inputs.tsv). The pilot, panels and transmission code are reused unchanged. The production environment was Linux, Python 3.11.18 and NumPy 2.4.6. Use the pinned imports and thread limits above. The historical marker readers share the packed, read-only array across forked processes.

```sh
run_tracking() {
    script=$1
    shift
    nice -n 15 python3 -B -W error "tracking/$script.py" "$@"
}
python3 -B verify.py --restore "$WORK/expected"
run_tracking simulate "$PANEL" "$WORK/train" --workers 8
diff -qr "$WORK/expected/tracking/evidence/train" "$WORK/train"
run_tracking simulate "$PANEL" "$WORK/test" --workers 8 --train "$WORK/train"
run_tracking summarize "$WORK/train" "$WORK/test" "$WORK/outputs"
run_tracking families "$PANEL" "$WORK/train" "$WORK/family"
run_tracking registry "$WORK/merged.jsonl" "$WORK/registry.tsv"
run_tracking retrieval "$BUNDLE" "$WORK/merged.jsonl" "$WORK/retrieval" --workers 8
run_tracking locality "$BUNDLE" "$WORK/merged.jsonl" "$WORK/locality" --workers 8
run_tracking blind "$BUNDLE" "$WORK/merged.jsonl" "$WORK/blind" --workers 8
run_tracking diagnostics "$WORK/test" "$WORK/train" "$WORK/budgets.tsv"
for name in test outputs family retrieval locality blind registry.tsv budgets.tsv
do
    diff -qr "$WORK/expected/tracking/evidence/$name" "$WORK/$name"
done
```

Training binds the [primary design and code](evidence/train/freeze.tsv) to the arrays, training archive index, metrics and cutoffs. Both the test and the family comparison require this record. The historical marker protocols have separate bindings for [known locations](evidence/retrieval/binding.tsv), [site restrictions](evidence/locality/binding.tsv) and [blind scans](evidence/blind/binding.tsv). Each followed inspection of the preceding results. The [scan](blind.py) checked the vectorized contrast against the pinned score for each first eligible tile in every cohort and chromosome batch, including self-comparisons before exclusion. All 4,514,344 comparisons agreed within absolute and relative tolerances of 1e−10. The [budget comparison](diagnostics.py) also followed primary testing. It selects the 1,000, 2,000 or 3,000 highest scores across each test condition with fractional credit for ties. Its error bounds use the primary bootstrap draws at the frozen cutoff, independently of those review budgets.

| Computation | First run | Replay |
|---|---:|---:|
| Training networks and cutoffs | 7.159 s | 8.363 s |
| Test networks and controls | 19.920 s | 24.720 s |
| Paired analysis | 1.062 s | 1.075 s |
| Family predictions | 2.160 s | 2.188 s |
| Historical partner retrieval | 9.576 s | 9.886 s |
| Site restrictions | 7.461 s | 8.216 s |
| Blind chromosome scans | 10.486 s | 11.365 s |

Parallel stages used eight workers and then six. These stages took 57.82 and 65.81 seconds of elapsed machine time in total. The repeat reproduced every retained file from those stages byte for byte. These figures exclude prior data preparation, transfers, development, graph inventory, diagnostic summaries and offline checks.

## Interpretation of the archives

Each simulated row holds the three counts of 1 cM blocks on which that candidate carried the transmitted copy, followed by three scores per method. A dot denotes no eligible score or undefined precision. For the 20-person ordinary list use rows marked `ordinary` or `both`. To substitute the three near matches, use `both` or `stress`. Within an 8 cM window each method estimates A and B for each group. The first group member supplies the two possible copies and the second identifies which is A probabilistically. The joint assignments retain competition between groups. The independent method reruns the same paths for each group separately and excludes other groups from the allele update.

The [training](evidence/train/archives.tsv) and [test](evidence/test/archives.tsv) indexes name one compressed file per simulated network. Prediction losses in `metrics.tsv` are sums within a network. The decision uses the mean of network means. The accuracy columns pool marker observations. The [historical searches](evidence/retrieval/retrieval.tsv) count both directions, including unscorable cases. Shuffled credits average 32 within-degree reassignments. Site-restricted results retain the original allele frequencies and query positions. Labels identify a cohort or an anonymous question and do not expose genotypes.
