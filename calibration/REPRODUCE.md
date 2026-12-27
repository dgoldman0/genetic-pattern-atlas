# Reproducing the autosomal benchmark

The [evidence guide](../EVIDENCE.md) explains how to supply the archived scores from a local ZIP or the published Git snapshot. The replay command assembles a temporary copy, checks the original file digests and leaves the checkout untouched. For a source download or shallow clone, pass `--bundle PATH` to both replay and restore commands.

## Offline replay

Run from the Genetic Pattern Atlas root with Python and NumPy. The [audit](audit.py) checks all file hashes, the census of 184,464 calibration and 327,936 evaluation observations, family counts, hidden blocks and withheld loss fields. It independently counts nominations and paired recoveries, reconstructs 23,760 threshold records by summing tied scores in reverse order and evaluating the Wilson endpoints, and regenerates five search tables and two family summaries. The archived trials contain outcome classes, positions, scores and errors. No public genotype arrays are needed for this replay.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --replay calibration
```

## Public inputs

[The input manifest](inputs.tsv) gives the required names relative to INPUTS, file sizes and SHA-256 digests. The five source records below come from the public [ancient DNA studies at revision 5fd3765](https://github.com/dgoldman0/adna-cross-site-kinship/tree/5fd37651af0f31e6a72d08db3818f42a8eefda2a). The atlas uses the public files or their recorded derivatives read-only. The large arrays must be supplied or prepared from the source studies. They are outside the compact archive.

| Study record | Required material |
|---|---|
| [70, reference files](https://github.com/dgoldman0/adna-cross-site-kinship/blob/5fd37651af0f31e6a72d08db3818f42a8eefda2a/70_non_european_mesoscale/outputs/p2_references.tsv) | The 22 phased 1000 Genomes Phase 3 hapROH 1240K files under `ref/`. Read GRCh37 POS, MAP in Morgans, REF, ALT, sample IDs and phased GT. |
| [63, Karasuk-3 and historical masks](https://github.com/dgoldman0/adna-cross-site-kinship/blob/5fd37651af0f31e6a72d08db3818f42a8eefda2a/63_karasuk3_consensus_snowball/asparn_schletz/outputs/inputs.tsv) | The `diploid_karasuk3` and `target_32panel_dated` bundles. Each contains panel.npz, panel.tsv and markers.snp. The [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW) marker file defines the allele counted by dosages 0, 1, 2 in the first allele column. Value 3 is missing. The large target panel supplies only missingness. |
| [40, family inputs](https://github.com/dgoldman0/adna-cross-site-kinship/blob/5fd37651af0f31e6a72d08db3818f42a8eefda2a/40_boundary_phase/outputs/inputs.tsv) | 1000 Genomes high-coverage PRJEB55077 GRCh38 chromosome 20 and pedigree, Phase 3 population labels, and the two Västerhus quartet arrays prepared in [Study 38](https://github.com/dgoldman0/adna-cross-site-kinship/blob/5fd37651af0f31e6a72d08db3818f42a8eefda2a/38_shared_copy/prepare.py) from Study 13 imputed calls, retaining genotype posterior probability at least 0.99. |
| [38, chromosome 22](https://github.com/dgoldman0/adna-cross-site-kinship/blob/5fd37651af0f31e6a72d08db3818f42a8eefda2a/38_shared_copy/outputs/inputs.tsv) and [39, chromosome 21](https://github.com/dgoldman0/adna-cross-site-kinship/blob/5fd37651af0f31e6a72d08db3818f42a8eefda2a/39_phased_copy/outputs/inputs.tsv) | The remaining PRJEB55077 high-coverage chromosome files. Use the corrected chromosome 21 digest. |

The [panel reader](panels.py) checks the files and keeps the two genome builds separate. In the GRCh37 comparison, 695,363 unique markers survived alignment across all autosomes. Dosage of the first AADR allele was converted to dosage of the reference panel's alternate allele. For the historical masks a genotype contributes only the indication that it was observed. Each simulation population has a separate 40-person frequency reference. Karasuk-3 uses the 1,399 eligible Phase 3 donors collectively for a frequency prior. This prior can differ from the family's population. Västerhus uses its supplied frequencies.

For the GRCh38 family comparison use common single-base variants with file frequency 0.05–0.95, complete genotypes in the selected samples and unique positions. Take the first eligible variant per 0.005 cM bin. Use the first 40 eligible donors in the family's continental group for frequencies and the next 19 as comparison candidates. Family columns are father, mother, first child, second child, followed where available by the intermediate parent's spouse and grandchild. The [family table](evidence/panel/families.tsv) indexes families in sorted parental order. All family data use alternative-allele dosage and −1 internally for missing observations. The family predictor assumes 2% symmetric error. This is a modeling choice, with no additional error injected in the allele-prediction checks. The grandchild search separately simulates sparse observations and error.

## Regenerate and verify

Use [the recorded runtime](evidence/panel/runtime.tsv) with Python 3.11.18, NumPy 2.4.6, cyvcf2 0.35.1 and h5py 3.16.0. Set WORK to a fresh output directory, INPUTS to the assembled public files and DISCOVERY to a checkout containing the [pinned toolkit revision](https://github.com/dgoldman0/genetic-network-discovery/tree/f52336dbb1191c93cae9d7acfa62d5f33b835cd1). The two scripts are used only by the original consensus comparator. The [benchmark modules](../benchmark/) remain unchanged from the first two experiments.

```sh
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export DISCOVERY_TOOLS="$WORK/tools"
mkdir -p "$DISCOVERY_TOOLS"
rev=f52336dbb1191c93cae9d7acfa62d5f33b835cd1
for file in scan_consensus.py prescreen_global.py
do
    git -C "$DISCOVERY" show "$rev:tools/experimental/$file" > "$DISCOVERY_TOOLS/$file"
done
python3 -B calibration/test_calibration.py -v
run_atlas() {
    atlas_script=$1
    shift
    nice -n 15 python3 -B "calibration/$atlas_script.py" "$@"
}
python3 -B verify.py --restore "$WORK/expected"
run_atlas panels "$INPUTS" "$WORK/panel"
for file in calibration/evidence/panel/*.tsv
do
    cmp "$file" "$WORK/panel/$(basename "$file")"
done
run_atlas survey "$WORK/panel" "$DISCOVERY_TOOLS" "$WORK/fit_full" --workers 12
run_atlas cutoffs "$WORK/panel" "$WORK/fit_full"
diff -qr "$WORK/expected/calibration/evidence/fit_full" "$WORK/fit_full"
run_atlas survey "$WORK/panel" "$DISCOVERY_TOOLS" "$WORK/test" --workers 12 --fit "$WORK/fit_full"
run_atlas evaluate "$WORK/fit_full" "$WORK/test" "$WORK/outputs"
run_atlas transmission "$WORK/panel" "$WORK/fit_full" "$WORK/family"
run_atlas reliability "$WORK/panel" "$WORK/fit_full" "$WORK/test" "$WORK/family" "$WORK/diagnostics" --workers 4
for folder in test family diagnostics
do
    diff -qr "$WORK/expected/calibration/evidence/$folder" "$WORK/$folder"
done
diff -qr calibration/outputs "$WORK/outputs"
```

The [freeze record](evidence/fit_full/freeze.tsv) binds calibration to the design, empirical inputs, pilot scoring modules and analysis code. Each archive index hashes all 22 compressed files. The [test](evidence/test/binding.tsv) and [family records](evidence/family/binding.tsv) identify the same freeze. The [supplement](DIAGNOSTICS.md) followed primary scoring. Its two tables require the public data for full regeneration.

| Step | Initial run | Replay |
|---|---:|---:|
| Build all 215 arrays | 173.55 s | 172.68 s |
| Training searches | 41.90 s | 58.29 s |
| Thresholds and freeze | 2.34 s | 2.38 s |
| Evaluation searches | 77.71 s | 110.92 s |
| Simulation summaries | 3.86 s | 3.86 s |
| Family checks | 1.19 s | 1.19 s |
| Post-test diagnostics | 8.58 s | 10.41 s |

Searches ran with 12 workers and then nine. Diagnostics used four and then three. Every preparation array, threshold, archive and result table matched byte for byte. The first calibration attempt stopped after 23.49 seconds on the empty chromosome 15 interval from 1 to 9 cM. The revised driver records every such observation with no nomination and no prediction. The entire calibration was regenerated in a new directory. No partial scores entered the freeze. The times sum individual steps, some of which overlapped. They exclude preparation of the source studies, file transfers, development and offline verification.

## Reading the tables

The profile identifies the observation scheme. The edge challenge reuses empirical cutoffs. The primary totals pool the two larger groups and three sparse starting levels. A dot means unavailable. The [threshold table](evidence/fit_full/cutoffs.tsv) gives the chromosome held out, the score cutoff and raw calibration counts for each method. In [performance](outputs/performance.tsv), false50 and false05 give the fraction of nominations in error under the balanced and 5% target mixtures. The rare policy uses false05 for its qualification status. The other policies use false50. The [paired table](outputs/paired.tsv) counts changes in both directions. Only the two rows in [decision](outputs/decision.tsv) govern the primary comparisons.
