# Reproducing the chromosome 21 comparison

The [evidence guide](../EVIDENCE.md) explains how to supply the archived scores from a local ZIP or the published Git snapshot. The replay command assembles a temporary copy, checks the original file digests and leaves the checkout untouched. For a source download or shallow clone, pass `--bundle PATH` to both replay and restore commands.

## Check the archive

Run from the atlas root with Python 3 and NumPy. The audit needs no genomes or network connection.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --replay sparse_anchors
```

The audit checks the [frozen design and code identities](evidence/fit/freeze.tsv), the [test binding](evidence/test/binding.tsv), 19,200 calibration and 57,600 test rows and the nested observation counts. It recomputes 40 coverage-specific cutoffs with a separate counting procedure, checks the two decisions from sets of trial indices, verifies the prevalence calculations and rebuilds all eight tables. A row represents one search at one coverage. The population, group size and repetition identify a base search. The four rows for that search share truth, people and reserved blocks. The first and second columns after anchor_pct count observed genotypes in the starting pair. The score, outcome and loss fields follow the [pilot archive](../benchmark/REPRODUCE.md). A dot denotes an undefined or unavailable value.

## Regenerate the data and searches

The reader uses public GRCh38 chromosome 21 from the April 2022 high-coverage 1000 Genomes phased release (PRJEB55077), genetic positions from its CM field, its pedigree and the 20130502 Phase 3 population listing. Alleles 0 and 1 denote reference and alternative bases. The [manifest](evidence/panel/inputs.tsv) records original file sizes and SHA-256 values along with the generated arrays. The primary archive contains only aggregate marker information and simulated outcomes.

The chromosome digest agrees with the corrected public file recorded by the [phased-copy study](https://github.com/dgoldman0/adna-cross-site-kinship/blob/3754fe197d1a00fcc65b01011960b796b81ab18e/39_phased_copy/outputs/inputs.tsv). Its earlier failed download has the same byte count and a different digest. Only the verified gzip file matching the recorded digest was used. The atlas reads the three source files directly and builds its own arrays. The marker selection and simulation scripts come from the first atlas commit `8f2a1ecf425e9f52e2a2503f48b278dd4db5d2bb`. The [reader](panel.py) changes just the chromosome number and digest in a temporary copy of the pilot reader, then verifies its code hash before execution. The simulator, scoring functions and calibration rule run directly from the pilot directory.

Use Linux, Python 3.11.18, NumPy 2.4.6 and cyvcf2 0.35.1 for exact reproduction. Set WORK to a fresh output location and DISCOVERY to a checkout with the pinned [Genetic Network Discovery revision](https://github.com/dgoldman0/genetic-network-discovery/tree/f52336dbb1191c93cae9d7acfa62d5f33b835cd1). Set INPUTS to the read-only source folder or populate a new folder with the following commands.

```sh
set -eu
INPUTS="$WORK/inputs"
mkdir -p "$INPUTS"
base=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp
high="$base/data_collections/1000G_2504_high_coverage/working"
vcf=1kGP_high_coverage_Illumina.chr21.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
curl --fail --location -o "$INPUTS/chr21.vcf.gz" "$high/20220422_3202_phased_SNV_INDEL_SV/$vcf"
curl --fail --location -o "$INPUTS/pedigree.txt" "$high/1kGP.3202_samples.pedigree_info.txt"
curl --fail --location -o "$INPUTS/population.tsv" "$base/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
```

Run the synthetic tests and verify the panel and fitted cutoffs before opening the test populations. The two Discovery scripts supply the original forced-allele comparator. Their SHA-256 values are checked at import.

```sh
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
export DISCOVERY_TOOLS="$WORK/tools"
mkdir -p "$DISCOVERY_TOOLS"
rev=f52336dbb1191c93cae9d7acfa62d5f33b835cd1
for file in scan_consensus.py prescreen_global.py
do
    git -C "$DISCOVERY" show "$rev:tools/experimental/$file" > "$DISCOVERY_TOOLS/$file"
done
python3 -B benchmark/test_benchmark.py -v
python3 -B sparse_anchors/test_sparse.py -v
python3 -B verify.py --restore "$WORK/expected"
gzip -t "$INPUTS/chr21.vcf.gz"
nice -n 10 python3 -B sparse_anchors/panel.py "$INPUTS" "$WORK/panel"
for file in inputs.tsv preparation.tsv windows.tsv
do
    cmp "sparse_anchors/evidence/panel/$file" "$WORK/panel/$file"
done
nice -n 10 python3 -B sparse_anchors/trials.py "$WORK/panel" "$DISCOVERY_TOOLS" "$WORK/fit" --workers 6
diff -qr "$WORK/expected/sparse_anchors/evidence/fit" "$WORK/fit"
nice -n 10 python3 -B sparse_anchors/trials.py "$WORK/panel" "$DISCOVERY_TOOLS" "$WORK/test" --workers 6 --calibration "$WORK/fit"
diff -qr "$WORK/expected/sparse_anchors/evidence/test" "$WORK/test"
nice -n 10 python3 -B sparse_anchors/analysis.py "$WORK" "$WORK/outputs"
diff -qr sparse_anchors/outputs "$WORK/outputs"
```

Preparation found 855,082 distinct complete single-base markers before population filtering, with the last map position at 74.5004 cM. The [window inventory](evidence/panel/windows.tsv) covers nine complete windows per population. The test panel retained 59–63 eligible donors per population after forming the reference. Across the test searches, observed starting genotype fractions were 10.009%, 20.011%, 29.999% and 65.005%.

| Step | Six-worker search | Three-worker replay |
|---|---:|---:|
| Panel preparation | 57.19 s | 56.93 s |
| Calibration | 8.00 s | 14.92 s |
| Test | 21.66 s | 40.91 s |
| Analysis | 2.46 s | 2.45 s |

Only the simulations used multiple workers. The rerun used a fresh output directory and regenerated the panel from the same three public files. All panel files, calibration files, test files and result tables matched byte for byte. Total compute elapsed time was 204.52 seconds, excluding transfers, development and offline checks. Reproduction of identical simulated trials checks execution. It adds no independent genetic evidence.
