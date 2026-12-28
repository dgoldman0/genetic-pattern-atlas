# Reproducing the first carrier search

The [evidence guide](../EVIDENCE.md) explains how to supply the archived scores from a local ZIP or the published Git snapshot. The replay command assembles a temporary copy, checks the original file digests and leaves the checkout untouched. For a source download or shallow clone, pass `--bundle PATH` to both replay and restore commands.

## Check the archived experiment

Run from the workspace root with Python and NumPy. These checks need no genotype files. The verifier checks the frozen code and source identities, all 14,400 trial keys, calibration cutoffs and test operating curves. It reproduces the seven result tables, including the paired intervals, in a temporary directory. The two compressed tables contain search scores, simulated outcome classes, marker counts and prediction losses. They contain no sample genotypes or sequences.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --replay benchmark
```

The additional numerical tests need the two committed Discovery scripts shown below. They check likelihoods against explicit enumeration, assignment uncertainty, exclusions, missing observations, cutoff ties and the effects of permuting candidates or changing reserved markers. Set DISCOVERY to a checkout containing the specified revision, and WORK to a fresh output directory on a compute host. No checkout changes are required.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p "$WORK/tools" "$WORK/inputs"
rev=f52336dbb1191c93cae9d7acfa62d5f33b835cd1
for file in scan_consensus.py prescreen_global.py
do
    git -C "$DISCOVERY" show "$rev:tools/experimental/$file" > "$WORK/tools/$file"
done
export DISCOVERY_TOOLS="$WORK/tools"
python3 -B benchmark/test_benchmark.py -v
```

[Genetic Network Discovery](https://github.com/dgoldman0/genetic-network-discovery/tree/f52336dbb1191c93cae9d7acfa62d5f33b835cd1) supplies the actual forced-allele and split-screen calculations. The importer checks the two file hashes before use. The benchmark implements the other search comparators locally. It makes no changes to the toolkit. The scanner's two blocks alternate from the first retained physical position in the window. The isolated nomination test omits the later flanking and continuity checks.

## Rebuild from public files

The source is the [1000 Genomes high-coverage collection](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/), accession PRJEB55077, with the 20130502 Phase 3 population labels. The [manifest](evidence/panel/inputs.tsv) identifies the three original files and six derived arrays. Supply local read-only copies under the given names by setting INPUTS to their directory. For a fresh download the source locations are as follows.

```sh
base=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp
high="$base/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV"
INPUTS="$WORK/inputs"
curl --fail --location -o "$INPUTS/chr22.vcf.gz" "$high/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
curl --fail --location -o "$INPUTS/pedigree.txt" "$high/1kGP.3202_samples.pedigree_info.txt"
curl --fail --location -o "$INPUTS/population.tsv" "$base/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
```

Use the [recorded environment](evidence/panel/preparation.tsv) for exact replay on Linux with Python 3.11.18, NumPy 2.4.6 and cyvcf2 0.35.1. Preparation checks all original hashes. The search reads only the required population arrays for each split. Every invocation creates its own output directory. Run calibration to completion and inspect the seal before running the test.

```sh
python3 -B verify.py --restore "$WORK/expected"
nice -n 15 python3 -B benchmark/prepare.py "$INPUTS" "$WORK/panel"
nice -n 15 python3 -B benchmark/search.py "$WORK/panel" "$WORK/tools" "$WORK/fit" --workers 6
diff -qr "$WORK/expected/benchmark/evidence/fit" "$WORK/fit"
nice -n 15 python3 -B benchmark/search.py "$WORK/panel" "$WORK/tools" "$WORK/test" --workers 6 --calibration "$WORK/fit"
diff -qr "$WORK/expected/benchmark/evidence/test" "$WORK/test"
python3 -B benchmark/report.py "$WORK" "$WORK/outputs"
diff -qr benchmark/outputs "$WORK/outputs"
```

The first successful preparation took 70.41 seconds and peaked at about 3.7 GiB of resident memory. Calibration took 3.20 seconds and testing took 6.09 seconds with six single-threaded workers. A second run from the same public source files used three workers. Preparation took 62.10 seconds, calibration 5.42 seconds and testing 10.97 seconds. All panel, calibration and test files matched byte for byte. These measurements exclude data transfer, code development and offline reporting. The [input check](PREFLIGHT.md) records a separate startup failure before scoring.

## Interpretation and record layout

- [Window counts](evidence/panel/windows.tsv) give local marker and donor counts by population. Windows are numbered from zero at the start of chromosome 22 on the supplied genetic map. Condition 0 draws a single allele at 55% of sparse markers with 1% error. Condition 1 uses 25% and 2%. The two starting people have diploid calls at 65% of markers in both cases. Alleles use reference 0 and alternative 1 on GRCh38. Missing calls use −1 internally.
- The calibration table (`fit/searches.tsv.gz` in the restored evidence) uses JPT and TSI. The [freeze record](evidence/fit/freeze.tsv) binds code, [design](DESIGN.md), inputs, [thresholds](evidence/fit/cutoffs.tsv), environment and calibration data. The [test binding](evidence/test/binding.tsv) pairs that record with the test archive (`test/searches.tsv.gz`) for CHB, FIN, GIH and LWK.
- Each archive has one row per search. For each method it gives the top score and the winner's imposed relationship before applying the frozen cutoff. A dot denotes an unavailable value. A score without a cutoff never generates a call. The prediction columns give mean squared probability errors over all withheld markers (loss), those missing in both anchors (gap) and those with local minor count two or three (rare). The joint_tv and joint_common rankings rerun the search on transversions and common markers respectively. These sensitivity comparisons stay separate from the primary alternatives.
- [Performance](outputs/performance.tsv), [prediction](outputs/predictions.tsv), [errors](outputs/errors.tsv) and [paired recovery](outputs/paired.tsv) use the frozen cutoffs wherever a nomination is required. A missed target includes both no call and a wrong nomination. The [operating curves](outputs/curves.tsv) summarize the best attainable recovery at the 5% ceiling in the test sample. The [decision](outputs/decision.tsv) compares the frozen joint rule to that bound for the best alternative.
- [Uncertainty](outputs/uncertainty.tsv) uses percentile intervals from 2,000 draws of 40 population-by-window clusters with replacement. Each draw gives every method the same multiplicity for a cluster and recomputes the best alternative. The calibration cutoffs stay fixed. Recovery and false fractions are proportions. Recovery gains are differences in proportions. Multiply by 100 for percentage points.
