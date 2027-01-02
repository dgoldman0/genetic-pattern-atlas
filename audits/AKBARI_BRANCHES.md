# Which Atlas branches recur in the Akbari captures?

For many of the patterns we studied, fewer people in the Akbari collection showed signs of competing branches together than expected. Distinguishing the branches usually improved predictions of hidden alleles compared with assuming a single shared pattern. In most cases, though, a well-chosen nearby marker predicted at least as well. The clearest evidence for a split came where the branches improved on those markers and also tended to occur separately.

## Where the same pattern passed both tests

We tested the [original survey](MINI_Y_FAMILIES.md) patterns in 4,909 people from the Akbari collection. Only one definition passed both tests. On chromosome 10, a core of three markers has extensions of five and two markers. The survey identified this pattern as `br_86420f3664e475c8b0f2` between positions 26,190,109 and 26,534,809 on the GRCh37 map.

We hid each target allele together with the nearest defining marker and used the remaining observations to predict the hidden allele. Across 27,153 scored targets in 4,900 people, the branch model gained 1,358.5 natural log units over a single shared pattern and 772.5 over the best individual markers. The latter gain averaged 0.0284 per prediction, a 2.9% increase in the geometric mean probability assigned to the observed alleles.

Of the 1,597 people measured at every defining marker, 529 matched at least one core allele. Among them, 236 showed a signal from extension A alone, 186 from B alone, 57 from neither and **50 from both, against 83.1 expected**. An extension signal also requires just one matching allele. The expectation preserves the frequencies of the signals within groups matched on ancestry, assay, coverage and the number of matching core alleles. Both extensions were enriched among people with a core signal. The adjusted probabilities were 1.97 × 10⁻¹⁵ for prediction and 9.48 × 10⁻¹⁷ for competition.

The same extensions occur in a second definition, `br_c1c208389bdceb24c15c`, with an extra common allele in the core. It also passed prediction. Under the same rule for detecting a core signal, 1,411 of 1,573 fully measured people qualified. Extension A showed no enrichment with that broader signal, so the second definition failed the competition test even though joint signals were scarce.

## How often did each result recur?

The Akbari map covered every defining marker for 36 of the 256 branched patterns in the survey. The 36 definitions span 15 autosomes. Merging overlapping spans across both recombination categories gave 27 intervals. Each test used its own Holm correction across all 36 definitions at a threshold of 0.025, as specified in the [design](AKBARI_BRANCHES_DESIGN.md).

| Survey category | Tested | Prediction passed | Competition passed | Same definition passed both |
|---|---:|---:|---:|---:|
| Outside labeled coldspots | 30 | 3 | 15 | 1 |
| Recombination coldspots | 6 | 1 | 2 | 0 |
| All definitions | 36 | 4 | 17 | 1 |
| All merged intervals | 27 | 3 | 15 | 1 |

The prediction passes lay on chromosomes 1, 10 and 11. At the chromosome 11 interval near 84 million bases, one definition passed prediction and two others passed competition. Combining their results would credit a split that never met both requirements. The [decision table](akbari_branches.tsv) lists every definition, its gains and losses, the observed and expected co-occurrences and both adjusted probabilities.

The branch model improved predictions on both extensions in 33 definitions compared with a single shared pattern and in 27 compared with ancestry, assay and coverage. In 26 definitions it improved on both baselines. For the final comparison we chose the individual marker outside the hidden pair that predicted each target best in the historical data. Across the pooled targets, the branch model gained in 15 definitions and lost in 21. Only four cleared all five comparisons after adjustment.

The paired mask yielded 694,008 scores from 859,075 possible targets across definitions. Missing target alleles accounted for 162,783 abstentions and a lack of visible markers for 2,284. The individual marker comparison fell back to the background for 98,639 scored targets. Overlapping definitions can score the same observation. Every definition met the minimum counts for both tests, although the number of fully measured people ranged from 93 to 3,129.

With the neighbor visible, 34 definitions gained on both extensions over the single pattern, 36 over the background and 17 overall against individual markers. This descriptive comparison also allowed 1,094 more predictions and changed which individual markers were eligible.

## The sparse core on chromosome 1

The earlier example at positions 198,071,724–198,511,122, `br_66002b236f45fdd15809`, has a two-marker core and extensions of eight and two markers. The model gained 148.1 and 450.1 natural log units respectively over a single shared pattern. Against the best individual markers it lost 1.5 units across 39,774 targets, with a standard error of 79.6 units. This comparison gives little reason to prefer either predictor.

Among 866 fully measured people, 152 showed a core signal. Of these, 79 showed A alone, 28 B alone, 9 neither and 36 both, against 39.2 expected. The adjusted competition probability was 0.339. All three overlapping definitions at this locus fell short on both tests. Elsewhere on chromosome 1, a coldspot near 36 million bases passed prediction alone and a pattern near 15 million bases passed competition alone.

The earlier [physical chromosome evidence](MINI_Y_FAMILIES.md#5-representative-worked-cases) remains a separate observation. The Akbari assay reports one allele at a time. Different markers in a person can come from opposite chromosome copies, so a joint signal cannot identify a recombinant chromosome. These comparisons establish neither the order in which the branches arose nor their ages.

## Who contributed and what was held out?

The [public intake and kinship screens](AKBARI_BRANCHES_DESIGN.md#which-observations-count) covered 9,426 captures. Identity reviews and possible links to historical people directly excluded 277. Following all primary kinship links within the captures excluded another 734. Three further captures belonged to groups without an eligible representative. We set aside 1,637 whole groups containing 2,023 people for evaluating future discoveries. Of the remaining groups, one person from each supplied the 4,909 test observations. Their 1,480 fellow group members contributed no scores.

These groups reflect screening evidence. Some links may join unrelated people, and unrecognized kin or shared burial sites could make estimates of uncertainty too small. The analysis used no regional or temporal filter. Neither test passed for any definition after one matched shuffle of the markers and their missing calls. A single shuffle gives limited information about false positive rates.

## Verification and replay

The [compact results](akbari_branches.json) preserve the input digests, orientation, masks, comparison scores, uncertainty, shuffled results and software versions. The [design](AKBARI_BRANCHES_DESIGN.md) was fixed at Atlas commit `0f1e5d2` and the [runner](akbari_branches.py) at `3a15fc3`. Before scoring the captures, all 36 historical gains agreed with the [archived survey](MINI_Y_FAMILIES.md#7-reproduction-and-archived-evidence) at `a6e698c` to within 0.0000005 natural log units. The six-worker run took 49 seconds, including byte-identical serial checks on chromosomes 16 and 18.

Run `python3 -BS audits/verify_akbari_branches.py` from the Atlas root to verify the compact results and table. The two research archives retain `akbari-branches/partition.tsv` outside Git (424,303 bytes, SHA-256 `b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7`). Retrieve it relative to either archive root or regenerate it with the runner. Pass `--partition` and its path to the verifier to check the assignments and reserve.

For a numerical replay, use the [original catalog](../OPERATIONS.md#original-catalog-and-linked-studies) and [numerical environment](../OPERATIONS.md#numerical-environment) with Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1 and Discovery revision `c8ce6a219d297095e39413d5c6535008dccb0912`. Set `REGISTRY`, `ARCHIVE` and `DISCOVERY` to the registry, Atlas archive and toolkit roots. Set `SOURCE` to the [Akbari import directory](https://github.com/dgoldman0/adna-cross-site-kinship/tree/9e0a2e854baa138a42095259e7b50ec96aa81638/akbari_1240k) with both sets of checksums and output tables. Use its original version 4.0 marker map for `MAP` and the packed capture panel on the shared grid for `CAPTURE`. Choose an unused output directory for `OUT`.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONPATH=".:$DISCOVERY"
RELEASE="$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
PANEL=$(python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
    --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
nice -n 15 python3 -B -W error audits/akbari_branches.py \
    --store "$STORE" --release-dir "$RELEASE" --panel-dir "$PANEL" \
    --ledger "$ARCHIVE/mini-y-families/mini_y_families_admitted.json.gz" \
    --source "$SOURCE" --native-map "$MAP" --capture-panel "$CAPTURE" \
    --out "$OUT" --workers 6
cmp "$OUT/akbari_branches.json" audits/akbari_branches.json
python3 -BS audits/verify_akbari_branches.py --partition "$OUT/partition.tsv"
```
