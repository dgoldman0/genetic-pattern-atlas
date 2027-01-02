# How far can we trace the branches in ancient genomes?

Several branches extend farther along the chromosome than the original patterns suggested. The added alleles recur in families held out of discovery, and ancient genomes place some of them on the same chromosome copy as the branch. We can say when people already carried these combinations. We could not establish when a shorter form gave rise to a longer one or when competing branches changed places.

## Which markers extend the family?

We followed ten [previously tested definitions](AKBARI_BRANCHES.md) in five regions. For each definition, two independent groups searched for a marker that distinguished its branches. They agreed on seven candidates. The [reserved Akbari families](branch_history_extensions.tsv) supported six after Holm correction across all seven tests. Four already belonged to overlapping definitions. Two lay outside the entire set of markers previously used at their respective loci.

| Chromosome | Additional allele on the GRCh37 map | Distance beyond the previous span | Scored reserve representatives | Adjusted one-sided p | Ancient sample means with the extended A copy |
|---|---|---:|---:|---:|---|
| 7 | G at `rs6942789`, position 11,884,682 | 8,873 bases | 1,263 | 0.007 | 2922–893 BCE |
| 16 | C at `rs4784590`, position 51,743,121 | 1,134 bases | 1,434 | 0.007 | 6075–5298 BCE |

In each case, three ancient representatives had genotypes that required an exact copy of branch A. All three also required the additional allele on that copy. On chromosome 7 the allele occurred on 116 of 116 exact A copies and 24 of 191 exact B copies in the phased modern panel. The marker therefore helps distinguish the branches but occurs on both. On chromosome 16 only three of the six defining markers aligned to the modern panel. The complete modern comparison remains open.

These physical checks describe already available genomes. Some also contributed to discovery. The separate replication comes from predicting an association in the reserve, where individual marker observations can come from opposite chromosome copies. The seven nominations were frozen together before using any of the 1,637 reserved groups. We used one representative per group for this comparison. Future evaluations should account for that use.

## What the dates show

The [dated copy table](branch_history_copies.tsv) gives 59 configurations. Each row specifies the minor alleles within its definition. The remaining defining positions carry the opposite allele. `C` denotes a core with neither extension, `A` and `B` denote mutually exclusive extensions and `AB` carries both. A numerical suffix gives the number of extension markers retained in ascending genomic order. Letters are local to each definition. All counts use complete configurations, so they can be smaller than counts allowing any allele at the competing markers.

The ancient panel supplies 97 family representatives. The table separates copies required by observed diploid genotypes from those possible under only some assignments of alleles to chromosomes. Dates are the earliest and latest approximate sample means among required copies. Blank dates indicate no dated forced copy. Blank modern counts indicate incomplete alignment.

* **Chromosome 1.** In the three-marker core definition `br_20588d6372e1c2601044`, the exact core alone occurs around 6160 BCE, B around 6020 BCE and A by 5625 BCE. These are sparse observations. The six A markers in that definition also occur within the eight-marker extension of `br_66002b236f45fdd15809`. The exact six-marker intermediate in the longer definition would also require the last two markers in the opposite state. No ancient genotype forced that intermediate. The modern panel contains 18 such copies. The last marker of the longer extension, `rs6428467`, failed the separate reserve comparison for the shorter definition (adjusted p = 0.189).
* **Chromosome 10.** The three-marker core that passed both earlier transfer tests has an exact B copy around 2515 BCE and again around 931 CE. The modern panel has 79 exact A and 116 exact B copies. The lack of an unambiguous ancient A copy leaves its early history unresolved.
* **Chromosome 11.** Two markers replicated across overlapping definitions. One, `rs963090`, had four possible ancient placements with its nominated B configuration and no forced placement. The other, `rs1384758`, had a forced B placement around 2098 BCE. Both definitions lack complete modern alignment.

## Did the preferred configuration change?

The [design](BRANCH_HISTORIES_DESIGN.md) separated the searches by historical site and Akbari kinship group. The forward search used 4,309 representatives and the backward search used 4,535. They ranked opposite chronological transitions using the two outer periods of each four-period comparison. The remaining 4,651 representatives supplied the test in the two intervening periods. The modern counts describe the recent endpoint separately. The rankings depend only on ancient observations, allowing an older form to have disappeared from the modern sample.

Of 630 comparisons, 419 lacked enough matched observations. In the [211 supported comparisons](branch_history_windows.tsv), the searches agreed on seven proposed changes. We hid each target allele and its nearest defining neighbor in the evaluation families. **The same form predicted better on both sides of the boundary in all seven cases.** Both overlapping chromosome 1 comparisons around 2000 BCE favored a shift from the complete B extension toward a shorter form. In the intervening periods the complete B form retained its advantage. On chromosome 16, the proposed gain of an A marker around the start of the common era also failed because the longer form already predicted better in the earlier period.

Across definitions the study scored 534,277 targets, with 360,857 missing and another 9,031 lacking a visible predictor. Overlapping definitions reuse observations. One historical representative had no coverage for ancestry projection outside chromosome 1. That comparison abstained on the person's three observed regional calls. Earlier source selections used these populations, so the histories remain exploratory. We matched ancestry, source, assay and coverage without geographic exclusions. Remaining population structure, uncertain Akbari sites and errors in dates can affect the comparisons.

## How much time can the observations resolve?

We simulated transitions at a template frequency of 30% using the actual dates and missingness. In each trial the search could choose among all supported widths. A correct recovery required the right forms in the right order and a boundary within one planted window of the change.

| Planted window | Trials | Correct | Wrong forms | Right forms, wrong time | Abstained | Correct using a window no wider than planted |
|---|---:|---:|---:|---:|---:|---:|
| 2,000 years | 240 | 203 | 22 | 0 | 15 | 203 |
| 1,000 years | 240 | 178 | 21 | 0 | 41 | 140 |
| 500 years | 240 | 221 | 10 | 0 | 9 | 109 |
| 250 years | 240 | 202 | 7 | 19 | 12 | 62 |

The last column shows how often the search achieved that timing with comparably narrow windows. A wide window can locate a planted boundary accurately while averaging over centuries on either side. Changes between competing branches were especially difficult. The search recovered 83 of 160 such exchanges, compared with 173 of 200 successive extensions.

At the simulation cutoff, the search exceeded the 5% error limit in at least one negative scenario for seven of the ten definitions. Simulated breakup produced 42 calls in 600 trials, compared with 27 under stable mixtures and 22 under changes in population composition. The marker shuffles gave no qualifying change. Only one definition on chromosome 10 and two on chromosome 11 met both the negative control and recovery criteria at any scale. None yielded a validated change in the actual observations. The most secure time statements concern configurations present in dated people.

## Evidence and replay

The [compact file](branch_histories.json) includes the shared marker maps, phased counts, ancient observations, coverage, scores by millennium, candidate changes, controls and decision reasons. Run `python3 -BS audits/verify_branch_histories.py` at the Atlas root to verify the summary and tables. Add `--archive "$ARCHIVE/branch-histories"` to reconstruct them from the archived `discovery.json`, `replication.json` and `context.json`. Retrieve these three aggregate files relative to either Atlas archive root. Their sizes and SHA-256 digests appear in the compact file. The discovery file retains every time width, unsupported comparison and planted trial.

The design was frozen at `83345ad`. The five-worker search at `b5e8954` took 55 seconds including byte-identical serial checks on chromosomes 7 and 16. The descriptive copy check and replay at `38ed31d` took 41 seconds. It reproduced all 630 window records and the original diploid date endpoints without testing the reserve again. The replay also measured the margins against constant and mixed forecasts and perturbed dates for all seven agreed proposals.

Use the [Akbari replay environment and inputs](AKBARI_BRANCHES.md#verification-and-replay), including `STORE`, `RELEASE`, `PANEL`, `CAPTURE`, `MAP`, `SOURCE` and the numerical thread limits. Use the original [phased survey input](MINI_Y_SURVEY_REPRODUCE.md) as `PHASE`, the [family annotations](MINI_Y_FAMILIES.md#7-reproduction-and-archived-evidence) as `ANNOTATION` and the [prepared diploid matrices](MINI_Y_DIPLOID.md) as `DIPLOID`. Supply an empty working directory as `WORK`. The verification revision includes both commands.

```sh
set -eu
SURVEY="$ARCHIVE/mini-y-survey/cd1452c8d8ee4a642397ec66f9266dadbddac9768e7181c57f5142b6c1e65e3f/manifest.json"
PEOPLE="$ARCHIVE/mini-y-diploid/ce98b23347eddff61595aebd1727c27612c1b2ea314ebb7d739cb04657f52dd2/manifest.json"
set -- --store "$STORE" --release-dir "$RELEASE" --panel-dir "$PANEL" \
  --source "$SOURCE" --native-map "$MAP" --capture-panel "$CAPTURE" \
  --partition "$ARCHIVE/akbari-branches/partition.tsv" --phase-dir "$PHASE" \
  --survey "$SURVEY" --annotation "$ANNOTATION"
nice -n 15 python3 -B -W error audits/branch_histories.py "$@" --workers 5 --out "$WORK/results"
nice -n 15 python3 -B -W error audits/branch_histories.py "$@" --out "$WORK/copies" \
  --recount "$WORK/results/discovery.json" --diploid-dir "$DIPLOID" --diploid-manifest "$PEOPLE"
cp "$WORK/copies/context.json" "$WORK/results/"
python3 -BS audits/verify_branch_histories.py --archive "$WORK/results"
```
