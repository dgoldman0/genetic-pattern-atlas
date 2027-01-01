# Gene overlap and later recurrence of archaic-associated patterns

Most archaic-associated intervals cross a protein-coding gene, as do equally long stretches of the same chromosomes with comparable marker coverage. The overlap alone gives little reason to infer that selection favored these patterns. In later burials, the archaic-associated patterns and their matched comparisons recurred at the same rate. Too few pairs differed to rule out a modest advantage or disadvantage.

[Study design](ARCHAIC_RETENTION_DESIGN.md) · [Measurements and decisions](archaic_retention.json) · [Analysis](archaic_retention.py) · [Verification](verify_archaic_retention.py)

## How often should an interval cross a gene?

The [earlier survey](ARCHAIC_TRAJECTORIES.md) found that 35 of 50 intervals with a marker at or above 3% in the reference sample overlapped a protein-coding gene. Below that frequency, 16 of 23 did. The median span in the first group was 188 kilobases. We counted an overlap anywhere from the earliest transcript start to the latest transcript end for a protein-coding gene in RefSeq. That definition includes introns. A long interval can even span a whole gene while all its measured markers lie outside it.

For each of the 50 intervals we kept its length fixed and moved its start to other assayed positions on the same chromosome. We excluded the 73 discoveries and masked regions, then matched genetic distance and marker counts inside and around the interval. Each target had 43 to 5,460 possible placements. We drew one placement per target so that intervals with thousands of choices carried the same weight as those with dozens. Across 46,628 eligible placements, the predicted overlap was almost exactly what we observed.

| Intervals | Number | Observed gene overlaps | Expected overlaps | Central 95% of matched draws |
|---|---:|---:|---:|---:|
| At or above the frequency threshold | 50 | 35 | 35.24 | 29–41 |
| Outside the original catalog | 15 | 11 | 9.75 | 6–13 |
| Within both capture-density limits | 36 | 24 | 25.98 | 21–31 |
| Outside the catalog and within both limits | 10 | 7 | 6.63 | 4–9 |

The one-sided probability of at least 35 overlaps was 0.6013. The last three rows describe overlapping subsets of the first. The two density limits are the previous survey’s 90th percentiles for total transversions in a centered 500-kilobase window and for other archaic-derived markers in the surrounding megabase.

Only **2 of 50 intervals** contained a measured marker in a translated exon. Among 188 distinct marker positions on the GRCh37 human reference genome, one fell in *GARIN4* (chromosome 1, base 212,798,601) and one in *DDX60* (chromosome 4, base 169,195,109). Moving each marker by the same distance as its interval gave 2.32 expected intervals with such a hit (central 95% range 0–5). These shifted positions can fall between assayed sites. The comparison describes genomic position and leaves the functional effect of each variant open.

## Do the genes share a biological function?

The more genes an interval contains, the more likely it is to include a gene involved in any given pathway. Following the interval-matching principle of [Lee and colleagues (2012)](https://academic.oup.com/bioinformatics/article/28/13/1797/234170), we also matched the number of protein-coding genes in each region by count class. This left 49 targets and 16,065 placements. The nine-gene interval on chromosome 12 from base 48,348,352 to 48,768,578 had no qualifying placement.

Each interval counted at most once per top-level human pathway in [Reactome release 94](https://reactome.org/download/94/). The neuronal system gave the smallest one-sided probability, with 6 intervals against 2.66 expected. Its raw p-value was 0.0377 and its Holm-adjusted p-value across all 29 pathways was 1.00. The immune system accounted for 8 intervals against 6.64 expected. No pathway met the study threshold. This comparison covers genes with matching symbols and broad pathway annotations. It cannot determine which gene, if any, a variant affects.

## Which early patterns recur in later burials?

The original survey selected patterns that already replicated across the archive. To avoid selecting for recurrence in advance, we searched again using only the earlier burials for discovery. We retained one representative per connected family group, excluded flagged records and kept the later sites separate. An additional 141 people from the African comparison sample supplied allele frequencies for screening.

| Sample by recorded mean date | People | Sites | West Eurasia | East Eurasia and Central Asia | Americas | Oceania | Africa |
|---|---:|---:|---:|---:|---:|---:|---:|
| From 10,000 BCE to before 1000 BCE | 2,881 | 993 | 2,081 | 643 | 136 | 2 | 19 |
| From the start of the common era onward | 4,357 | 1,081 | 3,244 | 388 | 622 | 102 | 1 |

We split the earlier burial sites into two groups. In both groups a central marker had to show an association with each of two other markers. This search yielded 62 archaic-associated triples and 818 comparison triples. Each case marker carried a derived allele observed in a primary Neanderthal or Denisovan genome and rare in the African sample. Comparison markers had no derived call in any of the eight archaic genomes examined. Both sets required observations in both archaic lineages. A triple can comprise alleles observed in different archaic individuals. The designation describes allele sharing and carries no guarantee of a single introgressed chromosome.

After spacing the cases apart, 39 of 41 had a suitable comparison. The short chromosome 13 interval spanning 1,374 bases and the densely assayed *MCPH1* interval on chromosome 8 each had zero eligible controls. We excluded both from the paired denominator. Of the 39 matched triples, 26 use three markers from one of the original 50 intervals. The recurrence estimate therefore applies to triples recognizable in the earlier sample. The survival rate of the original 50 remains unknown.

| Early matching characteristic, averaged across pairs | Archaic-associated | Comparison |
|---|---:|---:|
| Physical span in kilobases | 149.2 | 153.4 |
| Genetic span in centimorgans | 0.110 | 0.110 |
| Markers per centered 500 kilobases | 76.6 | 74.4 |
| Mean derived frequency | 7.72% | 8.20% |
| Highest derived frequency | 9.67% | 10.39% |
| Mean call rate | 49.59% | 50.40% |
| Mean correlation across the two links | 0.447 | 0.414 |
| Derived frequency in the African comparison | 0.00% | 2.51% |

The last row shows the clearest residual difference. The design allowed up to 10% per comparison marker and at most five percentage points between triple means. Only 8 of the 818 candidate controls met the stricter condition of less than 1% at every marker. None entered the matched pairs, so the stricter sensitivity comparison remains unsupported. Differences in population history could still influence recurrence.

For the later burials we estimated each link from people with calls at both markers. We adjusted for region, assay, coverage and ten ancestry components estimated outside the tested chromosome. The reference panel supplied the ancestry axes after matching. Heterozygous and missing calls contributed no single-allele observation. Each link needed an adjusted correlation of at least 0.15 and at least five joint derived observations spread across two or more sites. Both links had to qualify. Every pair cleared the minimum of 100 joint observations per link. The least observed link had 796.

**In each group, 31 of 39 patterns recurred (79.5%).** Both patterns recurred in 26 pairs and neither recurred in 3. Of the remaining 10 pairs, 5 favored each side. The estimated difference was zero percentage points, with a 95% bootstrap interval from −12.5 to +12.5 points after resampling case chromosomes. The average weaker link was 0.019 correlation units stronger among the archaic-associated triples.

The 39 cases covered 16 chromosomes, including 8 cases on chromosome 12 and 6 on chromosome 9. Only 6 chromosomes contributed a nonzero net difference. The planned sign exchanges gave a one-sided probability of 0.6585. Exact enumeration gave 42 of 64 equally likely sign assignments at least as favorable. With these observed chromosome totals, even the smallest attainable exact probability was 1/64 (0.015625), above the 0.0125 decision threshold. The study met its minimum count of pairs and chromosomes, yet the ties left too little information to establish an advantage at that threshold.

| Descriptive check | Archaic-associated recurrences | Comparison recurrences |
|---|---:|---:|
| Both adjusted correlations at least 0.30 | 19 of 39 | 16 of 39 |
| Later observations restricted to West Eurasia | 29 of 39 | 32 of 39 |
| Case interval overlaps a protein-coding gene | 23 of 29 | 24 of 29 |
| Case interval outside protein-coding genes | 8 of 10 | 7 of 10 |

Raising the correlation threshold favored the archaic-associated patterns by three recurrences. Restricting the later sample to West Eurasia favored the comparisons by three. For each pathway we also compared the paired difference among cases overlapping that pathway with the difference among all other cases. Only 6 of 29 pathways had enough cases across chromosomes to test this contrast. None passed adjustment. The other 23 remain unevaluated.

## What the comparison establishes

The later samples often preserve an association between markers. Several histories could produce the same observation. Population movements can carry associated variants into later communities, and recombination can separate the markers while a favored allele persists. [Simon and Coop (2024)](https://pubmed.ncbi.nlm.nih.gov/38363870/) found that gene flow accounted for much of the genome-wide change in allele frequencies in two ancient European time series. Here, controls can themselves be subject to selection. Grouping by case chromosome also leaves possible dependence among controls on other chromosomes.

The clearest result concerns the original interpretation of gene overlap. Interval length, genetic distance and the distribution of assayed markers already predict how often these intervals cross genes. Selection at particular loci or before the sampled periods remains possible. [Iasi and colleagues (2024)](https://pubmed.ncbi.nlm.nih.gov/39666853/) place much of the selection on Neanderthal ancestry soon after admixture, long before the earlier burials in this comparison.

## Evidence and replay

The [design](ARCHAIC_RETENTION_DESIGN.md) at `657410d` assigns 0.0125 to each of four one-sided questions. The [statistical routines](../pattern_atlas/research/retention.py) use 9,999 draws per simulation and Holm adjustment over all pathway roots in each family. The [matching and scoring routines](../pattern_atlas/models/retention.py) keep unsupported links separate from observed failures. The [ledger](archaic_retention.json) records the input and script digests, software versions, placement histograms, eligibility counts, matches, later link measurements and all four decisions. Histograms use bit 0 for gene overlap and bit 1 for a translated marker. Pathway bits follow sorted Reactome identifiers.

Run the compact checks from the repository root. The first command uses only the standard library. It verifies the original interval identities, recalculates probability distributions and checks the pre-evaluation match digest. The second rebuilds the matches from the retained candidate archive with NumPy. The third checks the separate marker-map calculation, which used the public annotations and marker positions alone.

```sh
ARCHIVE=work/archives/archaic-retention-657410d
python3 -BS -W error -m audits.verify_archaic_retention
python3 -B -W error -m audits.verify_archaic_retention --discovery "$ARCHIVE/discovery.json.gz"
python3 -BS -W error -m audits.verify_archaic_retention --placements-only "$ARCHIVE/mapcheck.json"
```

The compressed candidate archive is 95,855 bytes with SHA-256 `450da5a4c9198c74aed9f606acc6b5f17a8100c62373d5cf18d262608a64c022`. The full run regenerates it in the output directory. Both discovery and evaluation reproduced byte for byte on chromosomes 21 and 22 when rescored serially after the four-worker calculation. The separate map calculation reproduced the complete placement summary. Exact convolution of the target-specific probabilities checked the simulated tails for gene overlap, translated markers and all 29 pathways in the main sample.

For a full replay, use the [original catalog inputs](../OPERATIONS.md#replaying-catalog-studies) with store manifest `91f503e7`, collection `5b5f6c49`, graph `864a1664` and merge manifest `8baa81f0`. Use Discovery revision `c8ce6a219d297095e39413d5c6535008dccb0912`. Supply the [original archaic study](ARCHAIC.md#reproduction) caches `archaic_panel.npz` and `epo_e71_grid.npz` beside copies of [archaic.json](archaic.json) and [archaic_trajectories.json](archaic_trajectories.json) in `LEDGER`. The reference directory holds [UCSC hg19 RefSeq](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/ncbiRefSeq.txt.gz), [Reactome pathway sets](https://reactome.org/download/94/ReactomePathways.gmt.zip) and [parent relationships](https://reactome.org/download/94/ReactomePathwaysRelation.txt). Use the archived RefSeq file if the live copy has changed. The runner checks the input digests and requires a fresh output directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
REFS="$ARCHIVE/refs"
nice -n 15 python3 -B -W error -m audits.archaic_retention \
  --store "$STORE" --panel-dir "$PANEL" --release-dir "$RELEASE" \
  --ledger "$LEDGER" --refseq "$REFS/ncbiRefSeq.txt.gz" --reactome "$REFS" \
  --workers 4 --output "$OUTPUT"
cmp "$OUTPUT/archaic_retention.json" audits/archaic_retention.json
```
