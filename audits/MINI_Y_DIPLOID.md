# Which ancient mini-Y patterns occur on one chromosome copy?

**Ancient genotypes and family transmissions place 10 of the 47 predictive patterns on individual chromosome copies.** All ten came from the 46 discoveries in the [genome-wide survey](MINI_Y_SURVEY.md). One occurs in a person outside the Atlas and its known family groups. The higher-resolution records also resolve one side of three of the 35 modern branch comparisons. We still lack enough ancient observations of both sides to trace a branch through time.

[Design before scoring](MINI_Y_DIPLOID_DESIGN.md) · [Counts and controls](mini_y_diploid.json) · [Core observations](mini_y_diploid_cores.tsv) · [Branch comparisons](mini_y_diploid_branches.tsv) · [271 two-marker leads](mini_y_diploid_pairs.tsv) · [Reproduction](MINI_Y_DIPLOID_REPRODUCE.md) · [Atlas queries](../GUIDE.md#query-the-mini-y-survey)

## What higher resolution added

A core is an exact combination of alleles at nearby positions. The earlier survey could show that each allele predicted the others in separate ancient families. A single observed allele per position can, however, come from either parental chromosome. Diploid genotypes tell us how many copies of each allele a person carried. If all the required alleles are present and at most one position is heterozygous, the entire pattern must occur on one chromosome, assuming the calls are correct. With two or more heterozygous positions, the required alleles could lie on opposite copies. A missing genotype leaves the test open.

We used 68 passing direct diploid records from the [Allen Ancient DNA Resource, version 66.p1](https://doi.org/10.7910/DVN/FFIDCW) and the 33 retained sets of read counts and imputed chromosomes from [ancient DNA Study 83](../../adna-cross-site-kinship/83_imputed_regional_affinity/README.md). The 101 people represent 97 connected family groups. Of the 101, 88 already appear in the Atlas and one more has a known link to an Atlas person. **All 12 people outside those groups date to 1000 BCE or earlier.** Undetected relationships and aliases remain possible.

Of the 97 representatives, 65 date to 1000 BCE or earlier, four fall between the two study periods and 28 date from 1 CE onward. Only five of those 28 have direct diploid records. The other 23 come from the read archives, where many positions lack the depth needed for a direct call. The selection of sites, periods and sequencing projects limits any estimate of how common a pattern was.

| Evidence among the 47 admitted cores | Cores | Observations |
|---|---:|---:|
| Compatible with complete direct genotypes | 46 | 237 |
| Required on one copy by the genotypes | 9 | 12 |
| Required on one copy outside known Atlas groups | 1 | 1 |
| Assigned to a parent in the Karasuk-3 family | 2 | 2 |
| Present on an imputed chromosome | 18 | 52 |

The rows overlap. Direct counts use one representative per group. The family row counts transmissions. One of the two transmitted patterns also has a direct observation elsewhere. The 33 read archives supplied no unambiguous direct copy of an admitted core. In one control that shuffled markers within source and period, two admitted cores remained possible and none was required.

Among representatives shared with the Atlas, 42 earlier observations matched every allele of an admitted core. Diploid calls required the pattern on one copy in nine cases, allowed several arrangements in 24 and lacked complete measurements in nine. None of the complete genotypes excluded the earlier match. One further unambiguous observation in these representatives lacked an earlier exact match.

## Observations that distinguish the evidence

Positions below use GRCh37 base pairs. Dates are approximate sample means.

* **A new observation in Sicily.** At Buffa, individual I3123, dated to about 2171 BCE, carried the chromosome 8 pattern at 132,642,238, 132,654,685 and 132,674,067. This is the one unambiguous admitted core outside known Atlas groups. The same combination occurred on 66 modern panel copies. Its occurrence in Sicily identifies a dated observation and leaves its origin open.
* **Repeated copies in four groups.** The four-marker chromosome 2 core spanning 53,915,311–54,072,703 occurs in two individuals at Zvejnieki in Latvia and one each at Padina and Vlasac in Serbia, from about 8088 to 5298 BCE. The Padina individual and one at Zvejnieki also resolve the same state at 53,995,733 and 53,996,077. We see only that side of the split. All four people were already in the Atlas.
* **Transmission in one generation.** [Study 13](../../adna-cross-site-kinship/13_parental_transmission/README.md) identified Karasuk-3 as the one family in its inventory with passing diploid records for both parents and two children. [Study 63](../../adna-cross-site-kinship/63_karasuk3_consensus_snowball/README.md) used the family to reconstruct long segments. Here the genotypes of father I3950, mother I3388 and son I6714 uniquely assign two short patterns in the son to his father. The chromosome 8 pattern at 16,092,801–16,137,123 also occurs at Shum Laka in Cameroon. The chromosome 12 pattern at 119,527,390–119,553,341 brings the total from nine to ten. These transmissions establish parent of origin in the son. They leave the relationship between distant carriers unresolved.

## Can two branches be followed through time?

The 35 comparisons supported in modern chromosomes involve 33 candidate cores and 14 distinct marker pairs. None of these 33 passed every ancient prediction test. We assigned the core without either branch marker, then checked all four ways of combining their alleles with the core. For a single branch assignment we required an unambiguous core and a single allele value at each branch marker, or a uniquely resolved parental transmission in the separate family analysis.

| Modern prediction with an ancient assignment | Branch markers | Ancient observation | Oriented state |
|---|---|---|---|
| Chromosome 2 | 121,797,319 and 121,802,342 | Mota Cave, Ethiopia, about 2520 BCE | 11 |
| Chromosome 8 | 91,549,399 and 91,555,603 | Same person at Mota Cave | 00 |
| Chromosome 20 | 55,932,307 and 55,944,679 | Paternal transmission to I6714 at Karasuk-3 | 11 |

The two digits indicate the two markers after aligning their predicted directions. Either 00 or 11 agrees with the prediction. In 28 comparisons at least one person had a compatible core and both markers typed. In seven, favorable choices of phase could place the two concordant states in different people. **None resolved both states directly.** Imputation suggests both states in five comparisons, four of which reuse one chromosome 8 marker pair. [Study 84](../../adna-cross-site-kinship/84_diploid_phase_gate/README.md) found that confident genotypes could still leave the inferred chromosome assignment dependent on the reference panel.

We also revisited all 38,669 archived comparisons across overlapping local trees. Of these, 666 had at least one definite core with both branch markers homozygous. At most three representatives qualified for any comparison, and at most one came from outside the Atlas groups. Even pooling the representatives into one stratum, the smallest attainable one-sided probability was 0.5. No comparison met the [independent continuity criteria](MINI_Y_DIPLOID_DESIGN.md#local-reconstruction-and-decisions), which require two observations of each state overall and both states in each period. Without independent observations from 1 CE onward the test cannot distinguish continuity from loss.

**Two comparisons showed both states directly.** Both describe one chromosome 6 core at 36,535,667, 36,578,042 and 36,582,251. The two comparisons share the middle of three branch markers at 36,595,285, 36,595,850 and 36,602,422. In both, the individual from De-Tuithoorn in the Netherlands (I5748, about 2433 BCE) has state 00 and the individual from Ust’-Ishim in western Siberia (about 42,416 BCE) has state 11. The latter contributed to the original Atlas. The core failed the ancient prediction and modern linkage screens. These two people provide one exploratory contrast, with no recurrence of either state in this panel.

## How often does uncertain phase matter?

We hid the known chromosome assignments of 498 modern donors. Among the ambiguous matches to 21 alignable admitted cores, 857 of 877 (97.7%) actually occurred on a chromosome copy. When we specified a core **and** both branch alleles, only 3,144 of 6,636 ambiguous matches (47.4%) occurred together. In the remaining 3,492 the required alleles were split between copies.

The two exercises used different selected patterns. The first comprised 10,458 donor–core comparisons and the second 69,720 comparisons across all four strings for each of the 35 modern predictions. Every unambiguous positive was correct and no exclusion discarded a true copy. These controls check the logic and illustrate the cost of assigning phase. The percentages cannot be transferred to the ancient people.

## What the wider search contributes

The test covered all 157,974 definitions with 14,417 flagged definitions counted separately. Among 143,557 unflagged definitions, 24,233 were compatible with at least one representative and 3,204 were unambiguous in at least one. The shuffled control yielded 878 and 32, respectively. These are overlapping definitions. The count of 3,204 happens to equal the number of fitted states in the earlier regional catalog. The two sets have different membership and selection rules.

Of the 2,183 definitions with modern linkage, 257 had an unambiguous ancient copy. Of the 70 meeting both modern linkage and the original single-target prediction rule, 20 did. Eight unflagged strings occurred unambiguously in both periods, including two overlapping definitions on chromosome 12. None of the eight passed the designated ancient target or modern linkage test. A repeated string alone cannot identify a continuous branch.

Of the 271 promising two-marker leads, 270 had an unflagged extension, 178 had a compatible extension and 33 had at least one unambiguous extension. **Only one extension combined an unambiguous ancient copy with modern linkage.** The three alleles at 19,506,544, 19,543,733 and 19,555,902 on chromosome 7 occur in I2445 at Yarnton, England, about 2098 BCE, and on 30 modern copies. The person lies outside the known Atlas groups. The extension failed the ancient prediction test and remains a candidate. Neither this observation nor the chromosome 6 comparison changes the 47 admissions.

## Correction to the earlier historical counts

The survey learned modern marker agreement using the first listed assay allele. It applied that prediction to ancient indicators of the less common allele. When only one marker used its first allele as the less common one, agreement and disagreement traded places. We first reproduced every archived paired count, then rescored the same carriers with consistent coding. The ancient-only predictions already used one convention throughout.

The reversal affects 16 of the 35 modern comparisons, concentrated in two marker pairs on chromosomes 9 and 10. Across these comparisons all 14 paired observations now agree, up from zero. Twelve observations reuse the chromosome 10 pair in different core definitions, so a single carrier can contribute several times.

Across the entire survey, relative orientation changed in 239 comparisons involving 111 marker pairs. Agreement among their 202 paired observations rose from 51 to 151. The number of comparisons with both states observed at least twice rose from 60 to 62. Four still spanned both periods and the smallest attainable conditional probability remained 1/6. The [original tables](MINI_Y_SURVEY.md#what-the-overlapping-trees-resolved) retain the recorded values. The new evidence gives both versions. No admission or historical decision changed.
