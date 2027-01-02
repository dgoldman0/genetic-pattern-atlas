# Which forms of a branch family recur on individual chromosomes?

Some ancient chromosomes carried only the far end of a branch. Others preserved a longer combination that still occurs in living people. We also found shorter and fuller forms on opposite chromosome copies in the same ancient person. These observations establish which forms coexisted, while leaving open whether a shorter form preceded a longer one or arose when recombination separated its markers.

## A branch with its last two markers intact

The [earlier chromosome 1 study](BRANCH_HISTORIES.md#what-the-dates-show) considered an eight-marker branch and two shorter forms that retained the first four or six markers. When we allowed any subset, we found a different configuration around **6160 BCE**. One ancient genome required the two-marker core together with the last two markers of branch A, at positions 198,457,080 and 198,511,122. The same copy carried the opposite allele at the first six A positions and at both markers of branch B. The other two definitions at this locus describe that copy as a bare core.

Across all 14 defining positions, 87 modern chromosome copies matched that ancient form. Five additional markers narrowed the match to **25 copies in 24 donors**. The ancient genome requires the same 19 alleles on one copy. Seven more positions from the Akbari map divide those 25 modern copies into two versions, with 15 and 10 copies. We lack those measurements for the ancient carrier.

A [separate check of paired copies](configuration_pairs.py) clarified the six-marker proposal. Around 5625 BCE one person carried the first five A markers on one copy and the first six on the other, under the shorter definition. The copies differed at position 198,417,152. The longer definition also specifies the two outer markers. Of four ways to assign the alleles to the two chromosomes, only one puts the first six A markers together with both outer markers in the opposite state. These alternatives need not be equally likely. Even requiring both strings to occur in the second modern donor group leaves one arrangement with the proposed intermediate and one without it.

## How many distinct forms recur?

We counted an exact string once across the overlapping [branch definitions](BRANCH_CONFIGURATIONS_DESIGN.md). A strict intermediate carries a complete core and part of one branch. The same copy must carry the opposite allele at every omitted position on that branch and at every position on the competing branch. No matching definition may place it on a complete or mixed branch. An alternative definition can describe it as a bare core. This use of *intermediate* describes the combination of alleles. It assigns no evolutionary order.

| Chromosome | Original positions | Recurring original forms | Of which intermediate | Expanded positions | Recurring expanded forms | Of which intermediate | Expanded forms required in ancient genomes |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 14 | 57 | 26 | 19 | 92 | 43 | 2 |
| 7 | 5 | 8 | 2 | 14 | 55 | 6 | 1 |
| 10 | 11 | 9 | 3 | 18 | 12 | 3 | 1 |
| 11 | 16 | 0 | 0 | 24 | 0 | 0 | 2 |
| 16 | 6 | 2 | 0 | 7 | 1 | 0 | 3 |
| **All regions** | **52** | **76** | **31** | **82** | **160** | **52** | **9** |

The expanded marker sets distinguish 389 forms. Of these, 159 appeared in both groups of modern donors (901 and 498 people). One more recurred in ancient representatives. The last column includes forms seen only once. As a sensitivity check, 86 forms, including 21 intermediates, had at least two donors in each group. The 52 recurring intermediate strings resolve 28 of the original 31 recurring intermediates in finer detail. Three lost recurrence upon expansion. The columns count the same regions at different resolutions and cannot be added.

We shuffled modern genotypes at each site within population and donor group, and ancient genotypes within source and period. These shuffles often produced partial branches. On the original positions, 99 shuffles yielded 36–55 recurring intermediates, more than the observed 31. On the expanded sets the range fell to 11–33, compared with 52 observed. Retaining the surrounding alleles distinguishes repeated combinations from many incidental partial matches. The shuffles also disrupt ordinary linkage, so this comparison cannot establish a unique origin for any string.

## What the ancient copies establish

Of 97 ancient family representatives, 51 to 63 had complete genotypes per expanded region. A required string has all its target alleles present and at most one heterozygous position. Multiple heterozygous sites can place the alleles on opposite chromosomes. Across the five regions the number of distinct required forms fell from 14 to 9 with expansion. Four of those nine also occur in living donors. Only the chromosome 1 form around 6160 BCE meets the strict intermediate definition on the full expanded set. All nine come from people in the Atlas or their known families. The 12 representatives outside those groups provide no independent confirmation of the expanded forms. Dates here are sample means.

* **Chromosome 7.** Three ancient representatives dated between about 2922 and 893 BCE required the same 14-marker A form found on 107 modern chromosomes. All 107 copies and all three ancient observations also carried the previously tested flank at `rs6942789`. In a different person around 2844 BCE, the original five markers resolve a bare core and B on opposite copies.
* **Chromosome 10.** The two earlier B observations spanned about 2515 BCE to 931 CE. Only the earlier genotype required a complete 18-marker B form. That string occurs on 68 modern copies.
* **Chromosome 11.** The two required 24-marker strings date to about 5917 and 4149 BCE. Under a shorter definition, one person around 4135 BCE carried the last two of three A markers on one copy and all three on the other. The larger set leaves the assignments unresolved.
* **Chromosome 16.** Three A observations around 6075–5298 BCE still require the same form with both the previous left flank and the new right flank included. Two B copies around 2700 and 2397 BCE differ at the new right flank, `rs12446037`. Each version has one required ancient observation.

Strand ambiguity prevents a complete comparison with modern chromosomes on 11 and 16. The modern counts on the other chromosomes come from the phased public panel. Neither the modern comparison nor the ancient census establishes uninterrupted transmission between the sampled people.

## What Akbari added

We [screened 263 additional transversions](configuration_markers.tsv) within the five spans and 100,000 bases either side. The source was the existing [Akbari version 4.0 intake](AKBARI_BRANCHES.md#who-contributed-and-what-was-held-out). The 4,909 screened groups had contributed to earlier work. The 1,637 groups used to evaluate the earlier extensions supplied no observations here. We kept the earlier exclusions and used no geographic cuts.

For 51 positions, at least one discovery group lacked enough measurements or variation. The groups made no joint nomination for another 157 positions. They agreed on 55. The evaluation group of 1,627 other representatives supported **53 associations**, with Holm correction at 0.025. At `rs74826345` only 18 scored people had the less frequent allele, below the minimum of 20. The association at `rs75615270` missed the threshold. None of 20 matched shuffles nominated a marker.

Of the 53 supported sites, 11 extend beyond the original spans. All 32 supported sites shared with the historical map showed the same direction of association there. The expanded comparison included 30 of those 32 sites. Two could not be aligned to modern copies at otherwise aligned loci. The Akbari map supplied 21 supported sites missing from the historical map. Of these, 15 could be added to complete modern strings on chromosomes 1, 7 and 10. On those three fuller grids, 176 forms recurred, including 46 intermediates. Akbari reports an allele at each measured position, which may come from either chromosome. The associations nominate positions for the physical comparison.

## Did shorter forms improve prediction?

We removed each qualifying intermediate from the modern donor model and tested the change in predictions of hidden Akbari markers. Against a model omitting all the qualifying forms together, the full model lost 7.99 natural log units on chromosome 1. It gained 4.30 on chromosome 7 and 0.65 on chromosome 10. These totals sum each person's mean gain over measured targets.

Only two of 35 comparisons cleared the adjusted threshold, both on chromosome 7. **Both also passed in every shuffled run.** Across the 20 controls, 173 of 700 comparisons passed. A donor model can predict shuffled observations better when it allows more partial combinations. We therefore leave the contribution of particular intermediate forms to ancient prediction unresolved. The marker association tests and the observed chromosome strings answer separate questions.

## Reading the evidence

The [copy table](configuration_copies.tsv) spells the alleles at the measured sites in ascending GRCh37 position order. Bases between those sites remain unspecified. In the [compact record](branch_configurations.json), each region's `positions` gives the coordinate list for `base` (original union), `extended` (expanded shared set) and `native` (fuller modern set). Match `base_alleles` to trace a combination across those sets. Each definition gives its identifier, form and two bit strings in A and B marker order. A one means the specified branch allele. Blank counts indicate an unavailable comparison. The compact record also retains each original definition separately, including coldspot status, the paired genotypes, controls and losses. The [marker table](configuration_markers.tsv) gives assay allele order, coverage and the hidden neighbor. The signed scores refer to the first assay allele.

See the [replay instructions](BRANCH_CONFIGURATIONS_REPRODUCE.md) for the pinned inputs, aggregate archive and numerical checks.
