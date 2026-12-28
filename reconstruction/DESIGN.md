# Can two contributors fill a gap in a parent's DNA?

If two people share different copies with a parent, combining their alleles equally can obscure which copy the parent passed on. If both people share the same copy, combining their observations can help fill gaps in that copy. Can we distinguish these possibilities well enough to predict a child's recorded allele where the parent has no observation?

This pilot tests the [pattern design](../DESIGN.md) on public historical observations. The interval and coverage census preceded this protocol. We chose the design after inspecting the earlier studies and the census, before fitting or scoring this model. It tests prediction in selected families. The source studies used some of these people's DNA to identify relatives and nominate intervals. Even a successful prediction would leave historical copy identity and the boundaries of sharing open.

## Which observations can test a prediction?

Use the [original network's regional candidates](https://github.com/dgoldman0/genetic-networks/tree/54269ddeeae25526fe0505a2d7bea7450c0b0098) and the [historical searches](../tracking/BLIND.md). Match the original pair, reference, selected span and standard GRCh37 map. Use the search's owning cohort, ignoring ranks, predicted locations and scores. Within these pairs, count groups with at least 8 centimorgans (cM) in common across every pair. Compare selected windows with all candidates. A common interval supplies a place to test. The original screen and repeat selections supply no further likelihood terms.

Take triples free of reservations, review flags and identity holds. Require at least 24 cM in common. One member must be the recorded parent of a fourth person outside the triple with known direction and the same eligibility. Exclude either additional contributor if linked as parent, child or full sibling of the test child or of another known parent. Missing relationships remain unknown. For each child choose the widest common interval using only contributor intervals. Break ties by chromosome, start, then sorted identifiers (parent first). Use the middle 24 cM, divided into 24 left-closed, right-open blocks of 1 cM. Keep the central 8 cM hidden in the child. Each flank has 8 cM.

Match all four people to primary Study 63 assays by genetic and master identifier and owning cohort. Drop any child who contributes to any of the matched triples, without reselecting. Expect 83 children in 36 families connected by parent–child and full-sibling links. Joining those links to the 2,578 benchmark pairs with candidate records gives 18 larger connected groups. Remove everyone in the groups identified by the preliminary 131 choices from the frequency reference, including anyone subsequently excluded. No test child supplies any reconstruction or frequency estimate.

Use autosomal transversions on the Study 63 map, excluding chromosome 6 at 25–35 Mb and chromosome 8 at 7–13 Mb inclusive. Estimate the first allele frequency in the remaining primary profiles of the same cohort, adding half an observation to each allele. Require ten observed reference profiles and a frequency from 0.05 through 0.95. Count the exclusions. Score every retained central marker observed in the child, missing in the parent and observed in either contributor. The prefilter census gives 8,469 such observations before the frequency screen. Require at least 20 eligible child observations with any observed contributor (including the parent) on each flank and 20 scorable central markers per child. A failure abstains for all methods. Count zero-coverage markers and unsupported children separately.

**Census correction before scoring.** The first enumeration omitted people who appeared only as the second member of sorted pairs. Counting both endpoints revised the expected sample from 73 children to 83. An independent enumeration checked the group counts at both lengths. The same eligibility, outcome, control and decision rules apply throughout.

## How the predictions differ

Use a single random allele per recorded marker. A dosage of one contributes the average over both draws, including when computing loss. Each founder allele has the cohort frequency after correcting for the assumed 2% symmetric observation error. Treat different founder labels as independent at a marker. Distinct markers enter a composite likelihood. No child observations enter this fit.

Enumerate the 16 ways in which three people can share copies, up to exchange of homologs within a person and relabeling of founder alleles. Require two distinct founder labels per person. Give 90% prior mass uniformly to the nine configurations without a fully shared pair and 10% uniformly to the other seven. These include no sharing, partial connections, the star and the triangle. In each block sum log likelihood ratios relative to no sharing, multiply by one quarter and clip to ±6. Across each boundary keep the configuration with probability 0.96, otherwise redraw from the prior. Integrate the configurations by forward and backward passes. Conditional on each configuration, estimate both parental allele probabilities at each marker by integrating the founder genotypes. Keep this reconstruction fixed.

Only then use the child's flanks. Within each uninterrupted run of a configuration, start the transmitted copy with equal odds. Switch with probability (1 − exp(−0.02)) / 2 per block. A change of configuration resets orientation. Temper and clip the child's block log likelihood ratio between copies as above. Average the transmission probabilities over the frozen distribution of runs. Predict a child's draw as an equal mixture of the estimated transmission and an independent draw from the other parent, allowing for observation error. The test concerns a recorded draw. Only simulations reveal the actual transmission.

| Comparison | Information used |
|---|---|
| Single contributor | Fit the same model with each contributor separately, marginalizing the configuration prior to zero, one or two shared copies. Choose the person covering more of the parent's missing central markers after the reference filter, without the child's observations. Break ties by identifier. |
| Equal pooling | Average the two single-contributor predictions equally wherever both people have observations. Use the available prediction elsewhere. This permits both sources to use the flanks. |
| Population | Use the smoothed cohort frequency alone. |
| Additional checks | Average available observations directly with the attenuation expected for one shared copy. Also rerun the joint prediction with equal transmission odds throughout. |

## Decision and error budget

Use mean squared probability error (Brier score), averaging within a child, then equally across supported children. Record the number improved, worse and tied against each alternative. Report confidence and observed agreement in bins bounded by 50%, 60%, 70%, 80%, 90% and 100%, with half credit for tied choices.

Require at least 60 supported children across at least 12 connected groups. For **each** of the first three comparisons require at least 1% relative reduction in error, a positive lower bound from a paired 95% percentile interval and a positive reduction outside the Carpathian migration cohort. Resample entire connected groups with replacement 4,000 times using NumPy's default generator and seed 90301, keeping the child weighting. Treat a missing comparison, fewer than ten supported children outside that cohort or insufficient overall support as unresolved. Require all three comparisons to pass. These conditional intervals describe sensitivity to the groups in this sample. The thresholds are pilot choices. There is no carrier search or false discovery estimate.

## Controls and stopping rule

Use the identical selected regions, frequency estimates, observation masks, contributor choice, filters and prediction procedure for four independent draws per child in each of six simulations. Use seed sequence [90302, zero-based child index, scenario index, replicate index] in the order below. Simulate independent founder alleles at each marker with 2% observation error. Sample one allele for each person. Give the child an independent second copy. Choose the transmitted homolog at random initially and switch at the modeled block probability except for the forced switch below.

1. All three share a single copy (star).
2. Every pair shares a different copy (triangle).
3. The two contributors share opposite parental copies and have independent other copies.
4. A star loses the second contributor for the last 1 cM of the hidden region and the remaining right flank.
5. Opposite copies with exactly one transmission switch halfway through the hidden region.
6. Neither contributor shares any copy with anyone else. The child still inherits from the parent.

Report errors for both the simulated child draw and the true transmitted allele. Report the posterior mass on the true configuration and the distinction between star and triangle. Require improvement over population for the true transmission in the star and triangle separately, and at most 1% relative excess child error over population in the unrelated control. Keep these safeguards separate from the historical comparisons. These controls condition on the observed nominations and missingness. They do not simulate the original candidate screen, linkage disequilibrium or ancient damage.

Run the fixed schedule once and repeat with a different worker count. Require identical retained records. Stop after this comparison. Keep any further model development and follow-up scoring separate.
