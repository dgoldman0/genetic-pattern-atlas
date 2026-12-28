# Does the pattern continue on the left or the right?

A person can match the same group on adjoining stretches for different reasons. How often can the [two-copy search](../copies/README.md) detect sharing on a neighboring stretch? Given that sharing, can it tell which copy continues? Does the copy favored in the center help predict a child's withheld observations on either side?

The center is the 16-centimorgan (cM) search interval. Assess the 8 cM immediately to the left and the 8 cM immediately to the right independently, using half-open intervals in increasing map order. Leave the boundary within a span unspecified. These choices precede scoring the extensions. The central rankings and earlier [pairing experiment](../flanks/README.md) are known. Nomination used existing interval reports that may extend beyond the center. Historical predictions are conditional checks in these selected cases.

## Evidence available at each step

Use the [frozen two-copy model](../copies/DESIGN.md) at commit `97e04ae2357d84baa957497aa768a5ab4ce01ff3`, its [public inputs](../carriers/inputs.tsv) and its original identity, allele and map conventions. Require the checksums of the scorer, plan, [search archive](../copies/evidence/archives.tsv), markers, roster and packed array. Recompute every center for the 143 searches with the parent withheld, checking the target rank, score and outside maximum. Retain all children irrespective of rank. The original target and candidates remain outside the contributor fit.

At the center, condition on a candidate carrying a copy. Normalize its two-copy score contributions over every contributor partition and transmitted copy. Freeze these weights for both sides. A weak center can leave the two copies equally likely. Each side requires ten informative candidate draws overlapping at least one contributor there and ten in the center. Count an unsupported span as an abstention. Never combine evidence from the two sides or let neighboring observations change the center.

On one side compute the candidate's likelihood ratio against background for each partition and copy, using only contributor observations from that side to estimate its alleles. Retain the original tempering and caps. Average the ratios with the frozen center weights to give S. Reverse the candidate's copy within each partition before averaging to give O. The same contributor partition applies under both hypotheses. The following thresholds are proposed score cutoffs. Their reliability is a measurement target.

* Report evidence for sharing with either copy when (S + O)/2 ≥ 9. Otherwise leave the extension open.
* Among those calls, indicate the same copy when S ≥ 9(1 + O), or the other copy when O ≥ 9(1 + S). Otherwise report sharing with the copy unresolved.

For each historical child also retain the center and replace the side with the reserved donor's record. Repeat scoring across the whole outside pool, using each person's own center weights. Count searches with at least one outside candidate above the frozen two-copy cutoff in the center and supporting the same copy on a neighboring span. Count the two sides together once per search for this check. Compare with the original center-only count and report ineligible comparisons. An outside nomination supplies no truth label.

## Known paths and a concealed break

Use the [phased inputs](../flanks/inputs.tsv) and [array digests](../calibration/evidence/panel/arrays.tsv) from the public 1000 Genomes Phase 3 hapROH GRCh37 panel. Center a 32 cM window at the integer midpoint of each [mapped autosome](../calibration/evidence/panel/alignment.tsv). Use aligned transversions matched to the historical map by position with the same physical exclusions. For alternate allele count a in the 80 reference copies use mean p = (a+0.5)/81 and variance p(1−p)(0.015+0.985/82). Apply the rare cap below 5% minor frequency. The frequency donors are separate from the phased donors.

Use 12 repetitions on each of 22 autosomes for CHB, FIN, GIH and LWK, with seed [90801, population index starting at zero, chromosome, repetition starting at zero]. In each trial select five different observation masks from the 2,238 original reference profiles. Only missingness transfers. Take one phased copy from each of nine different donors. Two contributors carry X, two carry Y, and the target carries X at the center. Give each person a different background copy. Sample one allele at each marker and flip it with probability 0.005. Fix the masks, backgrounds, allele draws and flips across the following matched sides.

| Side | What changes beyond the center |
|---|---|
| Same | The target continues on X. |
| Other | The target switches to Y. |
| Absent | A separate donor supplies the target's entire side. |
| Half | X continues for the inner 4 cM and a separate donor supplies the outer 4 cM. |
| Replacement | A new donor supplies the same side to both X contributors and the target. The group recurs even though the original phased donor has changed for all three people. |

Count all 2,112 sides from 1,056 trials per condition, including unsupported sides. Resample whole chromosomes 4,000 times (seed 90803) for descriptive 95% percentile intervals on the fractions called. Donors and panels recur. The primary decisions use the pooled rates, with sides also reported separately.

1. Detect coarse sharing in at least 25% of both continuing and switched sides, with at most 5% called in the absent condition.
2. Conditional on passing that test, correctly identify the copy in at least 10% of all sides in each of the two sharing conditions. Allow at most 10% mistakes among resolved copies in each.
3. To interpret a same-copy call as evidence of uninterrupted donor origin, require at most 5% such calls under shared replacement as well as success above. Report half-span calls as a sensitivity check. The shared replacement preserves local membership, so the model may lack information to distinguish it from genuine continuation.

## Historical predictions and stopping rule

Before revealing any of the child's draws on a side, predict the probability of a one at each overlapping marker. Average the contributor-based predictions using the frozen center weights. Mix equally with the corresponding background prediction to allow sharing to stop. The reset comparator uses the same mixture and partitions but assigns equal probability to both candidate copies within each partition. A second comparator uses background alone. All three forecasts use the same contributors and reference frequencies. The child's side is used for scoring these predictions and the separate descriptive extension counts.

Average squared probability error across eligible draws on both sides within child and then equally across children. Report supported children and groups, scored draws, improvements and losses, and paired percentile intervals from 4,000 resamples of whole connected groups (seed 90802). Require 60 children, 12 groups and 15 children outside the largest cohort, else leave the comparison unresolved. For each baseline require 0.1% relative improvement, a positive lower 95% bound and a positive estimate outside the largest cohort. Evidence for a useful copy assignment in historical prediction requires both comparisons. Report each side, low-density groups, children without recorded contributor links and children passing the central cutoff as descriptive subsets.

Run once with four workers and repeat with two. Require identical anonymous archives, summaries and decisions, then stop. Keep further investigations separate. A successful prediction can show that membership persists across a coarse span. It cannot identify a historical crossover or certify a continuous ancestral segment.
