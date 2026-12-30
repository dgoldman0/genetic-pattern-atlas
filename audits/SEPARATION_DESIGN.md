# Does the association between the two private pairs fit one variable pattern?

This follow-up addresses a failure in the [first joint search](OVERLAP_DESIGN.md). The [frozen evaluation](overlap.json) found both groups after 195 of 256 splits and before 198 of 256 mergers. The one-pattern challenge triggered the same search in 166 of 256 histories. Those results informed the question and choice of comparison. Keep them separate from the fresh trials below.

## One additional comparison

In the balanced two-group simulation each family can participate in only one of the two groups. A private pair in either group participates in half the families. When the two private pairs participate independently in one variable group, each still participates half the time, and both participate together one quarter of the time. In both cases the expected correlation from a core member to a private member is 0.24. The expected correlation between private members on opposite sides is zero with exclusive membership and 0.12 with independent participation.

Use the original discovery choice and calibrated joint decision unchanged. Test whether the association across the two private pairs is **below half** their average association with the core. With the [original notation](OVERLAP_DESIGN.md) calculate

```
T = ((L + R) / 4 − X) / sqrt(9 / 8)
```

Require positive T separately in discovery and held-out families and `(2 T_discovery + T_held) / sqrt(5) > 3`. The denominator gives unit variance for independent unit-variance link scores. The threshold is a fixed working requirement. Dependence among links, missingness and unequal attenuation can all change its behavior. The simulated error rates determine whether the comparison works. Use the stored scores in millionths and compare before rounding. There is no fitted parameter or new cutoff search.

Preserve every original proposal. Mark a pair of groups as supported by the stricter test only if the same nomination passes both comparisons. A split or merger already proposed by the supplemented network receives this support only if the two groups on its multiple endpoint side are exactly the two supported groups in that period. Never use the other period to select the groups. Keep unsupported events unresolved.

## Independent evaluation and stopping rule

Generate 256 fresh paired seeds in the `separation` namespace. Use the same four evaluation banks, masks, family partition, disjoint marker blocks, dates, technical and ancestry adjustment, and all fifteen cases of the first evaluation. Use the sparse regime with recorded mean dates. The shared draws, active memberships and assignments are new. Retain the original calibration on the separate first bank. Run the full search in every period. Include one additional sensitivity case with the same marginals in which both private pairs participate in one eighth of families, neither in one eighth, and just one in the remaining three quarters, split equally. Its expected association across private pairs is 0.06. This intermediate case measures how far a conclusion about the specified alternative extends.

The single primary comparison is the reduction in the fraction of five-period histories with any false report under independent participation. Compare the two rules on the same histories. Resample whole seeds with replacement 9,999 times using seed 238766. Require at least a 10 percentage point reduction with a positive lower endpoint of the two-sided 95% percentile interval.

For a useful result also require at most 5% observed histories with any wrong supported group pair in each of the eight ordinary controls, independent participation, balanced branching and balanced fusion. For each balanced direction require exact supported pairs at the event boundary in at least 20% of all histories. Count missed nominations, failed checks and abstentions against recovery. Report losses relative to the first joint rule, supported events with the correct date and all endpoints, and additional supported events. Keep unequal prevalence, equal associations and intermediate participation descriptive. Report individual rate intervals. The decision concerns the specified models. Even a pass cannot establish mutual exclusivity, simultaneity within a period, or ancestry of an empirical pattern.

Freeze this design and code before scoring. Run once, repeat with a different worker count, check the complete ledgers and preserve the earlier calibration and decisions. Stop after this comparison regardless of outcome.
