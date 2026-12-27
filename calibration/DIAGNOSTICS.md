# Reading the probabilities after the benchmark

The [primary comparison](outputs/decision.tsv) uses nomination thresholds and mean squared prediction error. After examining the results, two descriptive checks ask what those quantities mean for individual predictions. They use the original trials, fitted cutoffs, held-out markers and transmission checks unchanged. No new method or selection rule follows from these calculations.

- Group predictions by the probability of the more likely allele, in bins of width 0.05 from 0.5 to 1. Report the average stated probability and the actual fraction correct across markers in each bin. Give an exact tie half credit. Tabulate the main historical-mask simulation, the subset without either starting genotype, and each class of family separately. Weight each evaluated marker equally. This differs from the main loss measure, which weights each evaluable search equally.
- In positive empirical-mask trials, group the hidden carrier by the fraction of visible markers observed. Report first place and accepted recovery for the joint model, the pair and pooling. These groups rely on the hidden identity. They cannot set cutoffs for a new search, and they have no directly comparable absent-target trials.

Reconstruct the inputs deterministically and check every contributing search or family loss against the frozen rows. Publish only grouped summaries. Repetition of families, markers and masks precludes interpreting the marker count as independent replication.
