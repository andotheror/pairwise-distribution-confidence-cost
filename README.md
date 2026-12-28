# The Menu-Size Law for Conditional Distribution Learning

[Paper](main.pdf) | [Paper page](https://andotheror.github.io/p/the-confidence-cost-of-pairwise-distribution-learning.html) | [DOI](https://doi.org/10.5281/zenodo.25704723)

How does the largest allowed menu of labels affect the number of conditional samples needed to learn a discrete distribution?

For n labels, maximum menu size k and total variation error ε, the optimal adaptive query count is of order (n + (n/k) log(1/δ))/ε² at failure probability δ. A single random walk achieves this rate by repeatedly drawing a winner from a menu containing its current label. Fixing all queries in advance replaces the factor n/k in the confidence term by its square. With only pairwise comparisons, a doubly logarithmic number of batches suffices for nearly linear cost at fixed accuracy and confidence.

Keywords: conditional sampling, distribution learning, pairwise comparisons, confidence bounds, adaptive queries

[Supplementary material](supplement.zip)

[First release](main_old_2026-07-30.pdf) | [First supplement](supplement_old_2026-07-30.pdf)
