# The Menu-Size Law for Conditional Distribution Learning

[Paper](main.pdf) | [Paper page](https://andotheror.github.io/p/the-confidence-cost-of-pairwise-distribution-learning.html) | [DOI](https://doi.org/10.5281/zenodo.25695479)

How many conditional samples are needed to learn a distribution when each query can offer only a limited menu of labels?

Each response is a draw from the target distribution restricted to the selected menu. For n labels, menu size at most k, total variation error ε and failure probability δ, adaptive query complexity is of order (n + (n/k) log(1/δ))/ε². A Markov chain that repeatedly updates the current label achieves the optimal confidence cost. Fixing all queries before observing any responses replaces n/k by its square in the confidence term. We also determine how large a library of menus is necessary and characterize the power of two batches up to logarithmic factors at fixed accuracy and confidence.

Keywords: conditional sampling, pairwise comparisons, distribution learning, minimax query complexity, adaptive experiments

[Supplementary material](supplement.zip)

[First release](main_old_2026-07-30.pdf) | [First supplement](supplement_old_2026-07-30.pdf)
