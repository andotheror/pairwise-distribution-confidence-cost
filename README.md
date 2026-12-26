# The Menu-Size Law for Conditional Distribution Learning

[Paper](main.pdf) | [Paper page](https://andotheror.github.io/p/the-confidence-cost-of-pairwise-distribution-learning.html) | [DOI](https://doi.org/10.5281/zenodo.25627440) | [Supplement](supplement.pdf)

How does limiting the size of a conditional sampling query affect distribution learning in total variation?

The minimax confidence cost interpolates between pairwise comparisons and unrestricted sampling. A Markov chain with the target stationary law achieves the menu-size dependence. Each query returns one label drawn conditionally from a subset chosen by the learner. For n labels and menus of size at most k, the coefficient of the logarithmic confidence term scales as n/k for adaptive queries and as its square when all queries are fixed in advance. The paper also characterizes the minimum number of distinct menus needed to achieve these rates, including for distributions with zero probabilities.

Keywords: conditional sampling, distribution learning, pairwise queries, menu size
