# The Menu-Size Law for Conditional Distribution Learning

[Paper](main.pdf) | [Paper page](https://mltheory.dev/p/the-confidence-cost-of-pairwise-distribution-learning.html) | [DOI](https://doi.org/10.5281/zenodo.25830351)

A conditional query selects a menu of labels and returns a draw from the unknown distribution restricted to that menu. We determine exactly how the largest available menu controls the complexity of learning the whole labeled distribution. For a distribution on n labels, total-variation accuracy ε, failure probability δ, and menus of size at most k, the minimax query complexity is of order (n + (n/k) log(1/δ))/ε² for 2 ≤ k ≤ n. Thus menu size interpolates sharply between pairwise access, whose confidence cost is multiplicative in n, and ordinary sampling, whose confidence cost is additive. We use the occupation measure of one trajectory of a k-winner Markov chain. A Green-function bound for pairs and a data-processing inequality for larger menus give mean error O(√(n/T)) after T queries. Refreshing from stationarity with probability (k−1)/(n−1) yields the confidence term. If all menus are fixed in advance, the multiplier of log(1/δ) increases from n/k to (n/k)². With two batches the fixed-accuracy, fixed-confidence complexity is of order n + n^(4/3)/k² up to logarithms. Three batches of pairs suffice for O(n log³(2n/(εδ))/ε²) calls. Thus three batches are necessary and sufficient for nearly linear pairwise learning at fixed accuracy and confidence.

Keywords: conditional sampling, distribution learning, pairwise comparisons, confidence bounds, adaptive queries

[Supplementary material](supplement.zip)

[First release](main_old_2026-07-30.pdf) | [First supplement](supplement_old_2026-07-30.pdf)
