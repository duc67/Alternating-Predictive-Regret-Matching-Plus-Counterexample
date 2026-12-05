This repository gives a finite two-player zero-sum game in which the average, best, and last iterates of alternating predictive regret matching+ (Alt-PRM+) all fail to approach Nash equilibrium. This counterexample accompanies our work [*On the Convergence of Alternating Regret Matching Algorithms*](https://arxiv.org/abs/2611.02521) (further discussion about this will be included in a future manuscript). 

To construct the full payoff matrix from the $40 \times 40$ core matrix with rational entries in `core40.csv`, keep each of the first 9 rows once, take $2^{147}$ copies of each remaining row, and apply the same rule to the columns. When both players initialize with zero regrets and uniform strategies, the block of iterates from 4 through 28 repeats indefinitely. The script `verify.py` computes both gaps as exact rational numbers and certifies that they are strictly positive. For readability, we report their values rounded to ten significant figures.

$$
\lim_{T\to\infty} Gap \left(\bar{\mathbf{x}}^{(T)},\bar{\mathbf{y}}^{(T)}\right) \approx 6.991807814 \times10^{-20} > 0, \quad \inf_{t\ge1} Gap\left(\mathbf{x}^{(t)},\mathbf{y}^{(t)}\right) \approx 1.563610726 \times10^{-6} > 0.
$$

This counterexample resolves the average- and last-iterate convergence questions for Alt-PRM+ raised by [*Last-iterate Convergence in Extensive-Form Games*](https://arxiv.org/abs/2106.14326) (Lee et al., 2021) and [*Last-Iterate Convergence Properties of Regret-Matching Algorithms in Games*](https://arxiv.org/abs/2311.00676) (Cai et al., 2025). It also rules out best-iterate convergence.

### References

1. Anh Duc Nguyen, Ioannis Anagnostides, Brian Hu Zhang, and Tuomas Sandholm (2026). [*On the Convergence of Alternating Regret Matching Algorithms*](https://arxiv.org/abs/2611.02521). arXiv:2611.02521.
2. Chung-Wei Lee, Christian Kroer, and Haipeng Luo (2021). [*Last-iterate Convergence in Extensive-Form Games*](https://arxiv.org/abs/2106.14326). Conference on Neural Information Processing Systems (NeurIPS). 
3. Yang Cai, Gabriele Farina, Julien Grand-Clément, Christian Kroer, Chung-Wei Lee, Haipeng Luo, and Weiqiang Zheng (2025). [*Last-Iterate Convergence Properties of Regret-Matching Algorithms in Games*](https://arxiv.org/abs/2311.00676). International Conference on Learning Representations (ICLR).
