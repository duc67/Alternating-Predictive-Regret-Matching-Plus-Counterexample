This repository gives a finite two-player zero-sum game in which the average, best, and last iterates of alternating predictive regret matching$^+$ (Alt-PRM$^+$) all fail to approach Nash equilibrium. The example accompanies our paper [*On the Convergence of Alternating Regret Matching Algorithms*](https://arxiv.org/abs/2611.02521) (further discussion about this counterexample will be included in a future manuscript). 

To construct the full payoff matrix from the $200 \times 200$ rational core matrix in `core200.csv`, keep each of the first 45 rows once, take $2^{147}$ copies of each remaining row, and apply the same rule to the columns. When both players initialize with zero regrets and uniform strategies, the block of iterates from 4 through 28 repeats indefinitely. The script `verify.py` certifies the following Nash gap bounds using exact rational arithmetic.

$$
\lim_{T\to\infty} Gap \left(\bar{\mathbf{x}}^{(T)},\bar{\mathbf{y}}^{(T)}\right)>6.99\times10^{-20}, \quad \inf_{t\ge1} Gap\left(\mathbf{x}^{(t)},\mathbf{y}^{(t)}\right)>1.56\times10^{-6}.
$$


This counterexample answers in the negative the open questions raised by [*Last-Iterate Convergence Properties of Regret-Matching Algorithms in Games*](https://arxiv.org/abs/2311.00676) about average-, best-, and last-iterate convergence of Alt-PRM$^+$. 

### References

1. Anh Duc Nguyen, Ioannis Anagnostides, Brian Hu Zhang, and Tuomas Sandholm (2026). [*On the Convergence of Alternating Regret Matching Algorithms*](https://arxiv.org/abs/2611.02521). arXiv:2611.02521.
2. Yang Cai, Gabriele Farina, Julien Grand-Clément, Christian Kroer, Chung-Wei Lee, Haipeng Luo, and Weiqiang Zheng (2025). [*Last-Iterate Convergence Properties of Regret-Matching Algorithms in Games*](https://arxiv.org/abs/2311.00676). International Conference on Learning Representations (ICLR).
