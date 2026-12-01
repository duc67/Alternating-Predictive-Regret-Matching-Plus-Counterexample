This repository gives a finite two-player zero-sum game in which the average, best, and last iterates of alternating predictive regret matching⁺ (Alt-PRM⁺) all fail to approach Nash equilibrium. The example is part of the paper [*On the Convergence of Alternating Regret Matching Algorithms*](https://arxiv.org/abs/2611.02521). Further discussion on this example in future manuscript. 

To construct the payoff matrix from the $200 \times 200$ rational core in `core200.csv`, keep each of the first 45 rows once, take $2^{147}$ copies of each remaining row, and apply the same rule to the columns. Starting from zero regrets and uniform play, iterates 4 through 28 repeat, and `verify.py` certifies the following Nash gap bounds in exact arithmetic.

$$
\lim_{T\to\infty}\operatorname{Gap}\!\left(\bar{\mathbf{x}}^{(T)},\bar{\mathbf{y}}^{(T)}\right)>6.99\times10^{-20}, \inf_{t\ge1}\operatorname{Gap}\!\left(\mathbf{x}^{(t)},\mathbf{y}^{(t)}\right)>1.56\times10^{-6}.
$$
