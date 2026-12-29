This repository gives a finite two-player zero-sum game in which the average, best, and last iterates of alternating predictive regret matching+ (Alt-PRM+) all fail to approach Nash equilibrium. This is the counterexample in Theorem 7.3 of our paper [*On the Convergence of Alternating Regret Matching Algorithms*](https://arxiv.org/abs/2611.02521).

To construct the full payoff matrix from the $36 \times 36$ rational matrix in [`core36.hex`](core36.hex), keep each of the first six rows once, take $2^{410}$ identical copies of each remaining row, and apply the same rule to the columns. Each player then has $6 + 30 \cdot 2^{410}$ actions.

When both players start with zero regrets and uniform strategies, the full state at the end of iteration 31 coincides with that at the end of iteration 4. Thus, the 27 strategy profiles from iterations 4 through 30 repeat indefinitely. The uniform averages converge to the mean of these 27 profiles, which is not a Nash equilibrium. The smallest duality gap over all played profiles occurs at iteration 27. We compute both gaps in exact rational arithmetic and report their values rounded to ten significant figures.

$$
\lim_{T \to \infty} \operatorname{Gap}\left(\bar{\mathbf{x}}^{(T)}, \bar{\mathbf{y}}^{(T)}\right) \approx 1.831472972 \times 10^{-42} > 0,
$$

$$
\inf_{t \ge 1} \operatorname{Gap}\left(\mathbf{x}^{(t)}, \mathbf{y}^{(t)}\right) \approx 1.500551444 \times 10^{-19} > 0.
$$

This counterexample resolves the open question of average-iterate convergence for Alt-PRM+ raised by [Cai et al. (2025)](https://arxiv.org/abs/2311.00676). It also shows that the last-iterate convergence observed in experiments by [Lee et al. (2021)](https://arxiv.org/abs/2106.14326) and [Cai et al. (2025)](https://arxiv.org/abs/2311.00676) can fail in general.

To verify Theorem 7.3 and the identity in Remark 7.4, run `python3 check.py core36.hex`. The script [`check.py`](check.py) uses only the core matrix and the Python standard library.

<details>
<summary>Reproduce the construction in Appendix B.1 (optional)</summary>

To regenerate the matrix using [`construct.py`](construct.py) and compare it with `core36.hex`, run the following commands from the repository root with Python 3.9 or later.

```sh
mkdir regenerated
cd regenerated
python3 ../construct.py --search --write
cmp core36.hex ../core36.hex
```

Add `--scan` to repeat the search for the coefficient $2^{66}$ of action 6. If the matrices are identical, `cmp` produces no output.

</details>

### References

1. Anh Duc Nguyen, Ioannis Anagnostides, Brian Hu Zhang, and Tuomas Sandholm (2026). [*On the Convergence of Alternating Regret Matching Algorithms*](https://arxiv.org/abs/2611.02521). arXiv:2611.02521.
2. Chung-Wei Lee, Christian Kroer, and Haipeng Luo (2021). [*Last-Iterate Convergence in Extensive-Form Games*](https://arxiv.org/abs/2106.14326). Conference on Neural Information Processing Systems (NeurIPS).
3. Yang Cai, Gabriele Farina, Julien Grand-Clément, Christian Kroer, Chung-Wei Lee, Haipeng Luo, and Weiqiang Zheng (2025). [*Last-Iterate Convergence Properties of Regret-Matching Algorithms in Games*](https://arxiv.org/abs/2311.00676). International Conference on Learning Representations (ICLR).
