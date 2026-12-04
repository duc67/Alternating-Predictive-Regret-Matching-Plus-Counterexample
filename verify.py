"""Verify the Alt-PRM+ counterexample with exact rational arithmetic."""
import argparse
import csv
from fractions import Fraction
from pathlib import Path

N = 2**147


def matvec(A, x):
    support = [(j, x_j) for j, x_j in enumerate(x) if x_j]
    return tuple(sum(row[j] * x_j for j, x_j in support) for row in A)


def update(r_tilde_t, x_t, u_t, copies, uniform):
    """Equations (2)–(4) for PRM+, with x_t aggregated over identical copies."""
    u_dot_x_t = sum(u_i * x_i for u_i, x_i in zip(u_t, x_t))
    instant_regret_t = [u_i - u_dot_x_t for u_i in u_t]
    r_tilde_t_plus_1 = tuple(
        max(0, r_tilde_i + g_i) for r_tilde_i, g_i in zip(r_tilde_t, instant_regret_t)
    )
    r_t_plus_1 = [
        r_tilde_i + g_i for r_tilde_i, g_i in zip(r_tilde_t_plus_1, instant_regret_t)
    ]
    mass = [n * max(0, r_i) for n, r_i in zip(copies, r_t_plus_1)]
    total = sum(mass)
    x_t_plus_1 = tuple(Fraction(m, total) for m in mass) if total else uniform
    return r_tilde_t_plus_1, x_t_plus_1


def mean(strategies):
    return tuple(Fraction(sum(values), len(strategies)) for values in zip(*strategies))


def verify(core_size=40):
    singletons = {40: 9, 200: 45}[core_size]
    copies = (1,) * singletons + (N,) * (core_size - singletons)
    num_actions = sum(copies)
    uniform = tuple(Fraction(n, num_actions) for n in copies)
    with Path(__file__).with_name(f"core{core_size}.csv").open(newline="") as f:
        A = [tuple(map(Fraction, row)) for row in csv.reader(f)]
    if len(A) != core_size or any(len(row) != core_size for row in A):
        raise ValueError(f"Expected a {core_size}-by-{core_size} core.")
    neg_AT = [tuple(-a for a in column) for column in zip(*A)]

    zero = (0,) * len(A)
    state = zero, zero, uniform, uniform
    profiles = []
    gaps = []
    for t in range(1, 29):
        r_tilde_X_t, r_tilde_Y_t, x_t, y_t_minus_1 = state
        u_Y_t = matvec(neg_AT, x_t)
        r_tilde_Y_t_plus_1, y_t = update(r_tilde_Y_t, y_t_minus_1, u_Y_t, copies, uniform)
        u_X_t = matvec(A, y_t)
        r_tilde_X_t_plus_1, x_t_plus_1 = update(r_tilde_X_t, x_t, u_X_t, copies, uniform)
        profiles.append((x_t, y_t))
        gaps.append(max(u_X_t) + max(u_Y_t))
        state = r_tilde_X_t_plus_1, r_tilde_Y_t_plus_1, x_t_plus_1, y_t
        if t == 3:
            state_after_3 = state

    if state != state_after_3:
        raise ValueError("The states after iterates 3 and 28 differ.")
    xs, ys = zip(*profiles[3:])  # Iterates 4 through 28 repeat.
    average_gap = max(matvec(A, mean(ys))) + max(matvec(neg_AT, mean(xs)))
    return min(gaps), average_gap


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", type=int, choices=(40, 200), default=40)
    iterate_gap, average_gap = verify(parser.parse_args().core)
    print(f"Infimum of the iterate gap = {iterate_gap}")
    print(f"Limiting average-iterate gap = {average_gap}")
