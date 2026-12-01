"""Verify the Alt-PRM+ counterexample with exact rational arithmetic."""
import csv
from fractions import Fraction
from pathlib import Path

N = 2**147
COPIES = (1,) * 45 + (N,) * 155
NUM_ACTIONS = sum(COPIES)
UNIFORM = tuple(Fraction(n, NUM_ACTIONS) for n in COPIES)


def matvec(A, x):
    support = [(j, x_j) for j, x_j in enumerate(x) if x_j]
    return tuple(sum(row[j] * x_j for j, x_j in support) for row in A)


def update(r_tilde_t, x_t, u_t):
    """Equations (2)–(4) for PRM+, with x_t aggregated over identical copies."""
    u_dot_x_t = sum(u_i * x_i for u_i, x_i in zip(u_t, x_t))
    instant_regret_t = [u_i - u_dot_x_t for u_i in u_t]
    r_tilde_t_plus_1 = tuple(
        max(0, r_tilde_i + g_i) for r_tilde_i, g_i in zip(r_tilde_t, instant_regret_t)
    )
    r_t_plus_1 = [
        r_tilde_i + g_i for r_tilde_i, g_i in zip(r_tilde_t_plus_1, instant_regret_t)
    ]
    mass = [n * max(0, r_i) for n, r_i in zip(COPIES, r_t_plus_1)]
    total = sum(mass)
    x_t_plus_1 = tuple(Fraction(m, total) for m in mass) if total else UNIFORM
    return r_tilde_t_plus_1, x_t_plus_1


def mean(strategies):
    return tuple(Fraction(sum(values), len(strategies)) for values in zip(*strategies))


def verify():
    with Path(__file__).with_name("core200.csv").open(newline="") as f:
        A = [tuple(map(Fraction, row)) for row in csv.reader(f)]
    if len(A) != len(COPIES) or any(len(row) != len(COPIES) for row in A):
        raise ValueError("Expected a 200-by-200 core.")
    if any(not 0 <= a <= 1 for row in A for a in row):
        raise ValueError("A payoff lies outside [0, 1].")
    neg_AT = [tuple(-a for a in column) for column in zip(*A)]

    zero = (0,) * len(A)
    state = zero, zero, UNIFORM, UNIFORM
    profiles = []
    for t in range(1, 29):
        r_tilde_X_t, r_tilde_Y_t, x_t, y_t_minus_1 = state
        u_Y_t = matvec(neg_AT, x_t)
        r_tilde_Y_t_plus_1, y_t = update(r_tilde_Y_t, y_t_minus_1, u_Y_t)
        u_X_t = matvec(A, y_t)
        r_tilde_X_t_plus_1, x_t_plus_1 = update(r_tilde_X_t, x_t, u_X_t)
        profiles.append((x_t, y_t))  # Output of Algorithm 2 at iterate t.
        if max(u_X_t) + max(u_Y_t) <= Fraction("1.56e-6"):
            raise ValueError(f"The gap bound fails at iterate {t}.")
        state = r_tilde_X_t_plus_1, r_tilde_Y_t_plus_1, x_t_plus_1, y_t
        if t == 3:
            state_after_3 = state

    if state != state_after_3:
        raise ValueError("The states after iterates 3 and 28 differ.")
    xs, ys = zip(*profiles[3:])  # Iterates 4 through 28 repeat.
    delta = max(matvec(A, mean(ys))) + max(matvec(neg_AT, mean(xs)))
    if delta <= Fraction("6.99e-20"):
        raise ValueError("The limiting average-iterate gap violates the bound.")
    return delta


if __name__ == "__main__":
    delta = verify()
    print("State repeats after iterates 3 and 28. Every iterate gap exceeds 1.56e-6.")
    print(f"Limiting average-iterate gap = {float(delta):.12g} (rounded).")
