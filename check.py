#!/usr/bin/env python3
"""Usage: python3 check.py core36.hex (standard library only, entries per copy)."""
from fractions import Fraction as Q
from pathlib import Path
import sys

def check(test, claim):
    if not test:
        sys.exit("FAILED: " + claim)
    print("OK:", claim)

def rational(entry):
    p, q = entry.split("/")
    return Q(int(p, 16), int(q, 16))

A = [[rational(v) for v in line.split(",")] for line in Path(sys.argv[1]).read_text().splitlines()]
copies = [1]*6 + [2**410]*30
K = len(copies)
check(len(A) == K and all(len(r) == K for r in A), "36 by 36 core")
check(all(abs(a) <= 1 for r in A for a in r), "payoffs in [-1,1]")
B = [[-a for a in col] for col in zip(*A)]
uniform = [Q(1, sum(copies))]*K

def mean(p, u):
    return sum((n*x*a for n, x, a in zip(copies, p, u) if x), Q(0))

def utility(M, p):
    return [mean(p, r) for r in M]

def update(regret, p, u):
    value = mean(p, u)
    gain = [a - value for a in u]
    regret = [max(Q(0), r + g) for r, g in zip(regret, gain)]  # (3)
    prediction = [r + g for r, g in zip(regret, gain)]        # (4)
    positive = [max(Q(0), r) for r in prediction]
    total = sum(n*r for n, r in zip(copies, positive))
    strategy = [r/total for r in positive] if total else uniform  # (2)
    return regret, prediction, strategy

x = y = uniform
rx = ry = px = ux = [Q(0)]*K
states, X, Y, gaps, changes = {}, {}, {}, {}, {}
for t in range(1, 32):                                       # Algorithm 2
    uy = utility(B, x)
    ry, py, y = update(ry, y, uy)
    previous_ux, ux = ux, utility(A, y)
    X[t], Y[t], gaps[t] = x, y, max(ux) + max(uy)
    rx, next_px, next_x = update(rx, x, ux)
    # The column's utility prediction and observation are both uy.
    states[t] = (x, y, rx, px, previous_ux, ux, ry, py, uy)
    changes[t] = mean(next_x, ux) - mean(x, ux)
    px, x = next_px, next_x

period = range(4, 31)
check(states[4] == states[31], "full state returns after 27 iterations")
check(all(states[4] != states[t] for t in range(5, 31)), "least period 27")
check(all(X[4] != X[t] for t in range(5, 31)), "nonconstant output profiles")

def average(P):
    return [sum(P[t][i] for t in period)/27 for i in range(K)]

gap = max(utility(A, average(Y))) + max(utility(B, average(X)))
check(sum(changes[t] for t in range(5, 32)) == -27*gap < 0, "Remark 7.4: row improvements at 5 through 31 sum to -27 times the limiting gap")
check(gap > Q(183, 10**44), "gap of period averages > 1.83e-42")
check(min(gaps[t] for t in range(1, 31)) > Q(150, 10**21), "every output gap > 1.50e-19")
