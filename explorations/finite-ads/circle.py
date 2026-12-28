"""Synthetic checks for CIRCLE.md. Run with Python, NumPy and SciPy."""
from math import acos, asin, ceil, comb, cos, exp, floor, log, log1p, pi, sin, sqrt

import numpy as np
from scipy.optimize import linprog

MASS, CUT, TIME = 1.0, 0.5, 2.0
assert TIME * CUT <= pi


def modes(radius, beta, time):
    # Direct projective probabilities from the two complex meter amplitudes.
    cap = floor(radius * sqrt(CUT * (2 * MASS + CUT)))
    levels = np.arange(-cap, cap + 1)
    gaps = np.hypot(MASS, levels / radius) - MASS
    weights = np.exp(-beta * gaps)
    minus = (1 - np.exp(-1j * gaps * time)) / 2
    return float(np.average(abs(minus) ** 2, weights=weights))


def first(radius, beta, time):
    gap = sqrt(MASS**2 + radius**-2) - MASS
    assert gap <= CUT < sqrt(MASS**2 + 4 / radius**2) - MASS
    return 2 / (exp(beta * gap) + 2) * sin(time * gap / 2) ** 2


def law(n, p):
    return np.array([comb(n, k) * p**k * (1 - p)**(n-k) for k in range(n+1)])


def minimax(n, p):
    # Independent optimisation over randomised tests on all click counts.
    null, alt = law(n, 0), law(n, p)
    fit = linprog(np.r_[np.zeros(n+1), 1],
                  A_ub=[np.r_[null, -1], np.r_[-alt, -1]], b_ub=[0, -1],
                  bounds=(0, 1), method="highs")
    assert fit.success
    return fit.fun


def check():
    assert modes(0.8, 1, TIME) == 0
    for radius in (1, 1.25, 1.5):
        for beta in (0.2, 2, 8):
            p = modes(radius, beta, TIME)
            assert abs(p - first(radius, beta, TIME)) < 1e-14
            ratio = p / modes(radius, beta, TIME/2)
            gap = 4 * acos(sqrt(ratio) / 2) / TIME
            assert abs(1/sqrt(gap*(2*MASS+gap)) - radius) < 1e-12
            n = ceil(log(2) / -log1p(-p))
            assert (1-p)**n <= 0.5 < (1-p)**(n-1)
            for trials in (2, 11, 23):
                miss = (1-p)**trials
                assert abs(minimax(trials, p) - miss/(1+miss)) < 1e-7
            print(f"R={radius:g} beta={beta:g} p={p:.7f} slots={n}")
    for noise in (0, 0.04, 0.2):
        for trials in (5, 50, 200):
            q, r = (noise + (1-2*noise)*modes(x, 1, TIME) for x in (1, 1.5))
            affinity = sum(np.sqrt(law(trials, q)*law(trials, r)))
            assert abs(affinity - cos(asin(sqrt(q))-asin(sqrt(r)))**trials) < 1e-12
    print("Circle, two durations, minimax and noisy affinity checks passed.")


if __name__ == "__main__":
    check()
