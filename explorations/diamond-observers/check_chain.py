"""P22. Compare spin dynamics and an independent free-fermion calculation."""

from itertools import combinations
from math import pi, sin, sqrt

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply


def spin_probabilities(d, time):
    """Full spin basis. Bit zero is site one. Accept an even index sum."""
    n = 2 * d
    size = 1 << n
    rows, cols, hops = [], [], []
    even = np.zeros(size, dtype=bool)
    for state in range(size):
        even[state] = sum(j + 1 for j in range(n) if state >> j & 1) % 2 == 0
        for j in range(1, n):
            if ((state >> (j - 1)) & 3) in (1, 2):
                cols.append(state)
                rows.append(state ^ (3 << (j - 1)))
                hops.append(sqrt(j * (n - j)) / d)
    h = coo_matrix((hops, (rows, cols)), shape=(size, size)).tocsr()

    # Averaging the two cat signs implements each incoherent mixture.
    initial = np.zeros((size, 4))
    left = (1 << d) - 1
    right = left << d
    for col, (s, r) in enumerate(((1, 1), (-1, 1), (1, -1), (-1, -1))):
        initial[[0, left, right, left | right], col] = [1, s, r, s * r]
    final = expm_multiply(-1j * time * h, initial / 2)
    probabilities = np.abs(final) ** 2
    np.testing.assert_allclose(probabilities.sum(axis=0), 1, rtol=0, atol=1e-11)
    pp, mp, pm, mm = probabilities[even].sum(axis=0)
    return np.array([pp, (pp + mp) / 2, (pp + pm) / 2, (pp + mp + pm + mm) / 4])


def orbital_probabilities(d, time):
    """Diagonalise the path. Sum over all even d-particle configurations."""
    sites = np.arange(1, 2 * d)
    energies, v = eigh_tridiagonal(np.zeros(2 * d), np.sqrt(1 - (sites / d - 1) ** 2))
    u = (v * np.exp(-1j * time * energies)) @ v.T
    # The vacuum and full chain are stationary, each with weight 1/4.
    baseline = (1 + int(d % 2 == 0)) / 4
    result = np.full(4, baseline)
    for occupied in combinations(range(2 * d), d):
        if (sum(occupied) + d) % 2:
            continue
        a = np.linalg.det(u[occupied, :d])
        b = np.linalg.det(u[occupied, d:])
        mixture = (abs(a) ** 2 + abs(b) ** 2) / 4
        result[0] += abs(a + b) ** 2 / 4
        result[1:] += mixture
    return result


def main():
    print("d    T/d       spin gap       orbital gap    predicted      dephased gap")
    maxima = np.zeros(3)
    for d in (2, 4, 6):
        for ratio in (0.4, 0.65, pi / 4):
            spin = spin_probabilities(d, ratio * d)
            orbital = orbital_probabilities(d, ratio * d)
            results = np.stack((spin, orbital))
            gaps = np.abs(results[:, ::2] - results[:, 1::2])
            predicted = sin(2 * ratio) ** (d * d) / 4
            errors = [np.max(abs(spin - orbital)), np.max(abs(gaps[:, 0] - predicted)),
                      np.max(gaps[:, 1])]
            maxima = np.maximum(maxima, errors)
            print(f"{d}  {ratio:.6f}  {gaps[0, 0]:.10e}  {gaps[1, 0]:.10e}  "
                  f"{predicted:.10e}  {errors[2]:.2e}")
    print("Max errors (probability disagreement, gap discrepancy, dephased gap):", maxima)
    if not np.all(maxima <= 1e-10):
        raise AssertionError("Check numerical precision before interpreting this discrepancy.")


if __name__ == "__main__":
    main()
