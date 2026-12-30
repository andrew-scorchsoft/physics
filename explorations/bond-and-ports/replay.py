"""P68 independent replay. Run python replay.py with NumPy, SciPy and SymPy."""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import factorial, sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from sympy import Matrix

A, B, T = 4, 5, 5


def graph(length, switch=False):
    m = np.zeros((10 + length, 10 + length), dtype=int)
    for i, j in [(0, 1), (2, 3), (7, 8)]:
        m[i, j] = 1
    for i, neighbours in enumerate(["03", "03", "02", "01", "12", "01"], 4):
        for j in range(4):
            m[i, j] = (str(j) in neighbours) != switch
    for i in range(10, len(m)):
        m[i, A if i == 10 else i - 1] = 1
    return m + m.T


def pair_probability(m, repulsion):
    # Each column is a normalised number state. Move one boson at a time.
    states = list(combinations_with_replacement(range(len(m)), 2))
    index = {p: k for k, p in enumerate(states)}
    edges = [row.nonzero()[0] for row in m]
    rows, cols, values = [], [], []
    for k, (i, j) in enumerate(states):
        if i == j:
            rows.append(k)
            cols.append(k)
            values.append(repulsion)
        moves = [(i, j)] if i == j else [(i, j), (j, i)]
        for src, fixed in moves:
            for dest in edges[src]:
                rows.append(index[tuple(sorted((dest, fixed)))])
                cols.append(k)
                values.append(-sqrt((2 if i == j else 1) * (2 if dest == fixed else 1)))
    h = coo_matrix((values, (rows, cols)), shape=(len(index),) * 2).tocsr()
    assert (h - h.T).nnz == 0
    initial = np.zeros(len(index))
    initial[index[A, A]] = 1
    final = expm_multiply(-1j * T * h, initial)
    assert abs(np.linalg.norm(final) - 1) < 1e-11
    return abs(final[index[B, B]]) ** 2


def exact_interval(m):
    """Propagate integer coefficients of monomials z_i z_j, with no normalising roots."""
    # Count both contributions to z_x d/dz_y, even when i=j.
    states = list(combinations_with_replacement(range(len(m)), 2))
    index = {p: k for k, p in enumerate(states)}
    grid = [row.nonzero()[0] for row in m]
    moves = [[index[tuple(sorted((dest, fixed)))]
              for src, fixed in ((i, j), (j, i)) for dest in grid[src]]
             for i, j in states]
    diag = [index[i, i] for i in range(len(m))]
    v = [0] * len(states)
    v[index[A, A]] = 1
    real = imag = 0
    order = 249
    for k in range(1, order + 1):
        w = [0] * len(v)
        for d in diag:
            w[d] = 4 * v[d]
        for value, dests in zip(v, moves):
            if value:
                for dest in dests:
                    w[dest] -= value
        v = w
        # Accumulate k! times the order-k Taylor polynomial at the target.
        term = (-1)**((k + 1)//2) * T**k * v[index[B, B]]
        real *= k
        imag *= k
        if k % 2:
            imag += term
        else:
            real += term

    squared = Fraction(real*real + imag*imag, factorial(order)**2)
    delta = Fraction((T * 16)**(order + 1), factorial(order + 1))
    error = 2 * delta + delta**2
    return squared - error, squared + error


def check_seed():
    m = Matrix(graph(0))
    # An explicit independent basis. Subtracting the two port equations
    # forces the first value on the tail to vanish in any dark eigenmode.
    p = Matrix.eye(10)
    k = Matrix.hstack(p[:, A], p[:, B], *((m**j)[:, A] for j in range(1, 9)))
    assert k.det() == -4


def controls(m, s):
    n = len(m)
    twice_q = 2 * np.eye(n, dtype=int)
    twice_q[:4, :4] = 1 - twice_q[:4, :4]
    assert np.array_equal(twice_q @ twice_q, 4 * np.eye(n, dtype=int))
    assert np.array_equal(twice_q @ m, s @ twice_q)
    assert max(m.sum(axis=1)) == 6 and max(s.sum(axis=1)) == 5
    for g in [m, s]:
        leaves = np.pad(g, ((0, 2), (0, 2)))
        leaves[A, -2:] = leaves[-2:, A] = 1
        dark = np.zeros(n + 2, dtype=int)
        dark[-2:] = [1, -1]
        assert not (leaves @ dark).any() and dark[A] == dark[B] == 0


def run():
    check_seed()
    for length in [24, 124]:
        m, s = graph(length), graph(length, True)
        controls(m, s)
        bounds = []
        p = []
        free = []
        for g in [m, s]:
            p.append(pair_probability(g, 4))
            low, high = exact_interval(g)
            bounds.append((low, high))
            estimate = Fraction(float(p[-1]))
            assert max(abs(estimate - low), abs(estimate - high)) < Fraction(1, 10**8)
            free.append(pair_probability(g, 0))
            pulse = expm_multiply(1j * T * g, np.eye(len(g))[:, A])[B]
            assert abs(free[-1] - abs(pulse)**4) < 1e-9
            labels = np.arange(len(g))
            labels[[0, 3, 6, -1]] = [3, 6, len(g) - 1, 0]
            relabelled = g[np.ix_(labels, labels)]
            assert abs(pair_probability(relabelled, 4) - p[-1]) < 1e-9
        print(f"L={length}, U=4 {p[0]:.14f} {p[1]:.14f}, gap {abs(p[1]-p[0]):.14f}")
        print(f"L={length}, U=0 {free[0]:.14f} {free[1]:.14f}")
        guaranteed = bounds[0][0] - bounds[1][1]
        assert guaranteed > Fraction(997, 10000)
        assert abs(free[1] - free[0]) < 1e-9
        assert abs(p[1] - p[0]) > 0.005
        print(f"L={length}, guaranteed difference > 0.0997")


if __name__ == "__main__":
    run()
