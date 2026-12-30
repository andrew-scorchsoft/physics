"""Independent synthetic checks of P62. Run with Python, NumPy and SciPy."""

from itertools import product
from math import pi, sin

import numpy as np
from scipy.linalg import expm

I, X, Y, Z = np.array([
    [[1, 0], [0, 1]], [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]], [[1, 0], [0, -1]],
])
AXES = (X, Y, Z)
A = [np.kron(q, np.eye(4)) for q in AXES]
SINGLET = np.array([0, 1, -1, 0]) / np.sqrt(2)
P = np.kron(I, np.outer(SINGLET, SINGLET))
# Exchange the A and B row indices of the identity, in A,B,C order.
SWAP_AB = np.eye(8).reshape((2,) * 6).swapaxes(0, 1).reshape(8, 8)


def spans(theta):
    w = expm(-1j * theta * SWAP_AB)
    h = 1e5 * (np.eye(8) - w @ P @ w.conj().T)
    one = h + A[2] / 2
    two = (np.kron(h, np.eye(8)) + np.kron(np.eye(8), h)
           + (np.kron(A[0], A[0]) + np.kron(A[1], A[1])) / 2)
    widths = []
    for matrix, band in ((one, 2), (two, 4)):
        levels = np.linalg.eigvalsh(matrix)
        assert levels[band] - levels[band - 1] > 99990
        widths.append(levels[band - 1] - levels[0])
    return np.array(widths)


def test_spectra():
    base = spans(pi / 4)
    print("Reference spans", *base)
    for u in (0.025, -0.04, 0.11):
        ratios = spans(pi / 4 + u / 2) / base
        target = np.array([1 - sin(u), (1 - sin(u)) ** 2])
        residuals = abs(ratios - target)
        print(f"u={u:+.3f}   single {ratios[0]:.10f}   pair {ratios[1]:.10f}"
              f"   absolute errors {residuals[0]:.3g} {residuals[1]:.3g}"
              f"   pair error if linear {abs(ratios[1]-target[0]):.6f}")
        assert max(residuals) <= 0.0003
        # Negative controls. Neither flat spans nor a shared linear rate fit.
        assert min(abs(ratios - 1)) > 0.0003
        assert abs(ratios[1] - target[0]) > 0.0003


def local_loss(occupied):
    """Directly average Pauli transfer over tested axes and error labels."""
    def strings(factors):
        for qs in product(*factors):
            yield qs[0] if len(qs) == 1 else np.kron(*qs)

    qs = list(strings([AXES] * len(occupied)))
    ps = list(strings([AXES if flag else (I,) for flag in occupied]))
    losses = [1 - np.trace(q @ p @ q @ p).real / len(q)
              for q in qs for p in ps]
    return np.mean(losses)


def test_shapes():
    # Translating a support permutes the terms of each spatial average.
    # Count edges with an endpoint in the 4x4 window, including all boundary
    # crossings. Other edges and sites contribute zero loss on this torus.
    L = 19
    window = list(product(range(4), repeat=2))
    outside = len(window)
    number = {site: index for index, site in enumerate(window)}
    edges = []
    for i, j in product(range(L), repeat=2):
        a = number.get((i, j), outside)
        for neighbour in (((i + 1) % L, j), (i, (j + 1) % L)):
            b = number.get(neighbour, outside)
            if (a, b) != (outside, outside):
                edges.append((a, b))
    assert len(edges) == 40
    codes = np.arange(1, 1 << 16)[:, None]
    # Bit 16 is zero in every row. Use it for sites outside the window.
    bits = ((codes >> np.arange(17)) & 1).astype(np.uint8)
    sizes = bits.sum(axis=1)
    sites = np.array([local_loss([i]) for i in range(2)])
    bonds = np.array([[local_loss([i, j]) for j in range(2)] for i in range(2)])
    single = sites[bits].sum(axis=1) / L ** 2
    pair = sum(bonds[bits[:, a], bits[:, b]] for a, b in edges) / (2 * L ** 2)
    ratios = pair / single
    assert len(ratios) == 65535
    for cap, predicted in ((1, 2), (4, 4/3), (9, 10/9), (16, 1)):
        eligible = sizes <= cap
        best = ratios[eligible].min()
        winners = eligible & (abs(ratios - best) < 1e-9)
        print(f"cap={cap:2d}   shapes {eligible.sum():5d}   minimum {best:.12f}"
              f"   minimisers {winners.sum()}")
        assert abs(best - predicted) <= 1e-9
    # Equal cardinality alone does not guarantee the minimum. A row of
    # four fails the 2x2 value. A checkerboard has only isolated errors.
    assert ratios[0x000f - 1] > 4/3 + 1e-9
    assert abs(ratios[0xa5a5 - 1] - 2) < 1e-9


if __name__ == "__main__":
    test_spectra()
    test_shapes()
