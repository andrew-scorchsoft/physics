"""P63. Propagate the full clock, battery and pointer state in each bin.

Independent calculation by OpenAI Codex. Run this file directly, or use
pytest. The unrestricted optimum is a proof obligation outside this test.
"""

import numpy as np
from numpy.polynomial.legendre import leggauss


N = 5
LENGTHS = (1, 3, 8)


def occupied_map(length):
    """Rows index (clock, battery, pointer), columns (clock, occupied level)."""
    capacity = length + 2 * (N - 1)
    occupied = np.arange(N - 1, N - 1 + length)
    matrix = np.zeros((N, capacity, N, N, length), complex)
    for b in range(N):
        for slot, i in enumerate(occupied):
            for a in range(N):
                for j in range(N):
                    matrix[a, i + b - a, j, b, slot] = (
                        np.exp(2j * np.pi * j * (b - a) / N) / N
                    )

    v = matrix.reshape(-1, N * length)
    energy_in = np.add.outer(np.arange(N), occupied).ravel()
    energy_out = np.repeat(np.add.outer(np.arange(N), np.arange(capacity)), N)
    isometry_error = np.linalg.norm(v.conj().T @ v - np.eye(N * length), ord=2)
    energy_error = np.linalg.norm(energy_out[:, None] * v - v * energy_in, ord=2)
    return matrix, isometry_error, energy_error


def propagate(matrix, order):
    """Legendre integration split at bin boundaries, including the wrap at zero."""
    nodes, weights = leggauss(order)
    centres = 2 * np.pi * np.arange(N) / N
    phases = (centres[:, None] + (np.pi / N) * nodes).ravel()
    prior = np.tile(weights / (2 * N), N)
    correct = np.repeat(np.arange(N), order)
    clocks = np.exp(-1j * np.outer(phases, np.arange(N))) / np.sqrt(N)
    battery = np.ones(matrix.shape[-1], complex) / np.sqrt(matrix.shape[-1])
    # t indexes the quadrature points. No projection on the private battery.
    output = np.einsum('akjbi,tb,i->takj', matrix, clocks, battery, optimize=True)
    pointer = np.sum(np.abs(output) ** 2, axis=(1, 2))
    np.testing.assert_allclose(pointer.sum(axis=1), 1, rtol=0, atol=1e-12)
    passed = np.einsum('ta,takj->tkj', clocks.conj(), output)
    fidelity = prior @ np.sum(np.abs(passed) ** 2, axis=(1, 2))
    date = prior @ pointer[np.arange(len(phases)), correct]
    return np.array([fidelity, date])


def frozen_scores(length):
    d = np.arange(1, N)
    # numpy.sinc(x) = sin(pi*x)/(pi*x).
    gain = (N - d) * np.sinc(d / N) * np.maximum(0, 1 - d / length)
    return np.array([(2 * N**2 + 1) / (3 * N**2), 1 / N + 2 * gain.sum() / N**2])


def test_stamp():
    for length in LENGTHS:
        matrix, iso, energy = occupied_map(length)
        assert iso <= 1e-10 and energy <= 1e-10
        scores = propagate(matrix, 32)
        np.testing.assert_allclose(scores, propagate(matrix, 16), rtol=0, atol=1e-12)
        np.testing.assert_allclose(scores, frozen_scores(length), rtol=0, atol=1e-7)
        print(f"L={length}  F={scores[0]:.12f}  p={scores[1]:.12f}  "
              f"isometry={iso:.3g}  energy={energy:.3g}")


if __name__ == '__main__':
    test_stamp()
