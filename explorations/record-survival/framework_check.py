"""D175 finite checks. Run with Python, NumPy and SciPy. No data files."""

from functools import reduce
from itertools import product

import numpy as np
from scipy.stats import binom


def gap(delta):
    """Optimise over binary measurements of a Hermitian state difference."""
    return np.maximum(np.linalg.eigvalsh(delta), 0).sum()


def copies():
    for overlaps in [(0,), (1,), (-1,), (-0.6, 0.5), (0.8, 0.95)]:
        # Branch amplitudes, rows for the logical label, columns for omitted tags.
        tag = reduce(np.kron, ([a, np.sqrt(1-a*a)] for a in overlaps), np.ones(1))
        psi = np.zeros((2, len(tag)), complex)
        psi[0, 0], psi[1] = 1, 1j * tag
        rho = psi @ psi.conj().T / 2
        v = abs(np.prod(overlaps))
        for t in (1, 2, 3, 5, 7, 256):
            k = np.arange(t+1)
            p, q = (binom.pmf(k, t, x) for x in ((1+v)/2, 0.5))
            tv = abs(p-q).sum()/2
            if t <= 7:
                delta = reduce(np.kron, [rho]*t) - np.eye(2**t)/2**t
                np.testing.assert_allclose(gap(delta), tv, atol=1e-12, rtol=0)
            assert tv <= min(1, np.sqrt(t*v*v/2)) + 1e-12
            accept = k >= t*(0.5+v/4)
            assert max(p[~accept].sum(), q[accept].sum()) <= np.exp(-t*v*v/8) + 1e-12


def causal():
    for n in range(2, 7):
        zero, one = np.eye(2**n)[[0, -1]]
        gaps = {}
        for mask in product((False, True), repeat=n):
            # Flatten the ket into accessible rows and omitted columns.
            order = np.argsort(mask)[::-1]
            a, b = (x.reshape((2,)*n).transpose(order).reshape(2**sum(mask), -1)
                    for x in (zero, one))
            gaps[mask] = gap((a @ b.T + b @ a.T)/2)
            assert gaps[mask] == (0.5 if all(mask) else 0)
        # Sites 0,...,n-1, speed one. Allow output between sites at half steps.
        sites = 2*np.arange(n)
        for time in range(n+1):
            best = max(gaps[tuple(abs(sites-x) <= time)] for x in range(2*n-1))
            assert best == (0.5 if time >= n-1 else 0)
        # Achievability by local X readout and an even-parity decision.
        h = np.array([[1, 1], [1, -1]])/np.sqrt(2)
        u = reduce(np.kron, [h]*n) @ np.stack((zero, one), axis=1)
        even = [j for j in range(2**n) if j.bit_count() % 2 == 0]
        w = u[even]
        np.testing.assert_allclose([sum(w.sum(axis=1)**2)/2, (w*w).sum()/2],
                                   [1, 0.5], atol=1e-12, rtol=0)


if __name__ == '__main__':
    copies()
    causal()
    print('Copy bounds, GHZ marginals, deadlines and parity passed.')
