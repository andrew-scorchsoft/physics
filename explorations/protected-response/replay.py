"""Separate P72 calculation. OpenAI Codex lead, 30 December 2026."""
from itertools import product
from random import Random

import numpy as np
from scipy.linalg import eigh, svdvals
from scipy.optimize import brentq, minimize_scalar


def replay(n):
    # Binary symplectic (flip, sign) representation with site 1 the low bit.
    d = 1 << n
    labels = [(0, 0)]
    for i in range(n):
        m = 1 << i
        labels.extend(((m, 0), (m, m), (0, m)))
    for i in range(n - 1):
        m = 3 << i
        labels.extend(((m, 0), (0, m)))
    rng = Random(28072 + n)
    settings = np.array([[1.] + [rng.uniform(-1, 1) for _ in labels[1:]]
                         for _ in range(96)])
    col = np.arange(d)
    signs = np.array([[(-1)**((s & b).bit_count()) for b in range(d)]
                      for s in range(d)])
    phases = np.array([[1j**((a & s).bit_count()) for s in range(d)]
                       for a in range(d)])
    readings = []
    for x in settings:
        h = np.zeros((d, d), dtype=complex)
        for (a, s), coeff in zip(labels, x):
            h[col ^ a, col] += coeff * phases[a, s] * signs[s]
        h += 19 * np.eye(d)  # constant coordinate already added 1
        vals, vecs = eigh(h, subset_by_index=(0, 1), driver="evr")
        v = vecs[:, 0]
        assert vals[1] - vals[0] > 1e-6
        readings.append((vals[0], v))
    c = np.array([e for e, v in readings])
    states = np.array([v for e, v in readings])
    means = np.empty((d, d, len(c)))
    for a in range(d):
        amp = (states[:, col ^ a].conj() * states) @ signs.T
        means[a] = (amp * phases[a]).real.T
    for pair in (False, True):
        kept, dropped, zeros = 1, 0, 0
        for a, s in product(range(d), repeat=2):
            base = np.column_stack([means[a ^ f, s ^ z] for f, z in labels]) * settings
            # Construct response columns for a scalar spectral shift and its curvature.
            def design(g):
                scaled = g * c[:, None]
                return -np.hstack((base, scaled * base)) / (1 + scaled/2)

            matrix = design(1/32)
            if pair:
                matrix = np.vstack((matrix, design(1/8)))
            sig = svdvals(matrix)
            k = (0 if pair else 1) + (2 if a or s else 0)
            ratio = sig / sig[0]
            kept = min(kept, ratio[-1-k])
            if k:
                dropped = max(dropped, ratio[-k])
            zeros += np.count_nonzero(ratio <= 1e-9)
            assert np.count_nonzero(ratio <= 1e-9) == k
        print(n, 'stacked' if pair else 'single', zeros, kept, dropped)
        assert kept > 1e-8 and dropped < 1e-11

    # Separate from frozen differencing. Minimise in u and use the envelope
    # derivative directly, then difference that residual in epsilon.
    e = c[0]
    for g in (1/32, 1/8):
        def residual(eps, raw=False):
            def energy(u):
                t = 1 - u/2
                return e*t*t + eps*(u*u/2 - u*t*e/32) + u*u/(2*g)
            result = minimize_scalar(energy, bracket=(0., 1.), tol=1e-13)
            assert result.success
            if raw:
                return result.x/g - result.fun

            # Solve the force equation to avoid loss of precision in a flat
            # quadratic minimum. The unrefined check above is reported too.
            def force(u):
                return -e*(1-u/2) + eps*(u - e*(1-u)/32) + u/g
            u = brentq(force, 0., 2., xtol=1e-14)
            assert abs(force(u)) < 1e-11 and abs(energy(u) - result.fun) < 1e-12
            return u/g - energy(u)
        step = 0.002
        observed = (residual(step) - residual(-step))/(2*step)
        predicted = -(g-1/32)*e/(1+g*e/2)
        raw = (residual(step, True) - residual(-step, True))/(2*step)
        print(g, 'raw minimiser', raw, 'force root', observed, 'expected', predicted)
        assert abs(observed - predicted) < 2e-5


if __name__ == '__main__':
    for size in (2, 3, 4):
        replay(size)
