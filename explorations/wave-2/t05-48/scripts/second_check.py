"""Second check of the ball lemma, by a different route from search.py. Run: python scripts/second_check.py

search.py uses the second-order inequality (Lemma 3). This one never tests a probability. It uses only the group
structure (Lemma 2): commutators of allowed couplings must again be allowed. Unlike search.py, it finds the known
coupling from every random start for d = 3, 5 and 7.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from scipy.optimize import least_squares
from lib import *
from search import unpack, npar


def outside(C):
    """The part of C that isn't a number plus a boost plus a rotation (first-order rule on the ball's side)."""
    d = len(C) - 1
    S = C[1:, 1:] + C[1:, 1:].T - 2 * C[0, 0] * np.eye(d)
    return np.r_[C[0, 1:] - C[1:, 0], S[np.triu_indices(d)]]


def rules(A, B):
    """Allowed if A, B are allowed: conjugates commute, and the Jordan product is allowed with unit row zero in its imaginary part."""
    Z = A @ B.conj() - B.conj() @ A
    J = (A @ B + B @ A) / 2
    return np.concatenate([Z.real.ravel(), Z.imag.ravel(), outside(J.real), outside(J.imag), J.imag[0]])


def one(d, rng, tries):
    """Best residual over unit-size couplings, and how often it is found."""
    r = []
    for _ in range(tries):
        def f(p):
            C, D = unpack(p, d)
            L = C + 1j * D
            return np.r_[rules(L, L), rules(L, (L @ L)), p @ p - 1]
        r.append(np.abs(least_squares(f, rng.normal(size=npar(d)) / d, max_nfev=300).fun).max())
    r = np.array(r)
    return r.min(), np.mean(r < 1e-7)


def two(d, rng, tries):
    """The same for two independent couplings. Allowed couplings form a linear space, so take an orthonormal pair.

    Don't fix the size of the commutator instead: the search then runs off to huge, nearly parallel pairs.
    """
    k, r = npar(d), []
    for _ in range(tries):
        def f(p):
            L = [C + 1j * D for C, D in (unpack(p[:k], d), unpack(p[k:], d))]
            size = [p[:k] @ p[:k] - 1, p[k:] @ p[k:] - 1, p[:k] @ p[k:]]
            return np.concatenate([rules(a, b) for a in L for b in L] + [size])
        r.append(np.abs(least_squares(f, rng.normal(size=2 * k) / d, max_nfev=200).fun).max())
    r = np.array(r)
    return r.min(), np.mean(r < 1e-7)


if __name__ == '__main__':
    rng = np.random.default_rng(5)
    good = True
    print('Smallest rule-breaking over all couplings (zero means a coupling exists), and how often a start finds it')
    for d in range(2, 9):
        a, fa = one(d, rng, 12)
        good &= a < 1e-7 if d % 2 else a > 1e-2
        print(f'  one coupling, d={d}: {a:.1e}  {fa:.0%}', flush=True)
    for d in range(2, 8):
        b, fb = two(d, rng, 6)
        good &= b < 1e-7 if d == 3 else b > 1e-2
        print(f'  two independent couplings, d={d}: {b:.1e}  {fb:.0%}', flush=True)
    print('AS EXPECTED' if good else 'NOT AS EXPECTED')
    raise SystemExit(not good)
