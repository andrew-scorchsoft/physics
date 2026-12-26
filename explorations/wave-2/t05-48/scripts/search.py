"""Kill test: which d-balls can couple reversibly to a qubit at all, and can the coupling axis be moved?

Method A: least squares on the second-order positivity inequality (PROOF.md, lemma 3).
Method B: no algebra. Drive the pair for finite times and look for negative probabilities.
"""
import sys
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares, minimize
from lib import *

np.set_printoptions(precision=4, suppress=True)


def unpack(p, d):
    q = p[:d]
    A, F = np.zeros((d, d)), np.zeros((d, d))
    iu = np.triu_indices(d, 1)
    m = len(iu[0])
    A[iu], F[iu] = p[d:d + m], p[d + m:]
    return boost(q) + spin(A - A.T), spin(F - F.T)


def npar(d):
    return d + d * (d - 1)


def violation(C, D, M, F):
    """Shortfall in f((C^2+D^2)m) >= (f(Cm)^2 + f(Dm)^2) / f(m), zero when it holds."""
    S = C @ C + D @ D
    fm = np.sum(F * M, 1)
    g = np.sum((F @ S) * M, 1) - (np.sum((F @ C) * M, 1)**2 + np.sum((F @ D) * M, 1)**2) / fm
    return np.maximum(0, -g)


def attack(C, D, d, rng, tries=12):
    """Find state-effect pairs that break the inequality as badly as possible."""
    out = []

    def h(x):
        b, c = x[:d] / np.linalg.norm(x[:d]), x[d:] / np.linalg.norm(x[d:])
        m, f = np.r_[1, b], np.r_[1, c]
        fm = f @ m + 1e-9
        return f @ (C @ (C @ m) + D @ (D @ m)) - ((f @ C @ m)**2 + (f @ D @ m)**2) / fm

    for _ in range(tries):
        b = rng.normal(size=d)
        b /= np.linalg.norm(b)
        c = -b + rng.uniform(0.05, 1.5) * rng.normal(size=d) / np.sqrt(d)
        s = minimize(h, np.r_[b, c], method='L-BFGS-B', options=dict(maxiter=60))
        b, c = s.x[:d] / np.linalg.norm(s.x[:d]), s.x[d:] / np.linalg.norm(s.x[d:])
        if 1 + b @ c > 1e-4:
            out.append((s.fun, b, c))
    return out


def samples(rng, d, n):
    b = sphere(rng, n, d)
    c = -b + rng.uniform(0.05, 2, (n, 1)) * sphere(rng, n, d)
    c /= np.linalg.norm(c, axis=1, keepdims=True)
    return b, c


def split(p, d, two):
    """Turn a parameter vector into one unit coupling, or an orthonormal pair and its mixtures."""
    k = npar(d)
    if not two:
        return [unpack(p / np.linalg.norm(p), d)]
    p1, p2 = p[:k] / np.linalg.norm(p[:k]), p[k:]
    p2 = p2 - p1 * (p1 @ p2)
    p2 = p2 / np.linalg.norm(p2)
    return [unpack(np.cos(a) * p1 + np.sin(a) * p2, d) for a in (0, np.pi / 2, np.pi / 4, 3 * np.pi / 4)]


def hunt(d, starts=6, n=200, rounds=12, seed=1, two=False):
    """Smallest worst-case violation over unit-size couplings, by solve-then-attack rounds.

    two=True asks for two independent couplings, all their mixtures, and a legal commutator (PROOF.md, step 2).
    """
    rng = np.random.default_rng(seed)
    b, c = samples(rng, d, n)
    p = [rng.normal(size=npar(d) * (1 + two)) for _ in range(starts)]
    best, bp = np.inf, None
    for r in range(rounds):
        M, F = vec(b), vec(c)

        def res(x):
            L = split(x, d, two)
            out = [violation(C, D, M, F) for C, D in L]
            if two:
                L1, L2 = L[0][0] + 1j * L[0][1], L[1][0] + 1j * L[1][1]
                Z = L1 @ L2.conj() - L2.conj() @ L1
                out += [Z.real.ravel(), Z.imag.ravel()]
            return np.concatenate(out)

        sols = [least_squares(res, x, max_nfev=150) for x in p]
        sols.sort(key=lambda s: s.cost)
        if r >= 3:                                   # after a few rounds follow only the best starts
            sols = sols[:3]
        p = [s.x for s in sols]
        s = sols[0]
        bad = [t for C, D in split(s.x, d, two) for t in attack(C, D, d, rng, 25)]
        worst = max([-t[0] for t in bad] + [np.abs(s.fun).max()])
        if worst < best:
            best, bp = worst, s.x
        if worst < 1e-6:
            break
        b = np.vstack([b] + [t[1][None] for t in bad])
        c = np.vstack([c] + [t[2][None] for t in bad])
    return best, bp


def min_prob(gens, d, rng, words=60, length=3, tries=6):
    """Method B: smallest probability f.e(g(s x m)) over random words in the generators, then polished."""
    k = len(gens)

    def G(t, idx):
        g = np.eye(4 * (d + 1))
        for x, i in zip(t, idx):
            g = expm(x * gens[i]) @ g
        return g

    def pmin(g):
        """Alternate over the four pure vectors to minimise the probability."""
        T = g.reshape(4, d + 1, 4, d + 1)
        best = 1
        for _ in range(tries):
            v = [vec(sphere(rng, 1, 3))[0], vec(sphere(rng, 1, d))[0], vec(sphere(rng, 1, 3))[0], vec(sphere(rng, 1, d))[0]]
            for _ in range(40):
                for slot in range(4):
                    L = [0, 1, 2, 3]
                    args = [T, L]
                    for j in range(4):
                        if j != slot:
                            args += [v[j], [j]]
                    w = np.einsum(*args, [slot])
                    n = np.linalg.norm(w[1:])
                    if n > 1e-12:
                        v[slot] = np.concatenate([[1], -w[1:] / n])
            best = min(best, np.einsum(T, [0, 1, 2, 3], v[0], [0], v[1], [1], v[2], [2], v[3], [3]) / 4)
        return best

    out = 1
    for _ in range(words):
        idx = rng.integers(k, size=length)
        out = min(out, pmin(G(rng.uniform(-3, 3, length), idx)))
    return out


def report(d, two=False, **k):
    v, p = hunt(d, two=two, **k)
    if two:
        return v
    C, D = split(p, d, two)[0]
    q = C[0, 1:]
    size = np.linalg.norm(q)
    n, J = q / size, D[1:, 1:] / size
    return v, max(np.abs(J @ J + np.eye(d) - np.outer(n, n)).max(), np.abs(C[1:, 1:]).max())


if __name__ == '__main__':
    print('A. Smallest worst-case violation found over all unit-size qubit-ball couplings,')
    print('   and how far that coupling is from the form beta_n + iJ')
    for d in (2, 3, 4, 5, 6, 7):
        print(f'   d={d}: %.1e  %.0e' % report(d, starts=10, n=1000, rounds=25), flush=True)
    print('A2. The same with two independent couplings, all their mixtures, and a legal commutator')
    for d in (3, 5, 7):
        print(f'   d={d}: %.1e' % report(d, True, starts=8, n=600, rounds=10), flush=True)
