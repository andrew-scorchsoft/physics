"""Checks for CRITICAL.md. Single core, about a minute. Units: Alice's noise = 1, [X,Z] = -ik."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import itertools
import numpy as np
from math import e, erf, pi, sqrt
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal, svdvals
from scipy.optimize import brentq, linprog, minimize_scalar
from scipy.special import gammaln, ndtr

rng = np.random.default_rng(3)
t01 = (np.arange(400) + .5) / 400
absum = lambda M: np.abs(np.linalg.eigvalsh(M)).sum()


def Nbar(K):
    """Closed bound on 2 pi K || [Phi(X), Phi(Z)] ||_1 at commutator K."""
    m = K**-2; C = np.abs(m - t01 * (1 - t01))
    return K * K / sqrt(2) * np.sqrt(np.sqrt(C * C + m) + C).mean()


def Ntrue(K):
    X = 9 + 6 * K; x, w = np.polynomial.legendre.leggauss(int(max(300, 10 * X)))
    x, w = x * X, w * X; d = x[:, None] - x
    np.fill_diagonal(d, 1); q = (ndtr(x)[:, None] - ndtr(x)) / d
    np.fill_diagonal(q, np.exp(-x * x / 2) / sqrt(2 * pi)); np.fill_diagonal(d, 0)
    return K * svdvals(q * np.exp(-d * d / 2 / K**2) * np.sqrt(np.outer(w, w))).sum()


KK = np.geomspace(1.9, 60, 80); lN = CubicSpline(np.log(KK), np.log([Nbar(K) for K in KK]))
def ratio(c, a):
    """gain / loss in the theorem; locality follows if < 1"""
    b, s = 1 - a, 1 / (2 * c * c); dens = lambda k: np.exp(-k * k / 2 / s / s) * 2 / sqrt(2 * pi) / s
    k = np.linspace(2, 2 + 9 * s, 3000)
    gain = .5 * np.trapezoid(a * np.exp(lN(np.log(k / a))) * dens(k), k)
    k = np.linspace(0, 2 * a, 3001); v = np.minimum(1 - k / 2, 2 * b)
    return gain / (2 * np.trapezoid(e * b**3 * (1 / b - 1 / v) / v * dens(k), k))


def wave(x, L, duty=.5):
    """unit Gaussian blur of the periodic sign function, +1 on (0, duty L)"""
    F = np.full_like(x, -1.)
    for m in range(-7, 8): F += 2 * (ndtr(x - m * L) - ndtr(x - duty * L - m * L))
    return F


def fourier(q):
    j = np.arange(q); return np.exp(2j * pi * np.outer(j, j) / q) / sqrt(q)


def corner_torus(k, D):
    L = sqrt(2 * pi * k * D); x = (np.arange(D) + .5) * L / D; f = wave(x, L); U = fourier(D)
    F, G = np.diag(f), (U * f) @ U.conj().T
    return ((absum(F + G) + absum(F - G)) / D - 2) * L * L / 4


def corner_fock(k, N):
    x, V = eigh_tridiagonal(np.zeros(N), np.sqrt(k * np.arange(1, N) / 2))
    F = (V * (2 * ndtr(x) - 1)) @ V.T; ph = 1j**np.arange(N); G = ph[:, None] * F * ph.conj(); s = 0
    for T in (F + G, F - G):
        w, W = np.linalg.eigh(T); s = s + (abs(W)**2) @ abs(w)
    return 2 * pi * k * (s[:N // 2] - 2).sum()


def periodic_limit(c, L, q=101, nsig=4.5):
    """E_k S_k for square waves of period L on both axes"""
    s = 1 / (2 * c * c); dk = L * L / 2 / pi / q; j = np.arange(q); U = fourier(q)
    fx = wave((j + .5) * L / q, L); G = (U * fx) @ U.conj().T
    g = wave((np.arange(1500) + .5) * L / 1500, L); v = [2 * np.maximum(abs(g[:, None]), abs(g)).mean()]
    for p in range(1, int(nsig * s / dk) + 2):
        F = np.diag(fx[(p * j) % q]); v.append((absum(F + G) + absum(F - G)) / q)
    ks = dk * np.arange(len(v)); x = np.linspace(0, ks[-1], 6001); w = np.exp(-x * x / 2 / s / s); w[0] /= 2
    return (w * CubicSpline(ks, v)(x)).sum() / w.sum()


def spin_exact(n, c, L, nj=40, ph=3):
    """finite n: exact spin blocks, average over phases of the two square waves"""
    s = c * n**.25; j = np.arange(n % 2 / 2, n / 2 + .1); h = n / 2
    p = np.exp(2 * np.log(2 * j + 1) - np.log(h + j + 1) - n * np.log(2) + gammaln(n + 1) - gammaln(h + j + 1) - gammaln(h - j + 1))
    cum = np.cumsum(p); tot = 0
    for i in range(nj):
        J = j[np.searchsorted(cum, (i + .5) / nj)]; m = np.arange(-J, J + 1)
        _, U = eigh_tridiagonal(np.zeros(len(m)), .5 * np.sqrt(J * (J + 1) - m[:-1] * (m[:-1] + 1)))
        W = [wave((m / s + (a + .5) * L / ph) % L, L) for a in range(ph)]
        for g in W:
            G = (U * g) @ U.T
            for f in W: tot += (absum(np.diag(f) + G) + absum(np.diag(f) - G)) / len(m)
    return tot / nj / ph**2


def many_settings(c, sets, Ms, L=40., q=101):
    """Best Bell value, over weights on Bob's two-outcome tests M, minus the local bound 1.
    Setting (a,b): square wave of period L in aX+bZ."""
    s = 1 / (2 * c * c); dk = L * L / 2 / pi / q; P = int(4 * s / dk) + 1; j = np.arange(q)
    w = np.exp(-(np.arange(P + 1) * dk)**2 / 2 / s**2); w[0] /= 2; w /= w.sum(); val = np.zeros(len(Ms))
    g = (np.arange(200) + .5) * L / 200
    for p in range(P + 1):
        O = []
        for a, b in sets:
            F = 0
            for h in range(1, 60, 2):
                amp = 2 / (1j * pi * h) * np.exp(-(2 * pi * h / L)**2 * (a * a + b * b) / 2)
                if abs(amp) < 1e-13: break
                if p == 0: F = F + amp * np.exp(2j * pi * h * (a * g[:, None] + b * g) / L); continue
                W = np.zeros((q, q), complex)
                W[j, (j + h * b) % q] = np.exp(2j * pi * (p * h * a * j + .37 * h * a + .61 * h * b) / q + 1j * pi * p * h * h * a * b / q)
                F = F + amp * W
            O.append(2 * F.real if p == 0 else F + F.conj().T)
        for i, M in enumerate(Ms):
            T = sum(m * F for m, F in zip(M, O)); val[i] += w[p] * (np.abs(T).mean() if p == 0 else absum(T) / q)
    S = np.array(list(itertools.product([1, -1], repeat=len(sets))))
    return -linprog(-val, A_ub=np.abs(S @ np.array(Ms).T), b_ub=np.ones(len(S))).fun - 1


if __name__ == "__main__":
    print("1. trace norm bound N(K) <= Nbar(K)")
    for K in (.5, 2, 4, 8):
        a, b = Ntrue(K), Nbar(K); print(f"   K={K}: {a:.4f} <= {b:.4f}"); assert a <= b + 1e-3 and (K < 2 or b <= .64 * K * K)

    print("2. sufficient constant for locality")
    f = lambda c: minimize_scalar(lambda a: ratio(c, a), bounds=(.4, .9), method="bounded")
    c0 = brentq(lambda c: f(c).fun - 1, .5, .8); print(f"   threshold {c0:.4f} at a={f(c0).x:.3f}; ratio at 0.62: {f(.62).fun:.3f}"); assert f(.62).fun < 1
    s = 1 / (2 * .67**2); z = 2 / s; phi = np.exp(-z * z / 2) / sqrt(2 * pi)
    gain, loss = .32 * 4 / (e * .3) / .7 * s * s * (2 * z * phi + 2 * ndtr(-z)), 2 * erf(.8 / s / sqrt(2))
    print(f"   by hand at c=0.67: gain {gain:.3f} < loss {loss:.3f}"); assert gain < loss

    print("3. random periodic functions: the three inequalities of the proof")
    q, L, M = 61, 14., 600; y = (np.arange(M) + .5) * L / M; U = fourier(q); j = np.arange(q); worst = [-9, -9, -9]
    def blur(f, v, x):
        d = (x[:, None] - y + L / 2) % L - L / 2; K = np.exp(-d * d / 2 / v); return (K / K.sum(1, keepdims=True)) @ f
    for _ in range(12):
        f, g = (np.sign(blur(rng.normal(size=M), rng.choice([.05, .3, 2]), y) + rng.choice([0, .03])) for _ in "fg")
        X = (j + .5) * L / q; G = (U * blur(g, 1, X)) @ U.conj().T; p6 = [(1 - abs(blur(h, .6, y))).mean() for h in (f, g)]
        for p in (1, 3, 6, 9, 14, 25):
            k = p * L * L / 2 / pi / q; F = np.diag(blur(f, 1, X)[(p * j) % q])
            Sk = (absum(F + G) + absum(F - G)) / q; C = absum(1j * (F @ G - G @ F)) / q
            worst[0] = max(worst[0], Sk - 2 - C / 2)
            worst[1] = max(worst[1], C - .7 * Nbar(k / .7) * 4 / (e * .3) * p6[0] * p6[1])
            if k <= .8: worst[2] = max(worst[2], Sk - 2 + 2 * p6[0] * p6[1])
    print("   largest violations (should be <= 0):", np.round(worst, 5)); assert max(worst) < 1e-3

    print("4. one sign corner: phase-space integral of S_k - 2, two methods")
    for k in (2, 5, 10):
        a, b = corner_torus(k, 300), corner_fock(k, 400); print(f"   k={k}: torus {a:.4f}  number basis {b:.4f}"); assert abs(a - b) < .01
    ks = np.r_[.4, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 13, 16, 20, 25, 30, 36, 44, 52]
    cs = CubicSpline(np.r_[0, ks], np.r_[-8, [corner_torus(k, 240 if k > 1 else 400) for k in ks]]); x = np.linspace(0, 52, 20001)
    E = lambda c: np.average(cs(x), weights=np.exp(-x * x * 2 * c**4)); cc = brentq(E, .24, .4)
    print(f"   sector threshold k={brentq(cs, 4, 8):.3f}; critical c of an isolated corner {cc:.4f}")

    print("5. best square wave found, limiting CHSH")
    for c in (.1, .15, .2, .25):
        print(f"   c={c}: " + max((round(periodic_limit(c, L, 81), 4), L) for L in (18, 24, 32, 40)).__str__())

    print("6. exact spins against the limit, c=0.2, period 20, and c=0.3")
    for c in (.2, .3): print(f"   c={c}: n=1000 {spin_exact(1000, c, 20.):.4f}  n=5000 {spin_exact(5000, c, 20., 16):.4f}  limit {periodic_limit(c, 20.):.4f}")

    print("7. written-out cubic witness at c=0.1")
    n = np.arange(1, 4001, 2.); p = 8 / pi**2 / n**2; kap = 1.87; w = p * np.exp(-(kap * .1 * n)**2 / 2)
    u = w[:400] @ np.exp(-kap**4 * np.outer(n[:400]**2, n[:400]**2) / 8) @ p[:400] + 2 * p[400:].sum() + 4e-4
    print(f"   value at least {(9 * w.sum() - u) / 4:.5f}"); assert (9 * w.sum() - u) / 4 > 2

    print("8. three axes, Bob's two-outcome tests with small integer weights: excess per corner")
    Ms = [M for M in itertools.product(range(-2, 3), repeat=3) if any(M) and [m for m in M if m][0] > 0 and np.gcd.reduce(M) == 1]
    for c in (.28, .3):
        r = [many_settings(c, S, [M[:len(S)] for M in Ms if any(M[:len(S)])]) * 400 for S in ([(1, 0), (0, 1)], [(1, 0), (0, 1), (1, 1)])]
        print(f"   c={c}: two axes {r[0]:.4f}, three axes {r[1]:.4f}")
