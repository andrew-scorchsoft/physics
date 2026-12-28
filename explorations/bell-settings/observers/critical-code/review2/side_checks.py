"""Second referee: side checks for REVIEW-CRITICAL-2.md. numpy/scipy only, one core, under two minutes.
Nothing imported from the author's or the first referee's scripts.
 1. Mehler trace norm of the Gaussian kernels in Step 5, and Nbar(K) >= 2 pi K ||[Phi(X),Phi(Z)]||_1.
 2. The comparison lemma on random and locally optimised +-1 rules (ratio must be <= 1).
 3. The sector bound (2') for all k, and S_k <= 2 - P_v Q_v for |k| <= 2, on random +-1 rules.
 4. The sector move S_k(1) >= S_{k+d}(1+d/2).
Exact sector values come from averaging fibres of the rational rotation algebra (midpoint rule in the
two phases; this converges to tau_k, it is not a bound)."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import time
import numpy as np
from math import pi, sqrt, gcd, exp, erf
from scipy.special import ndtr
from scipy.integrate import quad
from scipy.optimize import minimize, minimize_scalar
T0 = time.time(); rng = np.random.default_rng(3)


def Nbar(K):
    m = K ** -2
    g = lambda t: sqrt(sqrt((m - t * (1 - t)) ** 2 + m) + abs(m - t * (1 - t)))
    return K * K / sqrt(2) * quad(g, 0, 1, limit=200, epsabs=1e-12)[0]


def R(b):
    def r(u):
        A = erf(u / sqrt(8 * b)) - u / sqrt(2 * pi * b) * exp(-u * u / 8 / b)
        P = u / (4 * b * sqrt(2 * pi * b)) * exp(-u * u / 8 / b); y = u * u / 4
        return (2 * A - u * u * P) / (2 * (1 - (1 + y) * exp(-y)))
    us = np.linspace(2 * sqrt(b), 12, 4000); i = int(np.argmax([r(x) for x in us]))
    res = minimize_scalar(lambda x: -r(x), bounds=(us[max(i - 1, 0)], us[min(i + 1, 3999)]), method="bounded")
    return max(1.0, -res.fun)


def rule(x, e, L, v=1.0):
    f = -np.ones_like(x); far = int(8 * sqrt(v) / L) + 2
    for m in range(-far, far + 1):
        for a, b in zip(e[::2], e[1::2]):
            f += 2 * (ndtr((x - a - m * L) / sqrt(v)) - ndtr((x - b - m * L) / sqrt(v)))
    return f


def sector(ef, eg, L, p, q, nt=3, v=1.0, comm=False):
    j = np.arange(q); h = L / q; om = np.exp(2j * pi * np.outer(j, j) / q) / sqrt(q); S = C = 0.0
    for a in range(nt):
        F = np.diag(rule(((p * j) % q) * h + (a + .5) / nt * h, ef, L, v))
        for b in range(nt):
            G = (om * rule(j * h + (b + .5) / nt * h, eg, L, v)) @ om.conj().T
            S += sum(np.abs(np.linalg.eigvalsh(F + sg * G)).sum() for sg in (1, -1))
            if comm: C += np.linalg.svd(F @ G - G @ F, compute_uv=False).sum()
    return S / q / nt / nt, C / q / nt / nt


print("1. Step 5 kernels")
h = 0.08
for t, K in ((0.5, 2), (0.3, 3), (0.1, 6)):
    W = 10 + 4 * K; x = np.arange(-W, W + h / 2, h); X, Y = np.meshgrid(x, x, indexing="ij")
    M = np.exp(-((1 - t) * Y + t * X) ** 2 / 2) / sqrt(2 * pi) * np.exp(-(X - Y) ** 2 / 2 / K / K) / (2 * pi)
    mu = K ** -2; Ct = mu - t * (1 - t)
    print(f"   t={t}, K={K}: numerical {np.linalg.svd(h * M, compute_uv=False).sum():.10f}, formula {(2 ** -.5 * (sqrt(Ct * Ct + mu) - abs(Ct)) ** -.5) / (2 * pi):.10f}")
for K in (2, 4, 8):
    W = 8 + 5 * K; x = np.arange(-W, W + h / 2, h); X, Y = np.meshgrid(x, x, indexing="ij"); D = X - Y
    with np.errstate(invalid="ignore", divide="ignore"):
        C = (ndtr(X) - ndtr(Y)) / D
    C[np.arange(len(x)), np.arange(len(x))] = np.exp(-x * x / 2) / sqrt(2 * pi)
    n = np.linalg.svd(h * C * np.exp(-D * D / 2 / K / K) / (2 * pi), compute_uv=False).sum()
    print(f"   K={K}: 2 pi K ||[Phi(X),Phi(Z)]||_1 = {2 * pi * K * n:.4f} <= Nbar = {Nbar(K):.4f}")

print("2. comparison lemma, ratio of |f_b'| mean to R(b/v) sqrt(pi/4v) mean(1-f_v^2); must be <= 1")
def lemma_ratio(e, L, b, v, Rb, N=3000):
    e = np.sort(np.mod(e, L)); x = (np.arange(N) + .5) * L / N; far = int(10 * sqrt(v) / L) + 2; fb = np.zeros_like(x)
    for m in range(-far, far + 1):
        for i, z in enumerate(e): fb += (-1) ** i * 2 * np.exp(-(x - z - m * L) ** 2 / 2 / b) / sqrt(2 * pi * b)
    return np.abs(fb).mean() / (Rb * sqrt(pi / 4 / v) * (1 - rule(x, e, L, v) ** 2).mean())
for b, v in ((0.5, 1), (0.35, 1), (0.21, 0.6)):
    Rb = R(b / v); w = 0
    for _ in range(60):
        n = rng.integers(1, 5); e = np.cumsum(rng.gamma(rng.choice([.3, 1, 3]), rng.choice([.3, 1, 3]), 2 * n)); L = e[-1] + rng.uniform(.05, 8)
        w = max(w, lemma_ratio(e, L, b, v, Rb))
    fun = lambda p: -lemma_ratio(np.cumsum(np.abs(p[:2]) + 1e-3), np.sum(np.abs(p[:2])) + abs(p[2]) + 2e-3, b, v, Rb)
    best = max(-minimize(fun, rng.uniform(.1, 4, 3), method="Nelder-Mead", options={"maxiter": 80}).fun for _ in range(2))
    print(f"   b={b}, v={v}, R={Rb:.4f}: random max {w:.7f}, local search max {best:.7f}")

print("3. sector bounds on random +-1 rules (exact fibre averages)")
w1 = w2 = -9; xs = (np.arange(3000) + .5) / 3000
for it in range(12):
    L = rng.uniform(8, 16); q = 53
    ef = np.sort(rng.uniform(0, L, 2 * rng.integers(1, 3))); eg = np.sort(rng.uniform(0, L, 2 * rng.integers(1, 3)))
    fa, ga = rule(xs * L, ef, L), rule(xs * L, eg, L); mn = np.minimum((1 - fa ** 2)[:, None], (1 - ga ** 2)[None, ::6]).mean()
    for p in (1, 2, 5, 11, 23):
        k = p * L * L / 2 / pi / q; S, C = sector(ef, eg, L, p, q, comm=True); w1 = max(w1, S - (2 - mn / 2 + C / 2))
        if k <= 2:
            vv = 1 - k / 2; w2 = max(w2, S - (2 - (1 - rule(xs * L, ef, L, vv) ** 2).mean() * (1 - rule(xs * L, eg, L, vv) ** 2).mean()))
print(f"   max of S_k - RHS of (2'): {w1:.4f};  max of S_k - (2 - P_v Q_v) for |k|<=2: {w2:.4f}  (both must be < 0)")

print("4. sector move, square wave period 42, q = 127")
L = 42; u = L * L / 2 / pi; q = 127; sq = [0, L / 2]
for p in (1, 4, 15):
    for dp in (1, 3):
        d = dp * u / q; a = sector([-L / 4, L / 4], [-L / 4, L / 4], L, p, q)[0]; b2 = sector([-L / 4, L / 4], [-L / 4, L / 4], L, p + dp, q, v=1 + d / 2)[0]
        print(f"   k={p * u / q:6.2f}, d={d:5.2f}: S_k(1) - S_(k+d)(1+d/2) = {a - b2:+.5f}")
print(f"time {time.time() - T0:.0f} s")
