"""Referee's checks for REVIEW-CRITICAL.md. Own code, nothing imported from check_critical.py.
One core, about a minute. Units: Alice's noise variance = 1, [X,Z] = -ik, k ~ N(0, 1/(4c^4))."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import time
import numpy as np
from math import erf, erfc, exp, gcd, pi, sqrt
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import erf as verf, ndtr

T0 = time.time()
rng = np.random.default_rng(5)
absum = lambda M: np.abs(np.linalg.eigvalsh(M)).sum()
nuc = lambda M: np.linalg.svd(M, compute_uv=False).sum()


# ---------- A. rigorous lower bound (rounding error is the only uncontrolled part) ----------
def wavebar(x, L, v, h):
    """square wave, +1 on |x|<L/4, Gaussian blur of variance v, then box average of width h"""
    s = sqrt(v); psi = lambda t: t * ndtr(t / s) + s * np.exp(-t * t / 2 / v) / sqrt(2 * pi)
    I = lambda t: sum(2 * (psi(t + L / 4 - m * L) - psi(t - L / 4 - m * L)) for m in range(-3, 4))
    return (I(x + h / 2) - I(x - h / 2)) / h - 1


def low(L, p, q, v=1.):
    """lower bound for S_k at k = p L^2/(2 pi q), gcd(p,q)=1, noise variance v"""
    j = np.arange(q); x = ((j + q // 2) % q - q // 2) * L / q; f = wavebar(x, L, v, L / q)
    c = np.fft.fft(f).real / q; G = c[(j[:, None] - j) % q]
    return 2 * absum(np.diag(f[(p * j) % q]) + G) / q


def certified(c, L, step, q1, q2, qbig, nsig=6):
    """lower bound for E_k S_k: on (k0,k1] use S_k(noise 1) >= S_k1(noise 1+(k1-k0)/2)"""
    s = 1 / (2 * c * c); u = L * L / 2 / pi; kmax = nsig * s
    S = {u * p / q: (p, q) for q in range(q1, q2 + 1) for p in range(1, int(kmax / u * q) + 3) if gcd(p, q) == 1}
    S.update({u / q: (1, q) for q in range(q2 + 1, qbig + 1)}); ks = np.array(sorted(S)); k = tot = 0.; n = 0
    while k < kmax:
        i = np.searchsorted(ks, k + step * (1 + k / 10) * (4 if k < 1 else 1), "right") - 1
        if i < 0 or ks[i] <= k + 1e-12: i = np.searchsorted(ks, k + 1e-12, "right")
        k1 = ks[i]; tot += (erf(k1 / s / sqrt(2)) - erf(k / s / sqrt(2))) * low(L, *S[k1], 1 + (k1 - k) / 2)
        k = k1; n += 1
    return tot, n


# ---------- B. upper bound ----------
t01 = (np.arange(2000) + .5) / 2000
def Nbar(K):
    m = K**-2; C = np.abs(m - t01 * (1 - t01)); return K * K / sqrt(2) * np.sqrt(np.sqrt(C * C + m) + C).mean()

uu = np.linspace(.01, 15, 30001)
def R(b):
    """constant of the comparison lemma at noise 1"""
    A = verf(uu / sqrt(8 * b)) - uu / sqrt(2 * pi * b) * np.exp(-uu**2 / 8 / b)
    Pi = uu / (4 * b * sqrt(2 * pi * b)) * np.exp(-uu**2 / 8 / b); g = np.exp(-uu**2 / 4)
    return max(1., ((2 * A - uu**2 * Pi) / (2 * (1 - g) - .5 * uu**2 * g)).max())

KK = np.geomspace(1.9, 80, 150); lN = CubicSpline(np.log(KK), np.log([Nbar(K) for K in KK]))
def ratio(c, a):
    """gain over loss; E_k S_k <= 2 for all rules once this is at most 1"""
    b, s, r = 1 - a, 1 / (2 * c * c), R(1 - a)
    d = lambda k: np.exp(-k * k / 2 / s / s) * 2 / sqrt(2 * pi) / s
    k = np.linspace(2, 2 + 9 * s, 20001); g = np.trapezoid(.5 * a * np.exp(lN(np.log(k / a))) * d(k), k)
    q = np.linspace(0, 2, 8001); v = 1 - q / 2
    l = np.trapezoid(np.maximum(v / r**2, np.minimum(v, 2 * b)) * d(q), q) + .5 * max(1 / r**2, 2 * b) * erfc(2 / s / sqrt(2))
    return g / (4 / pi * l)


def fourier(q):
    j = np.arange(q); return np.exp(2j * pi * np.outer(j, j) / q) / sqrt(q)


def rule(x, edges, L, v=1.):
    f = -np.ones_like(x)
    for a, b in zip(edges[::2], edges[1::2]):
        for m in range(-3, 4): f += 2 * (ndtr((x - a - m * L) / sqrt(v)) - ndtr((x - b - m * L) / sqrt(v)))
    return f


def excess(c, ef, Lx, eg, Lz, q=151, nsig=5):
    """(E_k S_k - 2) x area per corner"""
    s = 1 / (2 * c * c); dk = Lx * Lz / 2 / pi / q; j = np.arange(q); U = fourier(q)
    f = rule((j + .5) * Lx / q, ef, Lx); G = (U * rule((j + .5) * Lz / q, eg, Lz)) @ U.conj().T
    y = (np.arange(700) + .5) / 700; v = [2 * np.maximum(abs(rule(y * Lx, ef, Lx))[:, None], abs(rule(y * Lz, eg, Lz))).mean()]
    for p in range(1, int(nsig * s / dk) + 2):
        F = np.diag(f[(p * j) % q]); v.append((absum(F + G) + absum(F - G)) / q)
    ks = dk * np.arange(len(v)); x = np.linspace(0, ks[-1], 8001); w = np.exp(-x * x / 2 / s / s); w[0] /= 2
    return ((w * CubicSpline(ks, v)(x)).sum() / w.sum() - 2) * Lx * Lz / len(ef) / len(eg)


if __name__ == "__main__":
    print("1. comparison lemma: constant R(b), and random binary rules (ratio to the claimed bound, must be <= 1)")
    print("   R(b):", {b: round(R(b), 4) for b in (.25, .3, .35, .4, .5)}); assert R(.5) < 1 + 1e-9
    worst = {}
    for b in (.3, .35, .5):
        w = 0
        for _ in range(300):
            n = rng.integers(1, 6); gaps = rng.gamma(rng.choice([.5, 1, 4]), 2., 2 * n) + .02; e = np.cumsum(gaps); L = e[-1] + rng.uniform(.02, 15)
            x = (np.arange(3000) + .5) * L / 3000; far = max(1, int(12 / L) + 1)
            fb = sum(sum((-1)**i * np.exp(-(x - z - m * L)**2 / 2 / b) for i, z in enumerate(e)) for m in range(-far, far + 1)) * 2 / sqrt(2 * pi * b)
            f1 = -np.ones_like(x)
            for m in range(-far, far + 1):
                for p, q in zip(e[::2], e[1::2]): f1 += 2 * (ndtr(x - p - m * L) - ndtr(x - q - m * L))
            w = max(w, abs(fb).mean() / (R(b) * sqrt(pi) / 2 * (1 - f1**2).mean()))
        worst[b] = round(w, 4)
    print("   worst ratio:", worst); assert max(worst.values()) <= 1.0005

    print("2. sector bounds on random rules: (i) all k, with loss and commutator; (ii) |k|<=2, loss only")
    bad = [-9., -9., -9.]; q = 61; L = 14.; j = np.arange(q); U = fourier(q)
    for _ in range(25):
        ef, eg = (np.sort(rng.uniform(0, L, 2 * rng.integers(1, 4))) for _ in "ab"); X = (j + .5) * L / q
        f, g = rule(X, ef, L), rule(X, eg, L); G = (U * g) @ U.conj().T
        for p in (1, 3, 8, 14, 25):
            k = p * L * L / 2 / pi / q; F = np.diag(f[(p * j) % q]); S = (absum(F + G) + absum(F - G)) / q; P, Q = np.eye(q) - F @ F, np.eye(q) - G @ G
            mn = np.minimum((1 - f * f)[:, None], 1 - g * g).mean(); err = np.trace(P + Q).real - absum(P - Q)
            bad[0] = max(bad[0], S - 2 + .5 * mn - .5 * nuc(F @ G - G @ F) / q); bad[1] = max(bad[1], mn - err / q)
            if k <= 2: bad[2] = max(bad[2], S - 2 + np.mean(1 - rule(X, ef, L, 1 - k / 2)**2) * np.mean(1 - rule(X, eg, L, 1 - k / 2)**2))
    print("   largest violation of (i), of the overlap step, of (ii):", np.round(bad, 4)); assert max(bad) < 1e-3

    print("3. upper bound on the critical constant")
    c0 = brentq(lambda c: ratio(c, .65) - 1, .5, .6); print(f"   threshold {c0:.4f} at a=0.65; ratio at c=0.55: {ratio(.55, .65):.4f}"); assert ratio(.55, .65) < 1
    s = 1 / (2 * .585**2); z = 2 / s; ph = exp(-z * z / 2) / sqrt(2 * pi); Q2 = erfc(z / sqrt(2))
    gain, loss = .55 * s * s * (2 * z * ph + Q2), 4 / pi * (1 - Q2 - s * (1 / sqrt(2 * pi) - ph) + .5 * Q2)
    print(f"   by hand, a=b=1/2, c=0.585: gain {gain:.4f} < loss {loss:.4f}"); assert gain < loss and Nbar(4) < .55 * 16

    print("4. sector monotonicity S_k(noise 1) >= S_{k+d}(noise 1+d/2) at period 26, q=211")
    u = 26**2 / 2 / pi / 211; r = [(round(p * u, 2), round(low(26, p, 211) - low(26, p + 3, 211, 1 + 1.5 * u), 4)) for p in (2, 6, 12, 30, 61, 90)]
    print("   (k, margin):", r); assert min(m for _, m in r) > 0

    print("5. certified lower bounds on the limiting CHSH value of one square wave")
    for a in ((.25, 26, .03, 120, 180, 600), (.28, 34, .02, 150, 220, 600), (.285, 34, .01, 150, 240, 900), (.288, 42, .005, 150, 300, 1200)):
        v, n = certified(*a); print(f"   c={a[0]}, period {a[1]}: E S >= {v:.6f}  ({n} sectors)"); assert v > 2

    print("6. attempts to beat 0.2909: excess per corner at c=0.2909 (positive would kill the conjecture)")
    c = .2909; out = {f"square {L}": excess(c, [0, L / 2], L, [0, L / 2], L) for L in (18, 26, 36, 44)}
    out.update({f"duty {l}/{l + 45} against 22/44": excess(c, [0, l], l + 45, [0, 22], 44) for l in (3, 6, 11)})
    out.update({f"double steps, gap {l}": excess(c, [0, l, 2 * l, 3 * l], 3 * l + 40, [0, 22], 44) for l in (5, 12)})
    out["both duty 10/50, 15/55"] = excess(c, [0, 10], 50, [0, 15], 55)
    for k, v in out.items(): print(f"   {k}: {v:.3f}")
    assert max(out.values()) < 0

    print("7. one isolated corner: exact, and the stronger bound S^2 <= 2 tr(F^2+G^2) + 2 tr|(F-G)(F+G)|")
    ks = np.array([.6, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 13, 17, 22, 30]); A = []
    for k in ks:
        D = 200 if k > 1 else 300; L = sqrt(2 * pi * k * D); x = (np.arange(D) + .5) * L / D; f = rule(x, [0, L / 2], L); U = fourier(D)
        F = np.diag(f); G = (U * f) @ U.conj().T; w = L * L / 4 / D
        A.append(((absum(F + G) + absum(F - G) - 2 * D) * w, .5 * w * (nuc((F - G) @ (F + G)) - np.trace(2 * np.eye(D) - F @ F - G @ G).real)))
    A = np.array(A); x = np.linspace(0, 30, 12001)
    for i, name in enumerate(("exact", "bound")):
        sp = CubicSpline(np.r_[0, ks], np.r_[[-8, -7.0449][i], A[:, i]]); print(f"   {name}: critical c {brentq(lambda c: np.average(sp(x), weights=np.exp(-2 * x * x * c**4)), .27, .5):.4f}")
    print(f"time {time.time() - T0:.0f} s")
