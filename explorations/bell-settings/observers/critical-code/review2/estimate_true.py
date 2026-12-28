"""Second referee: estimate (not a bound) of the limiting CHSH value E_k S_k for one square wave of
period L per axis, by a method different from the certified bound: exact sector values at rational
points, computed by averaging over the fibres of the rational rotation algebra (midpoint rule in both
phases, point values of f_1, no cell averaging), then a monotone spline in k and Gaussian quadrature.
numpy/scipy only, one core, under two minutes.   python estimate_true.py [L]   (default 42)"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys, time
import numpy as np
from math import gcd, pi, sqrt, erf
from scipy.special import ndtr
from scipy.interpolate import PchipInterpolator, CubicSpline


def f1(x, L, v=1.0):
    out = -np.ones_like(np.asarray(x, float))
    for m in range(-4, 5):
        out += 2 * (ndtr((x + L / 4 - m * L) / sqrt(v)) - ndtr((x - L / 4 - m * L) / sqrt(v)))
    return out


def S_exact(L, p, q, nt=3):
    j = np.arange(q); h = L / q; om = np.exp(2j * pi * np.outer(j, j) / q) / sqrt(q); tot = 0.0
    for a in range(nt):
        F = np.diag(f1(((p * j) % q) * h + (a + .5) / nt * h, L))
        for b in range(nt):
            G = (om * f1(j * h + (b + .5) / nt * h, L)) @ om.conj().T
            tot += sum(np.abs(np.linalg.eigvalsh(F + sg * G)).sum() for sg in (1, -1))
    return tot / (q * nt * nt)


if __name__ == "__main__":
    T0 = time.time(); L = float(sys.argv[1]) if len(sys.argv) > 1 else 42.0; u = L * L / 2 / pi
    pts = {u / 700: (1, 700), u / 450: (1, 450)}
    for t in np.r_[np.linspace(1.0, 3, 9), np.linspace(3.5, 40, 74)]:
        best = None
        for q in range(40, 301):
            p = round(t / u * q)
            if p >= 1 and gcd(p, q) == 1 and (best is None or abs(u * p / q - t) < abs(best[0] - t) - 1e-9):
                best = (u * p / q, p, q)
        pts[best[0]] = best[1:]
    ks = sorted(pts); vals = [S_exact(L, *pts[k]) for k in ks]
    x = np.sort(np.abs(f1((np.arange(4000) + .5) / 4000 * L, L))); n = len(x)
    S0 = 2 * np.mean(x * (2 * np.arange(1, n + 1) / n - 1 / n))      # k = 0: 2 E max(|f(x)|,|f(z)|)
    ks = np.r_[0, ks]; vals = np.r_[S0, vals]
    print(f"period {L:g}: {len(ks)} sector values, S_0 = {S0:.6f}, S at k = 10, 20: {np.interp(10, ks, vals):.5f}, {np.interp(20, ks, vals):.5f}")
    for c in (0.28, 0.285, 0.288, 0.289, 0.29, 0.2909):
        s = 1 / (2 * c * c); kk = np.linspace(0, ks[-1], 200001); w = 2 * np.exp(-kk * kk / 2 / s / s) / sqrt(2 * pi) / s
        e1 = np.trapezoid(w * PchipInterpolator(ks, vals)(kk), kk); e2 = np.trapezoid(w * CubicSpline(ks, vals)(kk), kk)
        print(f"   c = {c}: E_k S_k approx {e1:.6f} (pchip), {e2:.6f} (cubic spline)")
    print(f"time {time.time() - T0:.0f} s")
