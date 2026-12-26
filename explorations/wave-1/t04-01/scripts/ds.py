"""Spectral dimension of an inverse propagator F(x), x = p^2, in d dimensions.

P(s) = integral d^dp exp(-s F(p^2)),  d_s(s) = -2 dlnP/dlns = 2 s <F>.
The integral is done in u = ln x with the trapezium rule, which converges
exponentially fast for these integrands. Halving the step gives the error.
"""
import numpy as np


def ds(F, s, d, h=0.01, lo=-160.0, hi=160.0):
    """Return (d_s, d + 2s<F - xF'>, error estimate) for one scale s."""
    def run(h, off=0.0):
        u = np.arange(lo + off, hi, h)
        x = np.exp(u)
        f = F(x)
        w = 0.5 * d * u - s * f
        w = np.where(np.isfinite(w), w, -np.inf)
        m = w.max()
        if w[0] > m - 30 or w[-1] > m - 30:
            raise ValueError("integral not converged in the window")
        e = np.exp(w - m)
        n = e.sum()
        return 2 * s * np.where(e > 0, f * e, 0).sum() / n, n * h, m
    a, na, m = run(h)
    b, nb, _ = run(h, h / 2)
    val = 0.5 * (a * na + b * nb) / (0.5 * (na + nb))
    return val, abs(a - b)


def positive_G(rng, massless=True, contact=False):
    """A random positive density: poles, box continua and power-law tails."""
    n = rng.integers(1, 7)
    m = 10 ** rng.uniform(-5, 5, n)
    w = 10 ** rng.uniform(-3, 3, n) * m ** rng.choice([0, 1], n)
    z = 10 ** rng.uniform(-2, 1) if massless else 0.0
    k = rng.integers(0, 3)
    a = 10 ** rng.uniform(-4, 4, k)
    b = a * 10 ** rng.uniform(0.1, 3, k)
    r = 10 ** rng.uniform(-3, 2, k)
    q = rng.uniform(0.15, 0.95)          # tail G ~ x^(-q), positive density
    t = 10 ** rng.uniform(-3, 2) if rng.random() < 0.5 else 0.0
    M = 10 ** rng.uniform(-3, 3)
    c = 0.0

    def F(x):
        G = z / x + c + t * (x + M) ** (-q)
        for mi, wi in zip(m, w):
            G = G + wi / (x + mi)
        for ai, bi, ri in zip(a, b, r):   # box: ri on a<mu<b
            G = G + ri * np.log1p((bi - ai) / (x + ai))
        return 1 / G
    return F
