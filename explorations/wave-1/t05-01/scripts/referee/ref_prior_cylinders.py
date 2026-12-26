"""Recomputes the earlier flipped-pair example: Al-Jiddah, Zenodo 10.5281/zenodo.25304596 (16 December 2026),
section 3.1, table 3.1. Two graded cylinders, radius 1 mm, length 200 mm, dense ends facing across 0.05 mm,
both shifted along the axis. No smearing, small-shift limit. Run: python ref_prior_cylinders.py (about 1 s)"""
import numpy as np
g, w = np.polynomial.legendre.leggauss(60)
def quad(e):
    e = np.array(e); l, r = e[:-1, None], e[1:, None]
    return ((r - l)*g/2 + (l + r)/2).ravel(), ((r - l)*w/2).ravel()
th, wt = quad(np.linspace(0, np.pi/2, 5)); s, ws = 2*np.sin(th), wt*2*np.cos(th)
def K(y):                                                        # equation 3.2, mutual energy of unit discs
    y = np.asarray(y, float)[..., None]
    return 3/8*np.sum(ws*np.sqrt(4 - s*s)*s*s/(np.sqrt(s*s + y*y) + y), -1)
p = np.polynomial.Polynomial([1, -6, 15, -10]); dp = p.deriv()
u, wu = quad([0, 1e-4, 1e-3, 1e-2, .05, .2, .5, 1]); m = wu*dp(u); T = 200.
def self_energy():
    # double integral with a kink on the diagonal: inner integral split at u
    tot = 1 + 2*np.sum(m*K(T*u))
    for ui, mi in zip(u, m):
        cut = sorted({0., ui, 1., *[c for d in (1e-4, 1e-3, 1e-2, .1) for c in (ui - d, ui + d) if 0 < c < 1]})
        v, wv = quad(cut); tot += mi*np.sum(wv*dp(v)*K(T*abs(v - ui)))
    return tot
a = self_energy()
def cross(d): return 1*K(d) + 2*np.sum(m*K(d + T*u)) + m@K(d + T*(u[:, None] + u[None, :]))@m
c = cross(.05)
print("self %.8f (printed there: 0.98837713)   cross %.8f (printed: 0.82901093)" % (a, c))
print("G = self/cross = %.5f, below sqrt(2) = 1.41421: %s" % (a/c, a/c < 2**.5))
