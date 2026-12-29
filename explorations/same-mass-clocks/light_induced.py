#!/usr/bin/env python3
"""D259 Track D. One-loop induced Einstein term with a proper-time cutoff.
Reads the curvature coefficient k1 (heat kernel = k0 + k1 R s + ...) from exact spectra on
the unit four-sphere (R=12), then counts the Standard Model. 1/G = Lambda^2 str(k1)/(2 pi)."""
import numpy as np
from math import pi, sqrt
V, R = 8*pi**2/3, 12.
l = np.arange(0, 4000, dtype=float)
sc = lambda s: np.sum((l+1)*(l+2)*(2*l+3)/6*np.exp(-s*l*(l+3)))
di = lambda s: np.sum(8*(l+1)*(l+2)*(l+3)/6*np.exp(-s*(l+2)**2))
L = l[1:]; vt = lambda s: np.sum(L*(L+3)*(2*L+3)/2*np.exp(-s*(L+1)*(L+2)))
mx = lambda s: vt(s)-sc(s)                       # transverse vector + longitudinal - 2 ghosts
def k(tr):
    s = np.linspace(.004, .03, 14); y = np.array([16*pi**2*x*x/V*tr(x) for x in s])
    c = np.polynomial.polynomial.polyfit(s, y, 5); return c[0], c[1]/R
got = {}
for name, tr, want in (("real scalar, xi=0", sc, 1/6), ("Dirac spinor", di, -1/3), ("Maxwell field", mx, -2/3)):
    a, b = k(tr); got[name] = b; print(f"{name:20s} k0={a:.6f} k1={b:+.6f} (expected {want:+.6f})"); assert abs(b-want) < 1e-4
print("Contribution to 12 pi/(G Lambda^2): scalar 1-6xi, Weyl +1, Dirac +2, vector -4")
MP = 1.220890e19
for lab, n0, nw, n1, xi in (("SM, 45 Weyl, xi=0", 4, 45, 12, 0), ("SM + 3 right neutrinos", 4, 48, 12, 0),
                            ("SM, 45 Weyl, xi=1/6", 4, 45, 12, 1/6), ("SM, 45 Weyl, xi=1", 4, 45, 12, 1.)):
    c = n0*(1-6*xi)+nw-4*n1
    print(f"{lab:26s} sum={c:+.0f}", f"Lambda={sqrt(12*pi/c)*MP:.2e} GeV" if c > 0 else "negative induced 1/G: gravity repels")
