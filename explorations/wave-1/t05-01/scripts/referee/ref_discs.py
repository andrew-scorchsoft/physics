"""Referee check of the disc pair, in real space (no Bessel integrals, no code
shared with the author). Run: python ref_discs.py  (a few seconds)

Two unit-mass discs, radius 1, thickness T, centres h apart along the axis.
Energy of body with a copy displaced by (sideways d, axial h):
   U(d,h) = int d^2s  A(|s-d|) W(|s|,h)
A = overlap area of two unit discs over pi^2 (closed form),
W = 1/r averaged over both thicknesses (closed form second antiderivative).
G = [U(0,0)-U(d,0)] / [U(0,h)-U(d,h)], both bodies shifted by the same d.
"""
import numpy as np

def lens(s):
    s = np.minimum(np.abs(s), 2.0)
    return (2*np.arccos(s/2) - s/2*np.sqrt(np.maximum(4 - s*s, 0)))/np.pi**2

def F(z, s):                       # F'' = 1/sqrt(s^2+z^2)
    return z*np.arcsinh(z/s) - np.sqrt(s*s + z*z)

def W(s, h, T):                    # average of 1/r over two slabs of thickness T
    return (F(h + T, s) - 2*F(h, s) + F(h - T, s))/T**2

def panels(edges, n):
    x, w = np.polynomial.legendre.leggauss(n)
    a, b = np.array(edges[:-1]), np.array(edges[1:])
    X = ((b - a)[:, None]*x/2 + ((a + b)/2)[:, None]).ravel()
    return X, ((b - a)[:, None]*w/2).ravel()

def U(d, h, T, n=40, m=600):
    top = 2 + d
    e = [0] + list(np.geomspace(1e-6, 0.05, 14)) + list(np.linspace(0.05, top, 41)[1:])
    if abs(2 - d) < top and 2 - d > 0:
        e = sorted(set(e + [2 - d]))
    s, ws = panels(e, n)
    th = (np.arange(m) + 0.5)*np.pi/m
    A = lens(np.sqrt(s[:, None]**2 + d*d - 2*s[:, None]*d*np.cos(th))).mean(1)*2*np.pi
    return np.sum(ws*s*A*W(s, h, T))

def G(T, gap, d, **k):
    h = T + gap
    return (U(0, 0, T, **k) - U(d, 0, T, **k))/(U(0, h, T, **k) - U(d, h, T, **k))

if __name__ == "__main__":
    # planted check: far apart point-like limit, U(0,h) -> 1/h
    print("far limit U(0,50)*50 =", U(0, 50, .1)*50)
    print("zero-thickness disc self energy, 16/(3 pi) =", 16/(3*np.pi), U(0, 0, 1e-4))
    for args in [(.1, .1, 1.), (.05, .05, 1.), (1., .1, 1.), (.1, .1, 0.02), (.1, .1, .5), (.1, .1, 2.), (.1, .1, 5.),
                 (.2, .1, 1.), (.1, .2, 1.)]:
        print("T,gap,shift =", args, " G = %.6f  (finer %.6f)" % (G(*args), G(*args, n=60, m=2400)))
