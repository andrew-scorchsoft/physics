"""Real-space endpoint check for D58 (numerical only). Python 3, NumPy, SciPy.
Run python3 direct_mass.py or python3 direct_mass.py --fine.
"""
import argparse
from math import factorial, gamma, pi

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import erfc, j0, j1, roots_legendre, y1

C = pi / 24
KAPPA = 170737 * np.sqrt(6) / (8 * 79403)
RATE = 1.259323972
B = np.array([1, -11.162625, 34.121125, -54.2645, 47.01, -16.704]) * 80000 / 79403
COEF = B / np.array([factorial(k) for k in range(len(B))])


def gauss(a, b, n, panels=1):
    x, w = roots_legendre(n)
    step = (b - a) / panels
    return (a + step * (np.arange(panels)[:, None] + (x + 1) / 2).ravel(),
            np.tile(w, panels) * step / 2)


def radial(limit, fine):
    # Spectral density on the upper lip by a separate Bessel quadrature.
    edges = [1e-5, .001, .01, .1, 1, 5, 12, 18, 21, 22, 23, 24, 25, 26,
             29, 36, 45, 60, 80, 110, 150, 200, 280, 360, 480, 625]
    p, weights = np.concatenate([
        gauss(lo, hi, (40 if fine else 28) + int(limit * (np.sqrt(hi)-np.sqrt(lo)) / 2))
        for lo, hi in zip(edges, edges[1:])
    ], axis=1)
    mass = np.sqrt(p)
    t, dt = gauss(0, 5, 192 if fine else 144)
    z = C * t**4
    f = np.exp(-z) * np.polynomial.polynomial.polyval(z, COEF)
    phase = mass[:, None] * t
    transform = (2 * pi**2 / mass) * ((y1(phase) + 1j * j1(phase)) @ (dt * t*t * f))
    density = -(1 / (1 - transform)).imag / pi
    weights *= density
    print("Cut sum rule residual %+.3g" % (weights.sum() + 1 / KAPPA))

    # Both splines take proper time as their argument.
    n = 192 if fine else 96
    t = np.arange(limit * n + 1) / n
    values = []
    for x in np.array_split(t, limit):
        phase = np.maximum(x[:, None], 1e-12) * mass
        r = -(j1(phase) / phase) @ (p * weights) / (4 * pi)
        primitive = (j0(phase) - 1) @ weights / (2 * pi)
        values.append([r, primitive])
    return [CubicSpline(t, row) for row in np.concatenate(values, axis=1)]


def count_profile(x):
    # Upper incomplete gamma at half-integers via its recurrence.
    h = np.zeros_like(B)
    poly = -COEF.copy()
    e = 0
    for k in range(len(B)):
        if k:
            h *= k - .5
            h[k-1] += 1
        d = ((B[k+1] if k+1 < len(B) else 0) - B[k]) / factorial(k)
        e -= d * gamma(k+.5)
        poly[1:] -= d * h[:-1]
    z = np.minimum(x * np.sqrt(C), 30)
    return (np.exp(-z*z) * np.polynomial.polynomial.polyval(z*z, poly)
            + z * e * erfc(z)) / (2 * C)


def run(fine):
    limit, order, tail, nw, nv, ny = ((48, 14, 18, 12, 88, 36) if fine
                                      else (24, 10, 14, 10, 48, 24))
    r, primitive = radial(limit, fine)
    # Uniform panels in proper time above 1 and in log proper time below 1.
    t1, h1 = gauss(-tail, 0, nw, tail//2)
    t2, h2 = gauss(1, limit, order, limit-1)
    t = np.r_[np.exp(t1), t2]
    s = t*t
    ds = 2*t * np.r_[np.exp(t1)*h1, h2] * (2*pi / RATE**2)
    u, du = gauss(-tail, tail, nw, tail)
    w = np.exp(u)
    dw = w*du
    angle, dangle = gauss(0, pi, nv)
    v = (1 - np.cos(angle)) / 2
    dv = np.sin(angle)*dangle / 2
    y, dy = gauss(0, 1, ny)
    grid = np.linspace(0, 18, 4097)
    profile = CubicSpline(grid, count_profile(grid))
    visit = r(t)
    direct = pi/2 * w/(1+w) * count_profile(s[:, None]*(1+w))
    prop = np.zeros_like(direct)
    # Integrate in y=(v+w)x, dropping only the region y>18 in this term.
    for a, weight in zip(v, dv):
        q = w + a
        top = np.minimum(s[:, None]*q, 18)
        subtotal = np.zeros_like(top)
        for node, h in zip(y, dy):
            x = node * top
            subtotal += h * profile(x) * primitive(np.sqrt((1-a)*(s[:, None] - x/q)))
        prop += (pi/2)**2 * weight * w/(q*q) * top * subtotal

    kernel = dw[:, None]*dw / (2 + w[:, None] + w)**2
    print("cut      vv           vd           vp           dd           dp           pp           m          inner       inner²/m")
    for cut in (8, 16, 24, 32, 48):
        if cut > limit:
            break
        h = ds * (t <= cut)

        def cross(a):
            return ((visit*h) @ a) @ (dw / (2+w)**2)

        def pair(a, b):
            return np.sum(((a * h[:, None]) @ kernel) * b)

        vv = np.sum(h * visit**2 / 4)
        vd, vp = cross(direct), cross(prop)
        dd, dp, pp = pair(direct, direct), pair(direct, prop), pair(prop, prop)
        inner = vv + vd + vp
        m = vv + 2*(vd + vp + dp) + dd + pp
        print("%3d" % cut, *(f"{x:12.8f}" for x in
              (vv, vd, vp, dd, dp, pp, m, inner, inner**2/m)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fine", action="store_true")
    run(parser.parse_args().fine)
