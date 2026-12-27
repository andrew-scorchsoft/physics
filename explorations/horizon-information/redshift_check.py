"""Integrate the light and source travel times before estimating the drift.

Python 3 with NumPy and SciPy. These checks use fixed backgrounds only.
"""
from math import exp, log, sqrt, sinh
from scipy.integrate import quad
from scipy.optimize import brentq


def integral(f, a, b):
    return quad(f, a, b, epsabs=2e-14, epsrel=2e-14)[0]


def derivs(fun, x, h):
    v = [fun(x + i*h) for i in (-2, -1, 0, 1, 2)]
    return ((v[0] - 8*v[1] + 8*v[3] - v[4])/(12*h),
            (-v[0] + 16*v[1] - 30*v[2] + 16*v[3] - v[4])/(12*h*h))


def gap(records):
    (a, ya), (b, yb), (c, yc) = sorted(records)
    return ya + (yc-ya)*(b-a)/(c-a) - yb


def schwarzschild(E, r_o):
    # M = 1. Use r as parameter, integrate separate source and light paths.
    f = lambda r: 1 - 2/r
    v = lambda r: sqrt(E**2 - f(r))
    alpha = sqrt(f(r_o))
    out = []
    for w0 in (.04, .085, .13):
        r = 2/(1 - 2*alpha*E*w0 + alpha**2*w0**2)
        assert 2 < r < r_o
        # Travel time differences relative to a common central ray.
        T = lambda x: integral(lambda z: -1/v(z), r, x)
        u = lambda x: alpha*(integral(lambda z: -E/(v(z)*f(z)), r, x)
                             + integral(lambda z: 1/f(z), x, r))
        h = (r-2)*.0015
        a, b = derivs(T, r, h)
        p, q = derivs(u, r, h)
        w = a/p
        K = (q/p-b/a)/p
        assert abs(w-w0) < 2e-10 and abs(K-1/(alpha*r*r)) < 2e-8
        out.append((w, sqrt(K)))
    D = gap(out)
    expected = alpha**1.5 * .045**2 / 2
    assert D > 0 and abs(D-expected) < 3e-8
    return D


def cosmology(dust):
    # H_infinity = 1. Choose the comoving distance by T_star = 1.
    a = (lambda t: sinh(1.5*t)**(2/3)) if dust else exp
    H = (lambda t: 1 + 2/(exp(3*t)-1)) if dust else (lambda t: 1)
    inv = lambda t: 1/a(t)
    chi = integral(inv, 1, 40)
    T = lambda u: brentq(lambda t: integral(inv, t, u) - chi,
                         .2, 1.01, xtol=1e-15)
    out = []
    for u in (3., 3.7, 4.6):
        w, second = derivs(T, u, .005)
        K = -second/w
        assert abs(w - a(T(u))/a(u)) < 1e-9
        assert abs(K - (H(u)-w*H(T(u)))) < 3e-8
        if not dust:
            assert abs(T(u) + log(exp(-u)+chi)) < 1e-12
        out.append((w, sqrt(K)))
    D = gap(out)
    assert D < 0
    return D


if __name__ == "__main__":
    for energy in (.25, 1., 1.8):
        for receiver in (7., 60.):
            print("Schwarzschild, E and r_o", energy, receiver,
                  "chord gap", schwarzschild(energy, receiver))
    print("de Sitter chord gap", cosmology(False))
    print("Dust and vacuum chord gap", cosmology(True))

