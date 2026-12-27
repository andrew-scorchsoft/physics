"""Check D80 limiting calculations. No finite sprinklings. Python 3, numpy, scipy."""
from math import asin, exp, pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import betainc, roots_legendre
from scipy.stats import chi2

GAMMA = 4 * 1.259323972  # R = 4, midpoint of the G21 enclosure


def square(t, order=144):
    # Direct rule on the transverse unit square.
    x, w = roots_legendre(order)
    x = x / 2
    mass = w * np.exp(-4 * np.log((0.5 + x) * (0.5 - x))**2)
    mass /= mass.sum()
    y, z = np.meshgrid(x, x)
    q = 4 * (z**2 - y**2)
    base = np.outer(mass, mass) * np.exp(t * q)
    return np.array([(base * q**j).sum() for j in range(3)])


def separated(t):
    # Substitute u = 4 z^2. Integrate the independent factors separately.
    def factor(c, j):
        def integrand(u):
            return u**j * exp(c*u - 4*np.log((1-u)/4)**2)
        return quad(
            lambda u: integrand(u) if u < 1 else 0.0, 0, 1,
            weight="alg", wvar=(-0.5, 0.0), epsabs=2e-17, epsrel=2e-13)[0]
    a, b, c = (factor(t, j) for j in range(3))
    d, e, f = (factor(-t, j) for j in range(3))
    return np.array([a*d, b*d-a*e, c*d-2*b*e+a*f]) / factor(0, 0)**2


def success(n, q, b=1):
    odds = exp(GAMMA*abs(b)*q)
    exact = betainc(n/2, n/2, odds/(1+odds))
    # Integrate conditional success on the radius, independently of beta CDF.
    second = quad(lambda x: 2*x*chi2.pdf(x*x, n)*chi2.cdf(odds*x*x, n),
                  0, np.inf, epsabs=2e-13, epsrel=2e-13)[0]
    assert abs(exact-second) < 2e-11
    return exact


if __name__ == "__main__":
    print("b    variance ratio     covariance      crossing offset   product success")
    for b in (0, 0.5, 1, 2, 4, 8):
        t = GAMMA*b/2
        a = square(t)
        np.testing.assert_allclose(a, separated(t), rtol=2e-10, atol=1e-13)
        np.testing.assert_allclose(a, square(-t)*[1, -1, 1], atol=1e-13)
        v, c, u = a
        print(f"{b:3g} {v:16.10f} {c:14.10f} {-np.log(v)/(2*GAMMA):17.10f}"
              f" {0.5+asin(c/sqrt(v*u))/pi:17.10f}")
    print("pairs, q=1/4 bound, q=1 supremum (|b|=1)")
    for n in (1, 2, 4, 8, 16):
        print(n, success(n, 0.25), success(n, 1))

    # Transverse mass of Q>1/4, exploiting all four quadrants.
    def weight(x):
        return exp(-4*np.log(0.25-x*x)**2) if x < 0.5 else 0.0

    def integral(f, low, high):
        return quad(f, low, high, epsabs=1e-25, epsrel=1e-11)[0]

    q = 0.25
    area = integral(weight, 0, 0.5)**2
    vertical = integral(
        lambda z: weight(z)*integral(weight, 0, sqrt(z*z-q/4)),
        sqrt(q)/2, 0.5) / area
    horizontal = integral(
        lambda y: weight(y)*integral(weight, sqrt(y*y+q/4), 0.5),
        0, sqrt(1-q)/2) / area
    assert abs(vertical-horizontal) < 1e-12
    print("mass and minimum peak for eight pairs", vertical, sqrt(8/vertical))
    centres = [(y, z) for y in (-0.105, -0.035, 0.035, 0.105)
               for z in (0.31, 0.365)]
    radius = 0.02
    assert min(4*((z-radius)**2-(abs(y)+radius)**2) for y, z in centres) > q
    points = centres + [(-y, -z) for y, z in centres]
    points += [(z, y) for y, z in points]
    assert all(np.hypot(x-u, y-v) > 2*radius for i, (x, y) in enumerate(points)
               for u, v in points[:i])
