"""Finite AdS trials. Run with numpy, scipy and sympy. No observational data."""
from math import exp, gamma, pi, sqrt
import numpy as np
import sympy as sp
from scipy.integrate import quad


def area(d, radius, q):
    # Direct hemisphere integral in angle: z=R sin(theta), rho=R cos(theta).
    omega = 2*pi**((d-1)/2)/gamma((d-1)/2)
    def integrand(t):
        return (np.cos(t)**d * np.sin(t) *
                q((radius*np.sin(t))**2))
    return omega * radius**d/2 * quad(integrand, 0, pi/2, epsabs=1e-12,
                                     epsrel=1e-12, limit=200)[0]


def check_warp():
    # Exact spatial sectional curvatures via proper radial differentiation.
    z, u = sp.symbols("z u", positive=True)
    a = sp.Function("a")(z)
    B = 1+u*a
    H = -1/sp.sqrt(B)
    radial_K = -z/sp.sqrt(B)*sp.diff(H, z)-H**2
    for d in range(2, 8):
        R = (d-1)*(2*radial_K-(d-2)*H**2)
        actual = sp.diff(R, u).subs(u, 0)/2
        target = -(d-1)*z**(d+1)*sp.diff(a/z**d, z)/2
        assert sp.simplify(actual-target) == 0
        for power in (0, 1, 3):
            for r in (0.35, 0.8, 1):
                p = (d-1)/2
                exact = (pi**p * gamma(power+1)*gamma(p+1) /
                         (2*gamma(p)*gamma(p+power+2)) * r**(d+2*power))
                assert np.isclose(area(d, r, lambda y: y**power), exact,
                                  atol=1e-15, rtol=2e-11)
    print("curvature and 54 independent hemisphere moments OK")


def check_collision():
    x = sp.Symbol("x")
    u = x-sp.Rational(1, 2)
    trial = u*sp.exp(1-1/(1-16*u**2))
    assert sp.diff(trial, x, 3).subs(x, sp.Rational(1, 2)) == -96
    inside = sp.lambdify(x, -sp.diff(trial, x, 2)/2, "math")
    def q(y):
        return inside(y) if .25 < y < .75 else 0.
    for y in (.125, .5, .625, .95):
        truth = float(trial.subs(x, y)) if .25 < y < .75 else 0.
        raw = area(3, sqrt(y), q)
        assert abs(raw+pi*truth/(4*sqrt(y))) < 2e-11
        print("R^2", y, "raw area", raw)
    assert abs(area(3, sqrt(.625), q)+pi*exp(-1/3)/(32*sqrt(.625))) < 2e-11
    # Changing dimension changes the kernel, so this profile no longer cancels.
    assert abs(area(2, sqrt(.5), q)) > 1e-3


def check_noise():
    # f=x, F=x^4/24. Analytic calibration outside the zero-collar subclass.
    # The backward stencil sees all errors with the adverse sign at x=1.
    old = None
    for N in (16, 32, 64, 128, 256):
        r = 1/N
        eps = r**4 / 20
        x = 1-r*np.arange(4)
        weights = np.array([1, -3, 3, -1])
        area0 = -pi/4*x**3.5/24
        area1 = area0 + eps*np.sign(weights)
        estimate = np.dot(weights, -4/pi*np.sqrt(x)*area1)/r**3
        err = 1-estimate
        expected = 1.5*r+4*eps/(pi*r**3)*np.dot(abs(weights), np.sqrt(x))
        assert abs(err-expected) < 1e-8
        if old is not None:
            assert 1.9 < old/err < 2.1
        old = err
        print("N", N, "raw area tolerance", eps, "endpoint error", err)


if __name__ == "__main__":
    check_warp()
    check_collision()
    check_noise()
