"""D360. Check CUTOFF.md independently of the other lattice scripts."""
from math import isclose, log, pi, exp
from scipy.integrate import quad
from itertools import product

import numpy as np
from scipy.special import roots_legendre
import sympy as sp


def check_algebra():
    c, d, h, w, e = sp.symbols("c d h w e", positive=True)
    u = sp.Matrix([[c + h, -h], [-h, d + h]])
    r = c + h*d/(d+h)
    assert sp.cancel(u.det() - (d+h)*r) == 0
    assert sp.cancel(u.inv()[0, 0] - 1/r) == 0
    a = w/(4*r)
    one_image = 16*(1-(1+a)*sp.exp(-a))/w**2
    assert sp.simplify(one_image.diff(c) + sp.exp(-a)/r**3) == 0
    assert sp.limit(one_image, c, sp.oo) == 0
    tail = ((c+2*e)**-2 - c**-2)/2
    assert sp.cancel(tail.diff(c)+(c+2*e)**-3-c**-3) == 0
    assert sp.limit(tail, c, sp.oo) == 0
    subloop = tail.subs(c, e)
    assert sp.cancel(subloop + 4/(9*e**2)) == 0
    # Dimensionless zero image. Integrate the first variable explicitly
    # and verify a primitive for the second.
    zero_tail = (c*d+2*(c+d))**-2/(2*(d+2))
    assert sp.cancel(zero_tail.diff(c)+(c*d+2*(c+d))**-3) == 0
    assert sp.limit(zero_tail, c, sp.oo) == 0
    first = zero_tail.subs(c, 1)
    primitive = sp.log((d+2)/(d+sp.Rational(2, 3)))/32 - 1/(24*d+16)
    assert sp.cancel(first - primitive.diff(d)) == 0
    assert sp.limit(primitive, d, sp.oo) == 0
    assert sp.simplify(-primitive.subs(d, 1) - sp.Rational(1, 40)
                       - sp.log(sp.Rational(5, 9))/32) == 0
    # Use the entire tadpole in the subgraph subtraction.
    assert sp.cancel(-sp.Rational(1, 4) - e**2*subloop - sp.Rational(7, 36)) == 0


def check_poisson(radius):
    """Compare direct momentum sums and winding sums before time integration."""
    area, x, y = 1.7, 0.37, 1.1
    metric = area/y * np.array([[1., x], [x, x*x+y*y]])
    pairs = np.array(list(product(range(-radius, radius+1), repeat=2)))

    def gram(g):
        vec = pairs @ np.linalg.cholesky(g)
        return vec @ vec.T

    kk = gram((2*pi)**2 * np.linalg.inv(metric))
    wind = gram(metric)
    p = np.diag(kk)
    w = np.diag(wind)
    for c, d, h in [(0.095, 0.22, 0.08), (0.17, 0.12, 0.0),
                    (0.08, 0.09, 0.16)]:
        det = c*d+h*(c+d)
        direct = ((c+h)*p[:, None] + (d+h)*p[None, :] - 2*h*kk)
        dual = ((d+h)*w[:, None] + (c+h)*w[None, :] + 2*h*wind)
        lhs = np.exp(-direct).sum()/(4*pi)**4/det**2
        rhs = (area/(4*pi)**3)**2*np.exp(-dual/(4*det)).sum()/det**3
        assert isclose(lhs, rhs, rel_tol=3e-13), (radius, lhs, rhs)


def image_difference(eps, n, ww, vv, wv):
    """Per pair, in units of N^2. Integrate in 1/c and 1/d on [0,1/eps]."""
    nodes, weights = roots_legendre(n)
    s = (1+nodes)/(2*eps)
    weights = weights/(2*eps)
    a, b = s[:, None], s[None, :]

    def integral(h):
        det_ratio = 1+h*(a+b)
        exponent = (ww*a+vv*b+h*a*b*(ww+vv+2*wv))/(4*det_ratio)
        return weights @ ((a*b/det_ratio**3)*np.exp(-exponent)) @ weights

    return integral(2*eps) - integral(0.)


def one_image_exact(eps, h):
    # Integrate c analytically, b=(eps+h)/(d+h). W^2=1, V=0.
    def tail(b):
        r0 = eps+h-h*h*b/(eps+h)
        a = 1/(4*r0)
        return b*(1+a)*exp(-a)
    integral = quad(tail,0,1,epsabs=1.e-20)[0]
    return 16*(0.5-integral)/(eps+h)**2


def check_images():
    expected_zero = 1/40 + log(5/9)/32 - 1/4
    # Entries are |W|^2, |V|^2 and W.V. The two signs test cancellation
    # of W+V as well as the aligned case.
    images = [(0, 0, 0), (1, 0, 0), (1, 1, -1), (1, 1, 1), (1, 2, 0)]
    last = np.full(3, np.inf)
    for eps in (0.004, 0.003, 0.002, 0.001):
        low, high = [np.array([image_difference(eps, n, *w) for w in images])
                     for n in (96, 160)]
        assert np.allclose(low, high, rtol=2e-11, atol=2e-10)
        assert isclose(high[0]*eps**4, expected_zero, rel_tol=1e-12)
        # Single image, one orientation. Before subtraction this diverges.
        exact = one_image_exact(eps,2*eps)-one_image_exact(eps,0.)
        assert isclose(high[1], exact, rel_tol=2e-11)
        if eps == 0.004:  # resolved finite-cutoff exponential correction
            assert -3.5e-10 < high[1]*eps**2+64/9 < -3.3e-10
        else:
            assert isclose(high[1]*eps**2, -64/9, rel_tol=2e-11)
        assert np.all(np.abs(high[2:]) < last)
        last = np.abs(high[2:])
        print("epsilon", eps, "one image", f"{high[1]:.9f}",
              "two images", np.round(high[2:], 8))


if __name__ == "__main__":
    check_algebra()
    for radius in (10, 12):
        check_poisson(radius)
    check_images()
    print("Subgraph and overall coefficients, Poisson factors and quadrature passed")
