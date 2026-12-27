"""Bound the continuum quadrupole in ANISOTROPY.md (python-flint 0.9.0).

Use upper and lower sums for the two remaining variables. The second
calculation, run with --check, uses independent cylindrical quadrature
for the transverse sections of the unshifted integrals (NumPy, SciPy).
"""
from functools import lru_cache
import sys
from math import comb

from flint import arb, ctx


def certify(n=1536):
    ctx.prec = 100
    m = 4 * arb(2).sqrt()
    h = arb(1) / (4 * n)
    # s = u^2 and B = v^2+y^2+4z^4 run on the same mesh of length n.
    x = [k*h for k in range(n+1)]
    f = [(-d.log()**2).exp() for d in reversed(x[1:])] + [arb(0)]
    g = [y * (2 * arb.pi().sqrt()).sqrt() * (-2*d.log()/d)**(arb(1)/4)
         for d, y in zip(reversed(x[1:]), f)]
    du = [2*(b.sqrt()-a.sqrt()) for a, b in zip(x, x[1:])]

    def weights(i, j):
        alpha = (arb(5) + 4*i + 2*j) / 4
        c = (arb.pi().sqrt() * (arb(1)/2+i).gamma()
             * ((arb(1)+2*j)/4).gamma()
             / (arb(2).sqrt() * 2**(1+j) * (alpha+1).gamma()))
        p = [arb(0)] + [c * b**alpha for b in x[1:]]
        return [b-a for a, b in zip(p, p[1:])]

    @lru_cache(maxsize=None)
    def sections(i, j):
        w = weights(i, j)
        # For cell (k,l) both arguments cost at most two mesh widths.
        u = [sum(w[l] * f[k+l] for l in range(n-k)) for k in range(n)]
        return u[2:]+[arb(0)]*2, u

    @lru_cache(maxsize=None)
    def D(i, j):
        return sum(w*z for w, z in zip(weights(i, j), g))

    def moment(k, i, j):
        return sum(comb(k, l)*D(i+l, j+k-l) for l in range(k+1))

    def error(i, j):
        return (moment(2, 0, 0)*D(i, j) + D(0, 0)*moment(2, i, j)
                + 6*moment(1, 0, 0)*moment(1, i, j)) * m * ((m-1)**-3 + (m+1)**-3) / 16

    base = sections(0, 0)
    yy = sections(1, 0)

    certificates = {}

    def limits(i, j):
        windows = sections(i, j)
        lo, hi = [sum(w*x*y for w, x, y in zip(du, a, b))
                  for a, b in zip(base, windows)]
        e = error(i, j)
        v2win = sections(i+1, j)
        # The moment of v² is the moment of one more y² divided by 2i+1.
        d = sum(w*(a*b + x*y/(2*i+1)) for w, a, b, x, y in
                zip(du, yy[1], windows[1], base[1], v2win[1]))/31
        print(f'{i},{j} unshifted {lo} to {hi}, shift bound {e}, denominator {d}')
        certificates[i, j] = lo, hi, d, e
        return lo-e, hi+d

    s, S = limits(0, 0)
    y, Y = limits(1, 0)
    z, Z = limits(0, 1)
    assert s > 0 and z > Y
    left, right = 4*(z-Y)/S, 4*(Z-y)/s
    print(f'Fractional quadrupole {left} to {right}')
    assert left > arb('0.054') and right < arb('0.063')
    return certificates


def check(certificates):
    """Diagnostic, independent of the proof by upper and lower sums."""
    from math import gamma, pi, sqrt

    import numpy as np
    from scipy.integrate import quad
    from scipy.special import roots_legendre

    # Integrate in the (v,y)-disc in cylindrical coordinates. The moments
    # are 1, y² and z². The angle averages are E[y²]=r²/2 and E[y²v²]=r⁴/8.
    def cylinder(n):
        nodes, w = roots_legendre(n)
        x = (nodes+1)/2
        w /= 2
        u = x[:, None, None]/2
        zmax = ((0.25-u*u)/4)**0.25
        z = zmax*x[None, :, None]
        a = 0.25-u*u-4*z**4
        r2 = a*x[None, None, :]
        mu = (2*zmax*pi*a * np.exp(-np.log(a-r2)**2)
              * w[None, :, None]*w[None, None, :])
        def integrate(*terms):
            return np.array([(mu*t).sum(axis=(1, 2)) for t in terms])
        f = integrate(1, r2/2, z*z)
        v = integrate(r2/2, r2**2/8, z*z*r2/2)
        return f @ (w*f[0]), (v @ (w*f[0]) + f @ (w*v[0]))/31

    b, d = cylinder(56)
    np.testing.assert_allclose((b, d), cylinder(80), rtol=1e-9, atol=0)
    for k, (lo, hi, den, _) in enumerate(certificates.values()):
        assert float(lo) < b[k] < float(hi) and 0 < d[k] < float(den)
    print('Cylindrical quadrature, unshifted B and denominator bound', b, d)

    # Test the signed weights and the variance identities against a
    # nonconstant circulant covariance, including N=3.
    for n in range(3, 81):
        angle = np.arange(n)*2*pi/n
        c = np.cos(angle)
        weight = (1 + 2*c)/n
        np.testing.assert_allclose(weight @ np.array(
            [np.ones(n), c, np.sin(angle)]).T, [1, 1, 0], atol=1e-14)
        cov = np.exp(3*(np.cos(angle[:, None]-angle[None, :])-1))
        np.testing.assert_allclose(weight @ cov @ weight,
                                   cov[0] @ weight, rtol=1e-14)

    # Integrate the scaled-angle profile after a change of variables
    # t=x/(1+q). Compare with its exact full-line integral.
    a = 2.0
    z = gamma(.25)/(2*(16*a)**.25)
    def profile(q):
        k = 1/(1+q)
        def f(x):
            return x**4*np.exp(-16*a*(k*x)**4 - a*((1-k)*x)**2)
        return 128*a*k**5/z*quad(f, 0, np.inf, epsabs=1e-13)[0]
    target = 2/(sqrt(pi*a)*z)
    integral = 2/pi*quad(profile, 0, np.inf, epsabs=1e-12)[0]
    np.testing.assert_allclose([profile(0), integral], [1, target], rtol=1e-9)
    print('Grid checks passed, profile integral at a=2', integral)


if __name__ == '__main__':
    certificate = certify()
    if '--check' in sys.argv:
        check(certificate)
