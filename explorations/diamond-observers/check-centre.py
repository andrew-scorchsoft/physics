"""Fixed angular modes of the geodesic radius in CHALLENGE.md. G=R=1.
Run python explorations/diamond-observers/check-centre.py
Requires NumPy and SciPy. OpenAI Codex, 28 December 2026.
"""
from math import gamma, pi, sqrt, log
import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn, lpmv, sici


def primitive(l, x):
    """Integral of j_l from 0 to x using derivative recurrence."""
    result = sici(x)[0] if l % 2 == 0 else 1 - spherical_jn(0, x)
    for m in range(2 + l % 2, l + 1, 2):
        result = ((m - 1) * result - (2 * m - 1) * spherical_jn(m - 1, x)) / m
    return result


def direct_plane_wave(l, x):
    """Integrate proper length along each ray before projecting in angle.
    A unit helicity wave gives (1-z²)e^{2iφ}/2 times exp(ixz).
    Remove the angular normalisation and the common 1/(2 k).
    """
    lam = l * (l + 1)
    mu = lam - 2

    def projected(z):
        phase = np.exp(1j * x * z)
        line = x * np.exp(.5j * x * z) * np.sinc(x * z / (2 * pi))
        endpoint = -x * (4 + 1j * x * z) * phase / mu
        return (1 - z * z) * lpmv(2, l, z) * (line + endpoint)

    value = quad(projected, -1, 1, complex_func=True, epsabs=2.e-11, limit=300)[0]
    return value / (2 * 1j ** (l - 2) * lam * mu)


def band(l, lo, hi):
    """Direct quadrature of three contributions over a momentum band."""
    lam = l * (l + 1)
    mu = lam - 2
    nodes, weights = np.polynomial.legendre.leggauss(12)
    x = np.arange(lo, hi)[:, None] + (nodes + 1) / 2
    p = primitive(l, x)
    coord = -(2 * spherical_jn(l, x) / x + spherical_jn(l, x, derivative=True))
    return lam / (pi * mu) * np.array([
        np.sum(weights * y * y / (2 * x)) for y in
        (p, p - primitive(l, 0.5 * x), coord)
    ])


for ell in [2, 3, 6, 11]:
    lam = ell * (ell + 1)
    mu = lam - 2
    b = sqrt(pi) * gamma((ell + 1) / 2) / (2 * gamma((ell + 2) / 2))
    predicted = lam / (pi * mu) * b**2
    if ell == 2:
        assert abs(predicted - 3*pi/32) < 1e-14
    error = max(abs(direct_plane_wave(ell, x) - primitive(ell, x) / mu)
                for x in [0.7, 3.25, 7.9, 20, 52])
    assert error < 5e-12, (ell, error)
    # Dilation by 2 leaves the leading log as a constant in each band.
    tails = [band(ell, k, 2*k) for k in (512, 1024, 2048)]
    assert abs(tails[-1][0] / log(2) - predicted) < 2.e-6
    for earlier, later in zip(tails, tails[1:]):
        assert np.all(np.abs(later[1:] / earlier[1:] - .25) < .025)
    # Recover G37's separate TT displacement variance.
    total = band(ell, 0, 4096)[2]
    assert abs(total - (lam+16)/(6*pi*mu**2)) < 1e-8
    print(f'l={ell:2d}  projection error={error:.2e}  log coefficient '
          f'{tails[-1][0] / log(2):.8f} vs {predicted:.8f}  '
          f'two-radius tail ratio={tails[-1][1]/tails[-2][1]:.5f}  '
          f'TT variance={total:.8f}')


def legendre_variance(l, T):
    """Positive integral for the two-radius variance, independent of j_l.
    Set z=(l+1/2)u and t=u sin(theta) to remove the square-root singularity.
    """
    lam = l*(l+1)
    mu = lam-2
    n = l + 0.5

    def integrand(z):
        u = z / n
        end = pi / 2 if u <= T else np.arcsin(T / u)

        def angular(theta):
            t = u * np.sin(theta)
            v = np.array([(u+t)/2, (u-t)/2])
            return (T-t) / sqrt(np.prod(np.sinh(v) / v))

        return np.exp(-z) * quad(angular, 0, end, epsabs=1e-12)[0]

    # Omitted absolute tail of the double integral is <= (pi T/2) exp(-45).
    cuts = [0, n*T, 45] if n*T < 45 else [0, 45]
    integral = sum(quad(integrand, a, b, epsabs=1e-11, epsrel=1e-11)[0]
                   for a,b in zip(cuts, cuts[1:]))
    return lam / (pi * mu * n) * integral


for ell in [2, 3, 6, 11]:
    exact = legendre_variance(ell, log(2))
    cutoff = band(ell, 0, 8192)[1]
    assert 0 < exact - cutoff < 2e-8
    print(f'l={ell:2d}  C_l(log 2)={exact:.10f}  '
          f'positive integral minus Bessel integral to 8192 = {exact-cutoff:.2e}')
for ell in [100, 1000, 10000]:
    ratio = 2*ell * legendre_variance(ell, log(2)) / log(2)
    assert abs(ratio-1) < 2/ell
    print(f'l={ell:5d}  ratio to large-l formula = {ratio:.7f}')
