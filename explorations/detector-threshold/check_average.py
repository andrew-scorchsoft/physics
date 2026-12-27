"""Deterministic co-rotation checks for AVERAGE.md (NumPy, SciPy).

The four-dimensional calculation integrates the geometric overlap only.
It does not draw Poisson samples or bound a finite-density remainder.
"""
from math import cos, exp, gamma, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import kve, roots_hermite, roots_legendre

from check_rounded import RATE, close, geometry


D, H = geometry(4)
a = RATE * H
c = RATE / D


def mixed(r, angle, nh=24, nl=160):
    """Transverse part of (4). Common longitudinal factors cancel."""
    h, wh = roots_hermite(nh)
    t, wt = roots_legendre(nl)
    co, si = cos(angle/2), sin(angle/2)
    # Short coordinates y and y' each have weight exp(-2a co² y²).
    scale = 1 / (sqrt(2*a)*co)
    y = scale*h
    kernel = scale**2 * np.outer(wh, wh) * np.exp(-c*(y[:, None]+y[None, :])**2)
    # Integrate z and w = z + z'. The propagator gives exp(-c w²).
    width = 3 / max(1/r, si)
    z = width*t[:, None]
    zp = h/sqrt(c) - z

    def end(long):
        short = y[:, None, None]
        quartic = ((co*long-si*short)/r)**4 + ((co*long+si*short)/r)**4
        return np.exp(-2*a*(si*long)**2 - 4*a*quartic)

    integrand = np.einsum('ij,ikl,jkl->kl', kernel, end(z), end(zp))
    return width * (wt @ integrand @ wh) / sqrt(c)


def limits(q):
    """Check the scalar integrals against gamma and scaled Bessel K."""
    def integrate(p, b):
        return 2*quad(lambda z: exp(-p*z**4 - b*z*z), 0, np.inf,
                      epsabs=1e-13, epsrel=1e-13)[0]

    base = integrate(16*a, 0.)
    gaussian = integrate(0., a)
    crossover = integrate(16*a, a*q*q)
    close(base, gamma(.25)/(2*(16*a)**.25), 1e-11)
    close(crossover, q/8 * kve(.25, a*q**4/128), 1e-11)
    coefficient = 4*sqrt(pi)/(a**.25 * gamma(.25))
    close(gaussian/base, coefficient, 1e-11)
    return coefficient, crossover/base


def main():
    q = 3.
    coefficient, limit = limits(q)
    print(f"R=4, a={a:.9f}, C_a={coefficient:.9f}, D_a={2*coefficient/pi:.9f}, "
          f"limit at q=3 is {limit:.9f}")
    for r in (100, 1000, 10000, 100000):
        angle = 1/sqrt(r)
        values = []
        for th in (0., q/r, angle):
            value = mixed(r, th)
            close(value, mixed(r, th, 32, 224), 1e-9)
            values.append(value)
        aligned, near, intermediate = values
        small = near/aligned
        scaled = r*angle*intermediate/aligned
        print(f"r={r}, overlap ratio at q=3 is {small:.9f}, "
              f"scaled ratio at angle 1/sqrt(r) is {scaled:.9f}")
    close(small, limit, 1e-8)
    close(scaled, coefficient, 1e-5)


if __name__ == '__main__':
    main()
