"""Check the opening plot with direct elliptic products at 39-digit precision.

Run with Python, NumPy and mpmath. Default ranks are 16 and 18.
    OPENBLAS_NUM_THREADS=1 python plot_precision.py
    OPENBLAS_NUM_THREADS=1 python plot_precision.py 4 6 8 10 12 14 16 18

The plotted ordinate is log10 |R_N - R_infinity| modulo 2 pi i. Near the
limit, subtraction loses significant digits in the double-precision plot
data. This numerical check evaluates both quantities at higher precision.
"""
import argparse
from itertools import combinations
from pathlib import Path
import sys

from mpmath import mp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'explorations/bethe-cardy'))
import check_orbit
from check_modular import remainder


def parameters():
    """EFK (3.15) with epsilon=1.5, eta=+1. Read decimals as exact inputs."""
    omega = mp.mpf('1.5') * (1 + mp.j*mp.sqrt(3)) / 2
    fields = [('.62', '.021', '.013'), ('.65', '-.017', '.019'), ('.73', '-.004', '-.032')]
    delta = [mp.mpf(r)*(omega-.5) + mp.mpc(x, y) for r, x, y in fields]
    assert abs(sum(delta)-(2*omega-1)) < 10*mp.eps
    return 2*mp.pi*mp.j, omega, delta


def wrap(value):
    tau = 2*mp.pi*mp.j
    return value - tau*mp.nint(value.imag/tau.imag)


def limiting_value():
    """Theorem 1. Extend the 109-mode estimate to 170 modes."""
    tau, omega, delta = parameters()
    q = mp.exp(-tau/omega)
    y = [mp.exp(-tau*(d+1)/omega) for d in delta]

    def lam(m):
        return mp.fprod(1-(q/z)**m for z in y) / (1-q**m)

    def x(m):
        return 2*lam(m//2)/lam(m) if m % 2 == 0 else 0

    def term(m):
        b = -1/(tau*m) - q**m/(omega*(1-q**m))
        matter = sum((b-(d-omega+1)/omega)*z**m - (b+(d-omega)/omega)*(q/z)**m
                     for d, z in zip(delta, y))
        coeff = (matter-2*q**m)/(m*(1-q**m))
        h = (1+(-1)**m-x(m))/(mp.pi*m)
        return ((tau/8-mp.pi**2*m/2)*h*h + mp.pi*h
                + coeff*(x(m)**2-x(2*m))/2 - mp.log(lam(m)))

    value = wrap(mp.fsum(term(m) for m in range(1, 110)))
    tail = [term(m) for m in range(110, 171)]
    assert mp.fsum(abs(v) for v in tail) < mp.mpf('1e-26')
    return wrap(value+mp.fsum(tail))


def direct(group, n):
    """Refine a double-precision starting point and evaluate (A.4), (A.12)."""
    alpha = check_orbit.roots(group, n)
    start = None
    for eps in np.linspace(1., 1.5, 9):
        seed, _, _, _ = check_orbit.newton(group, n, eps, 1, alpha, start, 18)
        start = seed / check_orbit.parameters(eps, 1)[0]

    tau, omega, delta = parameters()
    q = mp.exp(tau*omega)
    z_matter = [mp.exp(tau*d) for d in delta]
    depth = 13
    assert abs(q)**depth < mp.mpf('1e-45')
    # A positive root acts as a*u[i]+b*u[j]. Include the B,C singletons.
    roots = [(i, j, 1, s) for i, j in combinations(range(n), 2) for s in (-1, 1)]
    if group != 'D':
        roots += [(i, i, 1 if group == 'B' else 2, 0) for i in range(n)]

    def theta(z, derivative):
        low, high = z, q/z
        value, slope = 1, 0
        for _ in range(depth):
            value *= (1-low)*(1-high)
            if derivative:  # Minus the logarithmic derivative in z.
                slope += low/(1-low) - high/(1-high)
            low *= q
            high *= q
        return value, slope

    def gamma(z):
        low, high = z, q*q/z
        value = 1
        for k in range(depth):
            value *= ((1-high)/(1-low))**(k+1)
            low *= q
            high *= q
        return value

    def evaluate(u, final=False):
        # Each opposite-root pair contributes to (B.1) and its derivative.
        jac, f, product = mp.matrix(n), mp.matrix(n, 1), 1
        for i, j, a, b in roots:
            x = a*u[i] + b*u[j]
            z = mp.exp(tau*x)
            value, deriv = tau/2, 0
            for sign, w in ((1, z), (-1, 1/z)):
                if final:
                    product *= theta(w, False)[0]
                for d, y in zip(delta, z_matter):
                    t = sign*x + d
                    factor, slope = theta(w*y, True)
                    value += sign*(tau/2*(t-t*t/(omega-.5))-mp.log(factor))
                    deriv += .5 - t/(omega-.5) + slope
                    if final:
                        product *= gamma(w*y)
            f[i] += a*value
            f[j] += b*value
            jac[i, i] += a*a*deriv
            if b:
                jac[j, j] += deriv
                jac[i, j] += a*b*deriv
                jac[j, i] += a*b*deriv
        return jac, mp.matrix([wrap(v)/tau for v in f]), product

    u = mp.matrix(seed.tolist())
    jac, f, _ = evaluate(u)
    u -= mp.lu_solve(jac, f)
    jac, f, product = evaluate(u, final=True)
    error = mp.norm(f, mp.inf)
    assert error < mp.mpf('1e-24'), error
    zeros = mp.fprod(gamma(z) for z in z_matter)**n
    cartan = mp.fprod(1-q**k for k in range(1, depth+1))**(2*n)
    # The coroot basis has determinant 2 in B,D. Orbit size divided by
    # the Weyl order cancels the centre factor subtracted in R_N.
    determinant = mp.det(jac) * (1 if group == 'C' else 4)
    leading = -tau/2 * (2*len(roots)+n) * mp.fprod(delta)/omega**2
    return wrap(mp.log(cartan*product*zeros/determinant)-leading), error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ranks', type=int, nargs='*', default=[16, 18],
                        help='one or more plotted ranks (even numbers from 4 to 18)')
    ranks = parser.parse_args().ranks
    if any(n not in range(4, 19, 2) for n in ranks):
        parser.error('choose plotted ranks from 4, 6, 8, 10, 12, 14, 16, 18')
    limit = limiting_value()
    print('R_infinity =', mp.nstr(limit, 30))
    print('Type  rank  log10 distance       max residual    |R_N - modular double|')
    for n in ranks:
        for group in 'BCD':
            value, error = direct(group, n)
            distance = mp.log10(abs(wrap(value-limit)))
            # Compare the complex number before subtracting two nearly
            # equal quantities, using the same cut-off as plot_data.py.
            plotted = remainder(group, n, 1.5, 1, count=288)[0]
            gap = abs(wrap(value-complex(plotted)))
            assert gap < mp.mpf('1e-10'), (group, n, gap)
            print(f'{group:>4}  {n:>4}  {mp.nstr(distance, 15):>18}    '
                  f'{mp.nstr(error, 3):>10}    {mp.nstr(gap, 3):>12}', flush=True)


if __name__ == '__main__':
    with mp.workdps(39):
        main()
