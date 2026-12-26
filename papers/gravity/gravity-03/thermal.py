"""Thermal shear test. Run python thermal.py to regenerate thermal.csv.

One real spatial harmonic, unit T_ty on (-Z,Z), A=1. We divide the
relative entropy by beta, equivalently setting beta=1 in this calculation.
The geometrical Hawking inverse temperature in horizon units is 4*pi/3.
The spectral calculation uses no static solution or fitted normalisation.
"""
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn


MOMENTA = (1., 2., .0625, .125, .25)
DEPTHS = (.5, .6, 1., 1.2, 1.5)
CUTOFFS = (128, 512, 2048, 4096)
SIZES = (1, 2, 3, 4, 6, 8)


def jost(k, omega, terms):
    """Compute r_omega(0) from an ingoing wave at the horizon.

    With s=1-u and r=exp(i omega z) F(s), F(0)=1 at the horizon and
    f F''+(f'-2i omega) F'-(k²-3+3s) F=0, f=s(3-3s+s²).
    The next singularities have |s|=sqrt(3). At the boundary z=0, s=1.
    """
    previous = 0.
    coeff = 1.
    value = np.ones_like(omega, dtype=complex)
    for n in range(terms-1):
        numerator = (k*k-3+3*n*(n+1))*coeff+(4-n*n)*previous
        previous, coeff = coeff, numerator/((n+1)*(3*(n+1)-2j*omega))
        value += coeff
    assert np.max(abs(coeff)) < 1.e-18
    return value


def frequency_rule(order):
    """Composite Gauss quadrature, narrower panels around the low-frequency peak."""
    nodes, weights = leggauss(order)
    edges = np.r_[0., 2.**np.arange(-14,-2), np.arange(.25, 4., .25), np.arange(4., CUTOFFS[-1]+1., 2.)]
    half = np.diff(edges)[:, None]/2
    omega = edges[:-1, None]+half*(nodes+1)
    return omega.ravel(), (half*weights).ravel()


def spectral(k, order, terms):
    """Build the BKM covariance, then maximise over nested real even tests.

    Basis sqrt((2l+1)/(2Z)) P_l(t/Z), l=0,2,..., extended by zero.
    These tests belong to the L² form closure. Parity excludes no optimum.
    The Fourier integral convention has no 2*pi in the forward transform.
    Since B_Y/omega=k²/(pi |r_omega(0)|²), Parseval gives K=2k² G at
    beta=1. The white part of G is the identity for the full half-line.
    Only its decaying correction is truncated at the indicated cutoff.
    """
    omega, weight = frequency_rule(order)
    correction = weight*(abs(jost(k, omega, terms))**(-2)-1)/np.pi
    ell = 2*np.arange(SIZES[-1])[:, None]
    results = {}
    for Z in DEPTHS:
        factor = (-1.)**(ell//2)*np.sqrt(2*Z*(2*ell+1))
        transform = factor*spherical_jn(ell, omega*Z)
        b = np.zeros(len(ell))
        b[0] = np.sqrt(2*Z)  # integrals of the tests against the unit record
        for cutoff in CUTOFFS:
            stop = np.searchsorted(omega, cutoff)
            T = transform[:, :stop]
            G = np.eye(len(ell))+(T*correction[:stop])@T.T
            K = 2*k*k*G
            assert np.linalg.eigvalsh(K)[0] > 0
            prior = 0.
            for n in SIZES:
                cov = K[:n, :n]
                value = b[:n]@np.linalg.solve(cov, b[:n])/2
                assert value >= prior-1.e-13
                prior = value
                results[Z, cutoff, n] = value, np.linalg.cond(cov)
    return results


def static(k, end):
    """Separate shooting calculation. The bounded static mode has r'(infinity)=0.

    Evolve the two fundamental solutions y and v from the boundary and
    form r=v-y v'(end)/y'(end), with r(0)=1. No frequency data enter.
    """
    def rhs(z, state):
        u, y, dy, v, dv = state
        f = (1-u)*(1+u+u*u)
        potential = f*(k*k-3*u)
        return f, dy, potential*y, dv, potential*v

    sol = solve_ivp(rhs, (0., end), [0., 0., 1., 1., 0.],
                    t_eval=[*DEPTHS, end], method='DOP853', max_step=.025,
                    rtol=2.e-13, atol=1.e-15)
    assert sol.success
    _, y, dy, v, dv = sol.y
    r = v-y*(dv[-1]/dy[-1])
    assert np.all(r > 0.)
    return dict(zip(DEPTHS, y[:-1]/(2*k*k*r[:-1])))


def main():
    rows = []
    for k in MOMENTA:
        full = spectral(k, order=16, terms=112)
        repeat = spectral(k, order=12, terms=96)
        target, check = static(k, end=14.), static(k, end=11.)
        for (Z, cutoff, n), (cost, cond) in full.items():
            error = abs(cost-target[Z])
            delta = abs(cost-repeat[Z, cutoff, n][0])
            static_delta = abs(target[Z]-check[Z])
            assert delta < 1.e-10 and static_delta < 1.e-10
            if cutoff == CUTOFFS[-1] and n == SIZES[-1]:
                print('k, Z, BKM, static, absolute error', k, Z, cost, target[Z], error)
                assert error < 5.e-12
            rows.append(dict(k=k, Z=Z, omega_cut=cutoff, even_tests=n,
                             BKM_cost=cost, static_cost=target[Z], abs_error=error,
                             quadrature_series_change=delta, horizon_change=static_delta,
                             condition=cond))
    with Path(__file__).with_suffix('.csv').open('w', newline='', encoding='utf-8') as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({key:f'{val:.16g}' for key, val in row.items()})


if __name__ == '__main__':
    main()
