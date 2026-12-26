"""Test the homogeneous transverse stress route from the frequency spectrum.

Uses the Ward limit at nonzero frequency from thermal.py. No static term.
A=1, quote S/beta. The basis P_n-P_{n+2} vanishes at both endpoints.
All input spectra are synthetic. The inverse uses costs and a supplied
asymptotic slope (from the analytic viscosity for the comparison brane).
"""
from pathlib import Path
import csv

import numpy as np
from scipy.special import spherical_jn
from scipy.integrate import solve_ivp

from thermal import jost, frequency_rule


def spectrum(depths, order, terms, cut, size):
    w, weights = frequency_rule(order)
    # Refill 0..first regular panel with a single accurate quadrature.
    m = (w <= cut) & (w > .0625)
    x, wx = np.polynomial.legendre.leggauss(order)
    w = np.r_[(x+1)*.03125, w[m]]
    weights = np.r_[wx*.03125, weights[m]]
    correction = weights*w*w*(abs(jost(0., w, terms))**(-2)-1)/np.pi
    ell = 2*np.arange(size)[:, None]
    def cost(z):
        # d(P_n-P_{n+2})/dx=-(2n+3)P_{n+1}; exact Parseval derivative term.
        scale = np.sqrt(z/(2*(2*ell+3)))
        tf = 2*z*scale*(-1.)**(ell//2)*(spherical_jn(ell, w*z)+spherical_jn(ell+2, w*z))
        rhs = np.zeros(size)
        rhs[0] = 2*z*scale[0, 0]
        cov = 2*(np.eye(size)+(tf*correction)@tf.T)
        return .5*rhs@np.linalg.solve(cov, rhs)
    return np.array([cost(z) for z in depths])


def recover(z, cost, slope):
    h = z[1]-z[0]
    i = np.arange(2, len(z)-2)
    d = (cost[i-2]-8*cost[i-1]+8*cost[i+1]-cost[i+2])/(12*h)
    return np.sqrt(2*d), np.exp(-3*cost[i]/slope)


def main():
    grid = np.arange(6, 99)/32.
    u, = solve_ivp(lambda z, u: 1-u**3, [0., grid[-1]], [0.], method="DOP853",
                   t_eval=grid, max_step=.02, rtol=1e-13, atol=1e-15).y
    f = 1-u**3
    target = -np.log(f)/6
    data = spectrum(grid, 16, 112, 512, 10)
    repeat = spectrum(grid, 12, 96, 256, 8)
    b, redshift = recover(grid, data, .5)
    t = slice(2, -2)
    stats = [max(abs(data-target)), max(abs(data-repeat)),
             max(abs(b-u[t])), max(abs(redshift-f[t]))]
    print('Uniform cost, repeat, b and f absolute errors:', stats)
    assert np.all(np.array(stats) < [1e-7, 1e-6, 1e-5, 1e-6])
    with Path(__file__).with_suffix('.csv').open('w', newline='') as out:
        writer = csv.writer(out)
        writer.writerow('z spectral exact repeat b true_b f true_f'.split())
        for row in zip(grid[t], data[t], target[t], repeat[t], b, u[t], redshift, f[t]):
            writer.writerow([f'{v:.14g}' for v in row])


if __name__ == '__main__':
    main()
