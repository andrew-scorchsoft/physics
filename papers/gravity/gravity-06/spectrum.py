"""Homogeneous growth rates for the limiting Buchel backgrounds, indices 0 to 10.

Run python -W error spectrum.py with NumPy and SciPy. No fitted frequencies.
Equations as in arXiv:2011.11509v2 (31), (106)–(109), and Gravity 05.
This checks the limiting rescaled equations, not finite quartic couplings.
Each seed gives the leading coefficient of F at x=0 and the value F(1).
Seeds are rounded preliminary shots, not a proof of existence or uniqueness.

With v = 1-x^3, dx/dz = v, solve
 -psi_zz + v(6+x^3-12F^2)psi/x^2 = -9 sigma^2 psi.
Positive sigma = Im(omega)/(4 pi T) means growth. The second calculation
sets psi = x^3 exp(-3 sigma z) u(x), so regularity at x=1 implements the
ingoing condition. The generalized eigenproblem for u has degree N, with
both endpoint equations retained. The two methods share a background
equation, but use different cuts and matching points. The grid counts
and signs are numerical checks, not enclosures of the infinite-domain
spectrum. A rate very close to zero could be missed.
"""
import csv
import os
from pathlib import Path

for thread_key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[thread_key] = '1'

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal, eigvals
from scipy.optimize import brentq, root

SEEDS = [(0.914, 3.114), (-7.875, 6.789), (30.546, 11.233),
         (-83.102, 16.325), (184.261, 21.992), (-357.275, 28.183),
         (629.931, 34.856), (-1034.551, 41.980), (1607.992, 49.527),
         (-2391.645, 57.475), (3431.435, 65.805)]


def background(seed, start, delta, match):
    """Solve for both asymptotic amplitudes by matching F and F_x."""
    def ode(x, state):
        f, p = state
        return p, ((x**3 + 2)*x*p - 4*(f*f-1)*f)/(x*x*(1-x**3))

    def shoot(x, state, dense):
        sol = solve_ivp(ode, (x, match), state, method='DOP853',
                        rtol=2e-12, atol=2e-15, dense_output=dense)
        assert sol.success, sol.message
        return sol

    def shots(amps, dense=False):
        a, b = amps
        x = start
        p = 4*b*(b*b-1)/3
        left = shoot(x, (a*x**4*(1+2*x**3/3), a*x**3*(4+14*x**3/3)), dense)
        right = shoot(1-delta, (b-delta*p, p), dense)
        if not dense:
            return left.y[:, -1] - right.y[:, -1]

        def fields(x):
            x = np.atleast_1d(x)
            f, d = np.empty((2, len(x)))
            uv, ir = x < start, x > 1-delta
            f[uv] = a*x[uv]**4*(1+2*x[uv]**3/3)
            d[uv] = a*x[uv]**3*(4+14*x[uv]**3/3)
            f[ir], d[ir] = b-(1-x[ir])*p, p
            for sol, mask in ((left, (~uv) & (x <= match)), (right, (~ir) & (x > match))):
                if np.any(mask):
                    f[mask], d[mask] = sol.sol(x[mask])
            return f, d

        return fields

    r = root(shots, seed, tol=2e-12)
    residual = np.max(abs(r.fun))
    assert residual < 2e-7
    return shots(r.x, True), r.x[1], residual


def optical(x):
    return (-np.log1p(-x)/3 + np.log(1+x+x*x)/6
            + (np.arctan((2*x+1)/np.sqrt(3))-np.pi/6)/np.sqrt(3))


def cuts(fields, index):
    x = np.unique(np.r_[np.linspace(.01, .999, 5001), 1-np.geomspace(1e-8, .1, 1501)])
    y = fields(x)[index]
    return np.array([brentq(lambda t: fields(t)[index][0], x[i], x[i+1], xtol=1e-14)
                     for i in np.flatnonzero(y[1:]*y[:-1] < 0)])


def grid(length, cells):
    z = np.arange(1, cells)*length/cells
    sol = solve_ivp(lambda s, x: 1-x**3, (0, length), [0.], method='DOP853',
                    t_eval=z, rtol=2e-13, atol=1e-15, max_step=.05)
    assert sol.success
    return sol.y[0], length/cells


def box(fields, x, h, branch):
    """Centred differences, Dirichlet at 0 and at the far end of the box."""
    V = (1-x**3)*(6+x**3-12*fields(x)[0]**2)/x**2
    vals = eigh_tridiagonal(2/h**2+V, -np.ones(len(x)-1)/h**2, select='i',
                            select_range=(0, branch+1), eigvals_only=True)
    assert vals[-2] < 0 < vals[-1]
    return np.sqrt(-vals[:-1])/3


def ingoing(fields, degree):
    """Chebyshev collocation on [0,1], using the regular variable u."""
    j = np.arange(degree+1)
    x = (1-np.cos(np.pi*j/degree))/2
    w = (-1.)**j
    w[[0, -1]] *= .5
    I = np.eye(degree+1)
    D = (w[None, :]/w[:, None])/(x[:, None]-x[None, :]+I)
    D -= np.diag(D.sum(axis=1))
    assert abs(D@x-1).max() < 1e-7
    V = 12*fields(x)[0]**2/np.where(x > 0, x, 1)
    A = (x*(1-x**3))[:, None]*(D@D) + (6-9*x**3)[:, None]*D + np.diag(V-16*x*x)
    B = 6*(x[:, None]*D+3*I)
    vals = eigvals(A, B)
    positive = vals[(vals.real > .01) & (abs(vals.imag) < 1e-6)]
    return np.sort(positive.real)[::-1]


def run():
    rows = []
    # Hold box length fixed for Richardson and vary it for a separate check.
    grids = [grid(10, 18000), grid(10, 36000), grid(12, 43200)]
    for i, seed in enumerate(SEEDS):
        m0, a, err = background(seed, .012, 1e-9, .79)
        m1, b, err2 = background(seed, .008, 3e-10, .71)
        assert abs(a-b) < 1e-6
        zeros = cuts(m0, 0)
        turns = cuts(m0, 1)
        assert len(zeros) == len(turns) == i
        for index, locations in enumerate((zeros, turns)):
            assert np.allclose(locations, cuts(m1, index), rtol=0, atol=1e-8)
        lengths = np.diff(np.r_[0., optical(zeros)])
        assert np.all(lengths < 2*np.sqrt(2)*np.pi/3)
        coarse, fine, extended = [box(m0, x, h, i) for x, h in grids]
        ext = (4*fine-coarse)/3
        degree = 240+20*i
        ef = ingoing(m1, degree)
        assert len(ef) == len(ext) == i+1
        assert np.sum(ext >= .5) == np.sum(ef >= .5) == i
        assert abs(fine-extended).max() < 2e-7
        assert abs(ext-ef).max() < 3e-5
        if i:
            # Sorted trial bounds constrain ordered rates by min-max.
            assert np.all(ext[:i] >= np.sqrt(2)*np.pi/(3*np.sort(lengths)))
        print(i, 'F(1)', round(a, 8), 'max length', max(lengths, default=0.),
              'rates', ext.round(7), 'max mismatch', max(abs(ext-ef)), flush=True)
        for j, sigma in enumerate(ext):
            rows.append(dict(branch=i, mode=j, F_h=a, F_h_check=b,
                             matching_residual=max(err, err2), nodes=len(zeros),
                             turns=len(turns), max_length=max(lengths, default=''),
                             finite_lengths=' '.join(f'{l:.10f}' for l in lengths),
                             sigma_coarse=coarse[j], sigma_fine=fine[j],
                             sigma_extended=extended[j], sigma=sigma,
                             degree=degree, sigma_ingoing=ef[j],
                             difference=abs(sigma-ef[j])))
    with Path(__file__).with_suffix('.csv').open('w', newline='') as fd:
        writer = csv.DictWriter(fd, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    run()
