"""Test the rescaled neutral quartic family at two further masses.

Run python -W error mass_check.py beside spectrum.py. The mass parameter
is m^2 in AdS units. These are checks in the rescaled Schwarzschild–AdS
limit. They do not construct backreacted solutions at finite coupling.
"""
import csv
from pathlib import Path

from spectrum import cuts, grid, optical
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import root
import sympy as sp

# Rounded preliminary shots for (normalisable UV coefficient, F(1)).
SEEDS = {0.: [(1.061, 2.121), (-7.212, 5.368), (22.604, 9.474)],
         1.75: [(1.003, 2.611), (-7.726, 6.076), (27.048, 10.354)]}


def exact_control():
    x = sp.Symbol('x')
    F = 3*x**3/(sp.sqrt(2)*(2-x**3))
    ode = x**2*(1-x**3)*F.diff(x, 2)-x*(2+x**3)*F.diff(x)+4*F**3
    assert sp.simplify(ode) == 0
    return sp.lambdify(x, F, 'numpy')


def profile(M, seed, start, delta, match):
    """Match both field and derivative with fast asymptotics at x=0."""
    D = 1.5 + np.sqrt(2.25+M)

    def ode(x, y):
        f, p = y
        return p, ((2+x**3)*x*p-(4*f*f-M)*f)/(x*x*(1-x**3))

    def pair(amps, dense=False):
        def shoot(x, data):
            sol = solve_ivp(ode, (x, match), data, method='DOP853',
                            rtol=2e-12, atol=2e-15, dense_output=dense)
            assert sol.success
            return sol

        # F=a x^D (1+D x^3/6 + ...), regular horizon slope fixed by ODE.
        a, b = amps
        p = b*(4*b*b-M)/3
        def uv(x):
            return (a*x**D*(1+D*x**3/6), a*D*x**(D-1)*(1+(D+3)*x**3/6))

        left = shoot(start, uv(start))
        right = shoot(1-delta, (b-p*delta, p))
        if not dense:
            return left.y[:, -1]-right.y[:, -1]

        def evaluate(x):
            x = np.atleast_1d(x)
            result = np.empty((2, len(x)))
            for mask, sol in (((x >= start) & (x < match), left),
                              ((x >= match) & (x <= 1-delta), right)):
                if mask.any():
                    result[:, mask] = sol.sol(x[mask])
            mask = x < start
            result[:, mask] = uv(x[mask])
            mask = x > 1-delta
            result[0, mask] = b-(1-x[mask])*p
            result[1, mask] = p
            return result[0], result[1]
        return evaluate

    r = root(pair, seed, tol=1e-12)
    assert abs(r.fun).max() < 1e-8
    return pair(r.x, True), r.x[1]


def rates(M, branch, fields, x, h):
    F = fields(x)[0]
    V = (1-x**3)*(M+2+x**3-12*F**2)/x**2
    levels = eigh_tridiagonal(2/h**2+V, -np.ones(len(x)-1)/h**2, select='i',
                              select_range=(0, branch+1), eigvals_only=True)
    assert levels[-2] < 0 < levels[-1]
    return np.sqrt(-levels[:-1])/3


def main():
    exact = exact_control()
    grids = [grid(10, 18000), grid(10, 36000), grid(12, 43200)]
    rows = []
    for M, guesses in SEEDS.items():
        for i, seed in enumerate(guesses):
            a, A = profile(M, seed, .012, 1e-9, .79)
            b, B = profile(M, seed, .008, 3e-10, .71)
            assert abs(A-B) < 1e-7
            if M == i == 0:
                x = np.linspace(0, 1, 2001)
                error = np.max(abs(b(x)[0]-exact(x)))
                print('Exact massless profile, max discrepancy', error)
                assert error < 1e-9
            for j in (0, 1):
                locations = cuts(b, j)
                assert len(locations) == i
                assert np.allclose(cuts(a, j), locations, rtol=0, atol=1e-8)
            lengths = np.diff(np.r_[0., optical(cuts(b, 0))])
            assert np.all(lengths < 2*np.sqrt(2)*np.pi/3)
            coarse, fine, long = [rates(M, i, f, *g) for f, g in zip((a, a, b), grids)]
            extrapolated = (4*fine-coarse)/3
            assert abs(fine-long).max() < 1e-7
            assert abs(coarse-fine).max() < 2e-5
            assert np.all(extrapolated[:-1] >= np.sqrt(2)*np.pi/(3*np.sort(lengths)))
            assert np.sum(extrapolated >= .5) == i
            print(M, i, A, lengths, extrapolated)
            for j, sigma in enumerate(extrapolated):
                rows.append(dict(mass_squared=M, branch=i, mode=j, F_h=A,
                                 F_h_check=B, nodes=i, turns=i,
                                 max_length=max(lengths, default=''),
                                 sigma_coarse=coarse[j], sigma_fine=fine[j],
                                 sigma_extended=long[j], sigma=sigma))
    with Path(__file__).with_suffix('.csv').open('w', newline='') as fd:
        writer = csv.DictWriter(fd, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    main()
