"""Two-duration inverse for a true shear of a unit planar Schwarzschild brane.

Forward integration uses a horizon-regular solution and a boundary regular
solution. The inferred bounds receive only the two costs, k, lengths, and
error tolerance. Set beta*A=1 and unit RMS T_ty. The true area integral uses
separate quadrature in the areal coordinate u. All data are synthetic.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

Z = np.array([.6, 1.2])
EPS = 1e-6


def depth(u):
    return quad(lambda x: 1/(1-x**3), 0, u, epsabs=2e-14, epsrel=2e-14)[0]


def solve(k, h=2e-7):
    """Integrate (f r_u)'=(k²-3u)r. Horizon series in x=1-u."""
    q = k*k
    u = np.array([brentq(lambda t: depth(t)-z, 0, .97, xtol=1e-15) for z in Z])
    def fun(t, v):
        return v[1], ((q-3*t)*v[0]+3*t*t*v[1])/(1-t**3)
    def run(start, end, data):
        ans = solve_ivp(fun, (start, end), data, method="DOP853", dense_output=True,
                        max_step=.01, rtol=3e-14, atol=1e-15)
        assert ans.success
        return ans.sol
    a = (q-3)/3
    b = ((q+3)*a+3)/12
    r = run(1-h, 0., [1+h*a+h*h*b, -a-2*h*b])
    y = run(0., u[-1], [0., 1.])
    wr = r(0.)[0]
    assert np.allclose((1-u**3)*(y(u)[1]*r(u)[0]-r(u)[1]*y(u)[0]),
                       wr, atol=1e-14, rtol=1e-11)
    costs = wr*y(u)[0]/(2*q*r(u)[0])
    area = quad(lambda t: 1/(t*t*(1-t**3)), *u, epsabs=2e-14, epsrel=2e-14)[0]
    direct = quad(lambda t: 1/(y(t)[0]**2*(1-t**3)), *u,
                  epsabs=2e-14, epsrel=2e-14)[0]
    return costs, area, direct


def infer(observed, k, end, eps):
    a, b = observed
    estimate = (1/a-1/b)/(2*k*k)
    error = eps*(1/a+1/b)/(2*k*k)
    return estimate, max(0., estimate-error), np.cosh(k*end)**2*(estimate+error)


def main():
    out = []
    for k in [1., .5, .25, .125, .0625, .03125, .015625, .0078125, .00390625, .001953125]:
        s, true_area, direct = solve(k)
        repeat = solve(k, 2e-6)[0]
        estimate, _, _ = infer(s, k, Z[1], 0.)
        assert abs(estimate-direct) < 3e-10
        assert estimate <= true_area <= estimate*np.cosh(k*Z[1])**2
        # o_i=(1+eta_i)*s_i. Worst sign pattern for underestimating the area.
        noisy = s*np.array([1+EPS, 1-EPS])
        recovered, low, high = infer(noisy, k, Z[1], EPS)
        for i in [-1, 1]:
            for j in [-1, 1]:
                _, lo, hi = infer(s*(1+EPS*np.array([i, j])), k, Z[1], EPS)
                assert lo <= true_area <= hi
        out.append([k, *s, true_area, estimate, direct, (true_area-estimate)/true_area,
                    recovered, low, high, (high-low)/true_area,
                    np.max(abs(repeat/s-1))])
    assert abs(out[-1][1]-1/6)<5e-6
    assert out[-1][6] < 1.2e-6
    with Path(__file__).with_suffix('.csv').open('w', newline='') as f:
        table = csv.writer(f)
        table.writerow('k S1 S2 area estimate integral clean_rel_error noisy low high rel_width repeat'.split())
        table.writerows([[f'{x:.13g}' for x in row] for row in out])
    print('Two-duration identity and bounds passed at', len(out), 'momenta.')


if __name__ == '__main__':
    main()
