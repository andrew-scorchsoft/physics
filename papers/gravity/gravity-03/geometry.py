"""Recover a static metric from three sampled minimum-energy curves.

Run python geometry.py with NumPy and SciPy. All lengths are given in one
fixed unit. The forward model, inverse and scoring are separate. No exact
potential, endpoint solution, derivative or metric is passed to the inverse.
The fourth curve is withheld until scoring. The prediction is its potential,
not its absolute energy calibration. These are synthetic inputs.
"""
import csv
from math import gamma, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.special import iv, ivp, kv, kvp


# Labels are (k², mu²), not (k, mu).
CHANNELS = np.array([[1.5**2, 0.], [2.5**2, 0.], [1.5**2, 2.], [2.**2, 1.]])
INTERVALS = (80, 160, 320, 640, 1280)


def bump(z, centre, width):
    """Return a C-infinity compact bump and its first two derivatives."""
    u = (z-centre)/width
    if abs(u) >= 1.:
        return 0., 0., 0.
    v = 1/(1-u*u)
    f = np.exp(1-v)
    return f, -2*u*v*v*f/width, (6*u**4-2)*v**4*f/width**2


def metric(z):
    b, db, ddb = bump(z, 1.5, .75)
    factor = 1+.035*b
    a = factor/z
    c = 1-.06*bump(z, 1.75, .625)[0]
    intercept = 2/z**2+.035*(ddb-2*db/z)/factor
    return a, c, intercept


def potential(z, label, inconsistent):
    k2, mu2 = label
    a, c, intercept = metric(z)
    # Even on the first bump's support the potentially negative correction
    # is bounded by .035*(2*4^4/(e^3*.75²)+16/(e*.75²)) < .94²*1.5².
    extra = .2*bump(z, 1.5, .5)[0] if inconsistent else 0.
    return intercept+c*c*(k2+mu2*a*a)+extra


def forward(z, label, inconsistent):
    """Compute M for the unit static normalisable coefficient at z=0.

    Exact modified Bessel data are used outside the deformations. Integrate
    the regular solution towards the interior and the decaying one towards
    the boundary. The Wronskian check is independent of curve differentiation.
    """
    k2, mu2 = label
    k, nu = sqrt(k2), sqrt(2.25+mu2)

    def ode(s, v):
        V = potential(s, label, inconsistent)
        assert V > 0
        return v[1], V*v[0]

    def propagate(grid, bessel, derivative, norm):
        s = grid[0]
        value = norm*sqrt(s)*bessel(nu, k*s)
        slope = value/(2*s)+norm*k*sqrt(s)*derivative(nu, k*s)
        out = solve_ivp(ode, (s, grid[-1]), (value, slope), t_eval=grid,
                        method='DOP853', max_step=1/512, rtol=3e-14, atol=1e-16)
        if not out.success:
            raise ArithmeticError(out.message)
        return out.y

    y, dy = propagate(z, iv, ivp, gamma(nu+1)*(2/k)**nu)
    r, dr = propagate(z[::-1], kv, kvp, 1.)[:, ::-1]
    wronskian = dy*r-dr*y
    assert np.all(wronskian > 0)
    assert np.max(abs(wronskian/wronskian[0]-1)) < 1e-11
    M = .5*y*(dy-(dr/r)*y)
    assert np.all(M > 0) and np.all(np.diff(M) > 0)
    return M


def schwarzian_potential(z, samples):
    """Seven-point centred differences for -{M,z}/2 on the inner grid."""
    h = z[1]-z[0]
    np.testing.assert_allclose(np.diff(z), h, atol=1e-14, rtol=0)
    m = samples[3:-3]
    odd, even = [], []
    for j in (1, 2, 3):
        plus = samples[3+j:len(z)-3+j]-m
        minus = samples[3-j:len(z)-3-j]-m
        odd.append(plus-minus)
        even.append(plus+minus)
    d1 = (45*odd[0]-9*odd[1]+odd[2])/(60*h)
    d2 = (270*even[0]-27*even[1]+2*even[2])/(180*h*h)
    d3 = (-13*odd[0]+8*odd[1]-odd[2])/(8*h**3)
    assert np.all(d1 > 0)
    return .75*(d2/d1)**2-.5*d3/d1


def invert(z, samples, labels):
    """Estimate (a''/a, c², c² a²) using only Z, M(Z) and channel labels."""
    assert samples.shape == (len(z), 3) and labels.shape == (3, 2)
    design = np.column_stack([np.ones(3), labels])
    return np.linalg.solve(design, schwarzian_potential(z, samples).T)


def weak_defect(z, a, intercept):
    """Weighted mean discrepancy for a''=intercept*a. The test function
    (1-u²)^4 and its first derivative vanish at both endpoints.
    """
    u = z-1.75
    assert u[0] == -1 and u[-1] == 1
    phi = (1-u*u)**4
    ddphi = 8*(7*u*u-1)*(1-u*u)**2
    return abs(simpson(a*(intercept*phi-ddphi), x=z))/simpson(a*phi, x=z)


def score(z, data, case):
    # The independently generated fourth curve remains clean in all cases.
    # Compare the three-channel prediction to both the fourth reconstruction
    # and the true withheld potential. Score a fixed interval away from edges.
    zz = z[3:-3]
    mask = (zz >= .75) & (zz <= 2.75)
    zz = zz[mask]
    A, B, C = invert(z, data[:, :3], CHANNELS[:3])[:, mask]
    withheld = schwarzian_potential(z, data[:, 3])[mask]
    prediction = A+CHANNELS[3, 0]*B+CHANNELS[3, 1]*C
    a0, c0, A0 = np.array([metric(v) for v in zz]).T
    if case == 'inconsistent':
        A0 += .2*np.array([bump(v, 1.5, .5)[0] for v in zz])
    true = A0+c0**2*(CHANNELS[3, 0]+CHANNELS[3, 1]*a0**2)
    invalid = np.count_nonzero((B <= 0) | (C <= 0))
    # Never clip unphysical coefficients or compute a global error on a
    # selectively retained subset. Missing entries flag a rejected metric.
    err_a = err_c = gap = ''
    if not invalid:
        a, c = np.sqrt(C/B), np.sqrt(B)
        err_a, err_c = max(abs(a/a0-1)), max(abs(c/c0-1))
        gap = weak_defect(zz, a, A)
    return dict(case=case, intervals=len(z)-1, h=z[1]-z[0], tested=len(zz),
                invalid=invalid, A_abs=max(abs(A-A0)), B_rel=max(abs(B/c0**2-1)),
                C_rel=max(abs(C/(a0*c0)**2-1)), a_rel=err_a, c_rel=err_c,
                fourth_vs_data=max(abs(prediction-withheld)),
                fourth_vs_truth=max(abs(prediction-true)), weak_defect=gap)


def main():
    grid = np.linspace(.5, 3., INTERVALS[-1]+1)
    rng = np.random.default_rng(20261225)
    signs = rng.choice([-1., 1.], size=(len(grid), 3))
    rows = []
    for inconsistent in (False, True):
        full = np.column_stack([forward(grid, label, inconsistent) for label in CHANNELS])
        for case in (('inconsistent',) if inconsistent else ('clean', 'noise_1e-6')):
            values = full.copy()
            if case == 'noise_1e-6':
                values[:, :3] *= 1+1.e-6*signs
            assert np.all(np.diff(values, axis=0) > 0)
            for n in INTERVALS:
                jump = INTERVALS[-1]//n
                row = score(grid[::jump], values[::jump], case)
                rows.append(row)
                print(case, n, row['a_rel'], row['c_rel'], row['fourth_vs_data'],
                      row['weak_defect'], row['invalid'])
            last = rows[-1]
            if case == 'noise_1e-6':
                assert last['invalid'] > last['tested']//3
            else:
                assert last['invalid'] == 0
                assert last['a_rel'] < 1e-6 and last['c_rel'] < 1e-6
                assert last['fourth_vs_data'] < 2e-6 and last['fourth_vs_truth'] < 5e-5
                assert last['A_abs'] < 5e-5
                if inconsistent:
                    assert .11 < last['weak_defect'] < .12
                else:
                    assert last['weak_defect'] < 1e-7
    with Path(__file__).with_suffix('.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({name: f'{v:.12g}' if isinstance(v, (float, np.floating)) else v
                             for name, v in row.items()})


if __name__ == '__main__':
    main()
