"""Independent finite-difference check of the charged exteriors.

Run python charged_check.py beside charged.py to regenerate charged_check.csv.
For the pair.py examples the parameter is minus epsilon. Positive values
refer to delta in charged.py. Only the two fields() functions are imported. Work in coordinates (t,x,y,b), not
optical distance. Differentiate the metric and the gauge potential as
sampled, without using the generating relations for q, f or the stress.
The returned scalar derivative is the radial covector d phi/db.

The Ricci convention has R^i_j=-3 delta^i_j in unit-radius AdS. Errors
are absolute residuals in these dimensionless units, with a second set
scaled by 1 + the sum of the absolute terms on both sides of each
equation. Einstein errors are maxima over all mixed components.
"""
import csv
from functools import lru_cache
from pathlib import Path

import numpy as np

from charged import fields
from pair import fields as axis


OFFSETS = np.arange(-4, 5)
FIRST = np.array([1/280, -4/105, 1/5, -4/5, 0, 4/5, -1/5, 4/105, -1/280])
SECOND = np.array([-1/560, 8/315, -1/5, 8/5, -205/72, 8/5, -1/5, 8/315, -1/560])
EXPECTED_Q = np.sqrt(3.)


@lru_cache(maxsize=None)
def sample(b, delta):
    row = axis(b,-delta) if delta<=0 else fields(b,delta)
    f, v = row['f'], row['v']
    assert min(f, v, row['q'], row['dphi'], row['Z']) > 0
    return np.array([-f/b**2, 1/b**2, 1/b**2, f/(v*b)**2,
                     row['At'], row['Z'], row['U'], row['dphi']])


def connection_numerator(diagonal_prime):
    """Return 2 Gamma with the first index lowered."""
    dg = np.zeros((4, 4, 4))
    dg[3] = np.diag(diagonal_prime)
    return dg.transpose(1, 0, 2)+dg.transpose(1, 2, 0)-dg


def ricci(g, g1, g2):
    """Form R_ij by differentiating the Christoffel symbols."""
    inv = (1/g)[:, None, None]
    G = .5*inv*connection_numerator(g1)
    G1 = .5*inv*connection_numerator(g2)-(g1/g)[:, None, None]*G
    R = G1[3].copy()
    R[:, 3] -= np.einsum('kik->i', G1)
    R += np.einsum('kij,lkl->ij', G, G)
    R -= np.einsum('lik,kjl->ij', G, G)
    return R


def check(b, delta, h):
    values = np.array([sample(float(b+j*h), delta) for j in OFFSETS])
    centre = values[4]
    diff = values-centre
    first = FIRST@diff/h
    second = SECOND@diff/h**2
    g, g1, g2 = centre[:4], first[:4], second[:4]
    _, Z, U, phi1 = centre[4:]
    At1, Z1, U1, phi2 = first[4:]
    At2 = second[4]
    gi = np.diag(1/g)
    F = np.zeros((4, 4))
    F[3, 0], F[0, 3] = At1, -At1
    electric = gi@F@gi@F.T
    F2 = np.trace(electric)
    dphi = np.array([0., 0., 0., phi1])
    lhs = gi@ricci(g, g1, g2)
    terms = np.array([.5*gi@np.outer(dphi, dphi), .5*U*np.eye(4),
                      .5*Z*(electric-.25*F2*np.eye(4))])
    error = abs(lhs-terms.sum(axis=0))
    relative = error/(1+abs(lhs)+abs(terms).sum(axis=0))

    # The radial Maxwell flux sqrt(-g) Z F^{bt} must be constant.
    vol = np.sqrt(-np.prod(g))
    log_vol_prime = .5*np.sum(g1/g)
    factor = vol*Z/(g[0]*g[3])
    flux = factor*At1
    change = log_vol_prime+Z1/Z-g1[0]/g[0]-g1[3]/g[3]
    maxwell = abs(factor*At2+flux*change)
    scaled_maxwell = maxwell/(1+abs(factor*At2)+abs(flux*change))

    # Box phi = U_phi + Z_phi F^2/4 for the stated action.
    box = (phi2+(log_vol_prime-g1[3]/g[3])*phi1)/g[3]
    force, coupling = U1/phi1, Z1*F2/(4*phi1)
    scalar = abs(box-force-coupling)
    scaled_scalar = scalar/(1+abs(box)+abs(force)+abs(coupling))
    return [np.max(error), maxwell, scalar, np.max(relative), scaled_maxwell,
            scaled_scalar, abs(flux/(2 if delta<=0 else EXPECTED_Q)-1)]


def main():
    # An independent exact metric check also tests the curvature convention.
    ads = np.array([-1., 1., 1., 1.])
    np.testing.assert_allclose(ricci(ads, -2*ads, 6*ads), -3*np.diag(ads))
    rows = []
    for delta in (0., -.1, 1., .1, .001):
        for refinement in (1, 2):
            errors = []
            # The last probes reach into the rapid variation at delta=.001.
            grid = [i/100 for i in range(5, 97)]+[.98, .99, .999, .9999]
            for b in grid:
                h = min(.0025, .03*b, .03*(1-b))/refinement
                result = check(b, delta, h)
                rows.append([delta, refinement, b, h, *result])
                errors.append(result)
            worst = np.max(errors, axis=0)
            print('delta, refinement, maximum errors', delta, refinement, *worst)
            assert max(worst[3:]) < (3e-6 if refinement == 1 else 2e-7)
    with Path(__file__).with_suffix('.csv').open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow('family_parameter refinement b step Einstein_abs Maxwell_abs scalar_abs '
                        'Einstein_scaled Maxwell_scaled scalar_scaled flux_rel'.split())
        writer.writerows([[f'{x:.14g}' for x in row] for row in rows])


if __name__ == '__main__':
    main()
