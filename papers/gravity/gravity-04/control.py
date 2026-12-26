"""Stationary shear countercheck without a gravitational model.

Run python control.py with NumPy and SciPy to regenerate control.csv.
Take one real spatial mode with momentum g and shear stress T. The
classical Maxwell-Cattaneo control uses white noise of strength 2 eta/beta:

    g' = -k T,     tau T' = D k g - T + noise,     D = eta/chi.

The stationary variances of g,T are chi/beta, eta/(beta tau), with zero
cross-covariance. The relative entropy of a deterministic mean shift of
the stationary Gaussian path on [-Z,Z] is the initial Gaussian penalty
plus beta/(4 eta) times the integral of (tau T' + T - D k g)^2. The
minimum at g=1 has T=0. For T=-1, g=a+kt and the linear terms in a from
the initial penalty and integral cancel, leaving a=0 at the minimum.

Independent finite samples use only the equilibrium covariance. For n
momentum samples the n-1 shear constraints are exact time averages over
the intervening bins, from conservation. Each adjacent comparison adds
one momentum sample at the same spacing. All data here are synthetic.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.linalg import expm, solve, toeplitz


BETA, CHI, ETA, TAU = 1.5, 2., .8, .625
D = ETA/CHI
Z = 1.


def covariance(k, times):
    """Solve the stationary regression equation, including critical damping."""
    # tau K'' + K' + D k^2 K = 0, K'(0) = 0. The damping discriminant
    # 1-4 tau D k^2 changes sign at k=1 for the chosen constants.
    rate = .5/TAU
    w = rate*np.sqrt(complex(1-4*D*TAU*k*k))
    s = times if w == 0 else np.sinh(w*times)/w
    kernel = CHI/BETA*np.exp(-rate*times)*(np.cosh(w*times)+rate*s).real
    drift = np.array([[0., -k], [D*k/TAU, -1/TAU]])
    cov0 = np.diag([CHI/BETA, ETA/(BETA*TAU)])
    diffusion = np.diag([0., 2*ETA/(BETA*TAU**2)])
    np.testing.assert_allclose(drift@cov0+cov0@drift.T, -diffusion, atol=2e-15)
    for j in (0, len(times)//2, -1):
        np.testing.assert_allclose(kernel[j], (expm(drift*times[j])@cov0)[0, 0],
                                   atol=2e-14, rtol=0.)
    return kernel


def costs(k, dt, cov):
    """Return the constant and ramp costs plus a separate bin-average check."""
    t = dt*(np.arange(len(cov))-(len(cov)-1)/2)
    design = np.column_stack((np.ones_like(t), t))
    sigma = toeplitz(cov)
    # The near-perfect correlation of neighbouring momentum samples makes
    # the direct linear system ill-conditioned. Retain g[0] and transform
    # the remaining observations into increments, an invertible change.
    changed = np.empty_like(sigma)
    changed[0] = np.r_[cov[0], np.diff(cov)]
    changed[:, 0] = changed[0]
    changed[1:, 1:] = np.diff(np.diff(sigma, axis=0), axis=1)
    x = np.vstack((design[0], np.diff(design, axis=0)))
    gram = x.T@solve(changed, x, assume_a='pos')
    np.testing.assert_allclose(gram[0, 1], 0., atol=1e-8)
    S, R = gram[0, 0]/2, k*k*gram[1, 1]/2
    # Covariance of -(g[i+1]-g[i])/(k dt). Its unit cost must match R.
    bins = changed[1:, 1:]/(k*dt)**2
    ones = np.ones(len(t)-1)
    R_bins = ones@solve(bins, ones, assume_a='pos')/2
    return S, R, abs(R_bins/R-1)


def continuum(k, z):
    u = D*k**2*z
    S = BETA/(2*CHI)*(1+u)
    R = BETA/(2*ETA)*(TAU+z*(1+u+u*u/3))
    R_prime = BETA/(2*ETA)*(1+u)**2
    return S, R, R_prime


def main():
    rows = []
    for k in (.5, 1., 2.):
        exact = continuum(k, Z)
        prev = None
        for n in (9, 17, 33, 65, 129, 257):
            dt = 2*Z/(n-1)
            cov = covariance(k, np.arange(n+1)*dt)
            S, R, bins = costs(k, dt, cov[:-1])
            S1, R1, bins1 = costs(k, dt, cov)
            # Recentring after appending the endpoint increases Z by dt/2.
            slope = (R1-R)*2/dt
            ratio = (1/S-1/S1)*(R1-R)*4/(k*dt)**2
            errors = abs(np.array([S, R, slope])/exact-1)
            assert S1 > S and R1 > R
            assert abs(ratio-1) < 1e-8 and max(bins, bins1) < 1e-9
            if prev is not None:
                # The forward derivative need not improve on coarse grids.
                assert np.all(errors[:2] < prev[:2])
                if n >= 33:
                    assert errors[2] < prev[2]
            prev = errors
            rows.append([k, n, dt, S, R, S1, R1, slope, *exact, *errors,
                         abs(ratio-1), max(bins, bins1)])
        assert max(errors) < 4e-3
        print('k, relative errors in S, R, R slope', k, *errors)
    print('Maximum relative errors in identity and bin cost',
          *np.max(np.array(rows)[:, -2:], axis=0))
    with Path(__file__).with_suffix('.csv').open('w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow('k n dt S R S_next R_next slope S_exact R_exact slope_exact '
                     'S_rel R_rel slope_rel identity_rel bins_rel'.split())
        out.writerows([[f'{x:.15g}' for x in row] for row in rows])


if __name__ == '__main__':
    main()
