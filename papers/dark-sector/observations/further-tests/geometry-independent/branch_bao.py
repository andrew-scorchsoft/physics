#!/usr/bin/env python3
"""Profile DESI DR2 Gaussian BAO for the constant-U, present-turning-point polar branch.

Run: python branch_bao.py /path/to/data > branch_bao.csv
The directory must contain the public all-tracer mean (mean.txt) and covariance
(cov.txt). No network access. Python >=3.9, NumPy, SciPy.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import solve_triangular
from scipy.optimize import minimize_scalar


def background(z, omega, baryons, eta, independent=False):
    """Return comoving distance in c/H0 units, H/H0, chi/chi0 and dchi/d(H0*t)/Mpl."""
    d = omega - baryons
    if not 0 <= baryons <= omega < 1 or eta < 0:
        raise ValueError("outside positive-density parameter domain")

    def expansion(scale, x, p):
        return np.sqrt((baryons + d/x)*scale + 1 - omega + p*p/6)

    if independent:
        # Evolve the expansion by Raychaudhuri in z; Friedmann is now a check.
        def redshift_rhs(redshift, state):
            x, p, h, distance = state
            a_inv = 1 + redshift
            dark = d*a_inv**3/x
            return [-eta*p/(a_inv*h),
                    (3*p - 3*eta*dark/(x*h))/a_inv,
                    (3*(baryons*a_inv**3 + dark) + p*p)/(2*a_inv*h), 1/h]
        check = solve_ivp(redshift_rhs, (0., z[-1]), (1., 0., 1., 0.), t_eval=z,
                          method="DOP853", rtol=1e-11, atol=1e-13)
        if not check.success:
            raise RuntimeError(check.message)
        x, p, h, distance = check.y
        if np.max(np.abs(h/expansion((1+z)**3, x, p)-1)) > 1e-9:
            raise RuntimeError("Friedmann constraint failed")
    else:
        # y=ln(1+z), x=chi/chi0, p=dot(chi)/(Mpl H0), eta=Mpl/chi0.
        def log_redshift_rhs(y, state):
            x, p, distance = state
            scale = math.exp(3*y)
            dark = d*scale/x
            h = expansion(scale, x, p)
            return [-eta*p/h, 3*p - 3*eta*dark/(x*h), math.exp(y)/h]
        y = np.log1p(z)
        solution = solve_ivp(log_redshift_rhs, (0., y[-1]), (1., 0., 0.), t_eval=y,
                             method="DOP853", rtol=2e-10, atol=2e-12)
        if not solution.success:
            raise RuntimeError(solution.message)
        x, p, distance = solution.y
        h = expansion((1+z)**3, x, p)
    if np.any(x <= 0) or np.any(h <= 0):
        raise RuntimeError("singular or non-expanding trajectory")
    return distance, h, x, p


class GaussianBAO:
    def __init__(self, folder, omit_redshift=None):
        with (folder/"mean.txt").open() as source:
            raw = np.array([line.split() for line in source
                            if line.strip() and not line.lstrip().startswith("#")])
        self.z, self.labels = raw[:, 0].astype(float), raw[:, 2]
        self.means = raw[:, 1].astype(float)
        covariance = np.loadtxt(folder/"cov.txt")
        if covariance.shape != (len(raw), len(raw)) or not np.allclose(covariance,covariance.T):
            raise ValueError("unexpected covariance or data layout")
        if omit_redshift is not None:
            keep = ~np.isclose(self.z, omit_redshift, rtol=0., atol=1e-8)
            if np.all(keep):
                raise ValueError("specified redshift does not occur")
            self.z, self.labels, self.means = self.z[keep], self.labels[keep], self.means[keep]
            covariance = covariance[np.ix_(keep, keep)]
        self.chol = np.linalg.cholesky(covariance)
        self.white = solve_triangular(self.chol, self.means, lower=True)
        self.zeval, self.indices = np.unique(self.z, return_inverse=True)

    def fit_at(self, omega, baryons, eta, *, independent=False):
        dm, h, _, _ = background(self.zeval, omega, baryons, eta, independent)
        dh = 1/h
        templates = {"DM_over_rs":dm, "DH_over_rs":dh,
                     "DV_over_rs":np.cbrt(self.zeval*dm**2*dh)}
        shape = [templates[label][i] for label, i in zip(self.labels, self.indices)]
        white_shape = solve_triangular(self.chol, shape, lower=True)
        amplitude = white_shape @ self.white / (white_shape @ white_shape)
        if amplitude <= 0:
            raise ValueError("calibration has left the physical domain")
        residual = self.white - amplitude*white_shape
        return residual @ residual, amplitude

    def profile(self, baryons, eta):
        # Bracket every grid minimum and explicitly include both endpoints.
        grid = np.linspace(baryons, 0.8, 31)
        evaluate = lambda om: self.fit_at(om, baryons, eta)[0]
        values = [evaluate(om) for om in grid]
        candidates = [grid[0],grid[-1]]
        for i in range(1, len(grid)-1):
            if values[i] <= min(values[i-1],values[i+1]):
                result = minimize_scalar(evaluate,bounds=(grid[i-1],grid[i+1]),
                                         method="bounded", options={"xatol":2e-9})
                candidates.append(result.x)
        omega = min(candidates, key=evaluate)
        chi2, amplitude = self.fit_at(omega, baryons, eta)
        return omega, amplitude, chi2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir", type=Path)
    parser.add_argument("--baryons", type=float, default=0.05)
    parser.add_argument("--omit-redshift",type=float,default=None,
                        help="remove this tracer bin and its covariance rows/columns")
    parser.add_argument("--dense", action="store_true", help="include additional eta grid for plots")
    options = parser.parse_args()
    bao, b = GaussianBAO(options.data_dir, options.omit_redshift), options.baryons
    etas = [0., 0.1, 0.2, 1/3, 0.5, 1., 2.]
    if options.dense:
        etas = sorted(set([*etas,*np.linspace(0., 2., 81)]))
    baseline = bao.profile(b, 0.)[2]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("eta","chi0_Mpl","Omega_m0","c_over_H0_rd","chi2",
                     "delta_chi2","independent_abs_chi2_diff","max_Hx","max_eta_abs_p",
                     "chi_at_zmax_over_chi0","phase_mass_at_zmax_over_m0"))
    for eta in etas:
        omega, amplitude, chi2 = bao.profile(b, eta)
        check = bao.fit_at(omega, b, eta, independent=True)[0]
        z = np.linspace(0., bao.zeval[-1], 401)
        dm, h, x, p = background(z, omega, b, eta)
        if eta == 0:
            exact_dist = [quad(lambda zz: 1/np.sqrt(omega*(1+zz)**3+1-omega),0,zz)[0]
                          for zz in bao.zeval]
            dd = background(bao.zeval, omega,b,eta)[0]
            if np.max(np.abs(dd/exact_dist-1)) > 1e-8:
                raise RuntimeError("LCDM quadrature limit failed")
        if abs(check-chi2)>1e-6:
            raise RuntimeError("independent likelihood check failed")
        data = [eta, 1/eta if eta else math.inf, omega, amplitude, chi2,
                chi2-baseline, abs(check-chi2), max(h*x),max(eta*abs(p)), x[-1], 1/x[-1]]
        writer.writerow([f"{value:.10g}" for value in data])


if __name__ == "__main__":
    main()
