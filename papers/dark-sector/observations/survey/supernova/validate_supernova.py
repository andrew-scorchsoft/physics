#!/usr/bin/env python3
"""Conditional high-z Gaussian check, covariance rounding, LCDM quadrature, Ωm decomposition."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import cho_factor, cho_solve, solve
from supernova import HubbleDiagram, INPUTS
import hashlib


def main():
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=base/"data")
    parser.add_argument("--output", type=Path, default=base)
    args = parser.parse_args()
    for f, (_, sha) in INPUTS.items():
        assert hashlib.sha256((args.data/f).read_bytes()).hexdigest() == sha
    tbl = np.genfromtxt(args.data/"sn.dat", names=True, dtype=None, encoding="utf8")
    cov_raw = np.loadtxt(args.data/"cov.dat", skiprows=1).reshape(len(tbl),len(tbl))
    cov = 0.5*(cov_raw+cov_raw.T)
    mask = tbl["zHD"] > 0.01
    sn = HubbleDiagram(tbl,cov,mask)
    below = tbl["zHD"][mask]<=1.0
    c_full = cov[np.ix_(mask,mask)]
    raw = cov_raw[np.ix_(mask,mask)]
    low = cho_factor(c_full[np.ix_(below,below)],lower=True)
    cross = c_full[np.ix_(below,~below)]
    high = c_full[np.ix_(~below,~below)]
    weight = cho_solve(low,cross).T
    one_low = np.ones(sum(below))
    o = 1 - weight @ one_low
    precision = one_low @ cho_solve(low,one_low)
    predictive = high - weight @ cross + np.outer(o,o)/precision
    factor = cho_factor(predictive,lower=True)
    trained = np.genfromtxt(base/"desi_training.csv",delimiter=",",names=True)
    conditional_chi, fixed_chi = [], []
    max_symmetrisation_effect = 0
    for i in (0, 2):
        om, eta = trained[i]["Omega_m0"], trained[i]["eta"]
        t = sn.theory(om, eta)
        r = sn.mag - t
        offset = (one_low @ cho_solve(low, r[below]))/precision
        pred_resid = r[~below] - weight @ r[below] - o*offset
        conditional_chi.append(float(pred_resid @ cho_solve(factor,pred_resid)))
        centered_chi, intercept = sn.fit(om, eta)
        fixed_chi.append(centered_chi)
        # Full unsymmetrised matrix, its inverse only enters a quadratic form.
        r_centered = r - intercept
        raw_chi = r_centered @ solve(raw, r_centered, assume_a="gen")
        max_symmetrisation_effect = max(max_symmetrisation_effect,abs(raw_chi-centered_chi))
    exact = 5*np.log10((1+sn.zhel)*np.array([quad(lambda z: (trained[0]["Omega_m0"]*(1+z)**3 +
                  1-trained[0]["Omega_m0"])**-0.5,0,zz)[0] for zz in sn.z])[sn.idx])
    difference = float(np.max(abs(exact-sn.theory(trained[0]["Omega_m0"],0))))
    diagnostics = json.loads((args.output/"supernova-diagnostics.json").read_text())
    conditional = conditional_chi[1]-conditional_chi[0]
    assert abs(conditional-diagnostics["delta_chi2_branch5_z_above1_conditional_on_lower_SN"])<1e-7
    lcdm_low_omega = sn.fit(trained[2]["Omega_m0"],0)[0]
    data = dict(heldout_z_gt1_conditional_chi2_given_low=conditional_chi,
                heldout_delta_chi2=conditional, delta_chi2_due_to_lower_omega_in_LCDM=lcdm_low_omega-fixed_chi[0],
                delta_chi2_due_to_switching_branch_at_fixed_lower_omega=fixed_chi[1]-lcdm_low_omega,
                independently_integrated_LCDM_max_mag_difference=difference,
                covariance_symmetrisation_max_fixed_shape_chi2_difference=float(max_symmetrisation_effect))
    (args.output/"supernova-checks.json").write_text(json.dumps(data,indent=2)+"\n")
    print(json.dumps(data,indent=2))

if __name__ == "__main__":
    main()
