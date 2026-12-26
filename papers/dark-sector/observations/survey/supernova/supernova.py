#!/usr/bin/env python3
"""Pantheon+ external prediction and SN-only test of seven fixed polar radii."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import minimize_scalar
from branch_bao import background


BASE = ("https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/"
        "82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/")
INPUTS = {
    "sn.dat": ("Pantheon%2BSH0ES.dat", "1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8"),
    "cov.dat": ("Pantheon%2BSH0ES_STAT%2BSYS.cov", "abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc"),
}


class HubbleDiagram:
    def __init__(self, table, covariance, mask):
        self.z, self.idx = np.unique(table["zHD"][mask], return_inverse=True)
        self.zhel = table["zHEL"][mask]
        self.mag = table["m_b_corr"][mask]
        self.cov = covariance[np.ix_(mask, mask)]
        lower = cholesky(self.cov, lower=True)
        self.whiten = lambda v: solve_triangular(lower, v, lower=True, check_finite=False)
        self.one = self.whiten(np.ones(len(self.mag)))
        self.one_norm = self.one @ self.one
        self.data = self.whiten(self.mag)

    def theory(self, omega, eta, independent=False):
        distance = background(self.z, omega, 0.05, eta, independent)[0][self.idx]
        return 5.0 * np.log10((1.0 + self.zhel) * distance)

    def centre(self, whitened):
        return whitened - self.one * ((self.one @ whitened) / self.one_norm)

    def fit(self, omega, eta, independent=False):
        resid = self.data - self.whiten(self.theory(omega, eta, independent))
        offset = (resid @ self.one) / self.one_norm
        residual = resid - offset * self.one
        return residual @ residual, offset

    def profile(self, eta):
        grid = np.linspace(0.05, 0.80, 31)
        objective = lambda om: self.fit(om, eta)[0]
        values = [objective(om) for om in grid]
        pts = [grid[0], grid[-1]]
        for i in range(1, len(grid)-1):
            if values[i] <= min(values[i-1], values[i+1]):
                opt = minimize_scalar(objective, bounds=(grid[i-1],grid[i+1]),
                                      method="bounded", options={"xatol": 2e-9})
                pts.append(opt.x)
        om = min(pts, key=objective)
        chi2, offset = self.fit(om, eta)
        return om, chi2, offset

    def matched(self, lcdm_om, branch_om):
        baseline = self.theory(lcdm_om, 0)
        model = self.theory(branch_om, 0.2)
        template = self.centre(self.whiten(model - baseline))
        residual = self.centre(self.whiten(self.mag - baseline))
        norm = np.linalg.norm(template)
        projection = (template @ residual) / norm
        return {"template_distance": float(norm), "Z_given_LCDM": float(projection),
                "Z_given_branch5": float(projection-norm), "amplitude": float(projection/norm),
                "amplitude_sigma": float(1/norm),
                "delta_chi2_from_projection": float(norm**2 - 2*norm*projection)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="Fetch pinned source bytes if missing")
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    args.data.mkdir(parents=True, exist_ok=True)
    args.output.mkdir(parents=True, exist_ok=True)
    for name, (path, sha) in INPUTS.items():
        file = args.data/name
        if args.download and not file.exists():
            file.write_bytes(urlopen(BASE+path, timeout=90).read())
        if hashlib.sha256(file.read_bytes()).hexdigest() != sha:
            raise RuntimeError(f"Missing or changed data for {name}")
    table = np.genfromtxt(args.data/"sn.dat", names=True, dtype=None, encoding="utf-8")
    with (args.data/"cov.dat").open() as src:
        dimension = int(src.readline())
        covariance = np.loadtxt(src).reshape(dimension, dimension)
    if len(table) != dimension or dimension != 1701:
        raise ValueError("Covariance and Hubble diagram mismatch")
    asymmetry = np.abs(covariance-covariance.T).max()
    if asymmetry > 3.01e-8:
        raise ValueError("Unexpected asymmetry; check provenance before symmetrising")
    covariance = (covariance + covariance.T) / 2
    diagnostic = {"covariance_raw_max_asymmetry": float(asymmetry), "selections": {}}
    training = np.genfromtxt(Path(__file__).resolve().parent/"desi_training.csv", delimiter=",", names=True)
    rows = []
    for label, maxz in [("full", np.inf), ("through_z1", 1.0)]:
        mask = (table["zHD"]>0.01) & (table["zHD"]<=maxz)
        sn = HubbleDiagram(table, covariance, mask)
        trained = []
        local = []
        for row in training:
            eta = row["eta"]
            chi2, offset = sn.fit(row["Omega_m0"], eta)
            om, local_chi2, local_offset = sn.profile(eta)
            independent = sn.fit(row["Omega_m0"], eta, independent=True)[0]
            if abs(chi2-independent) > 1e-6:
                raise ValueError("Independent background integration failed")
            trained.append(chi2)
            local.append(local_chi2)
            rows.append([label, int(sum(mask)), eta,row["chi0_Mpl"],row["Omega_m0"],chi2,
                         chi2-trained[0],offset,om,local_chi2,local_chi2-local[0],local_offset,
                         abs(chi2-independent)])
        matched = sn.matched(training[0]["Omega_m0"],training[2]["Omega_m0"])
        if abs(matched["delta_chi2_from_projection"] - (trained[2]-trained[0])) > 1e-7:
            raise ArithmeticError("Mismatch in external contrast")
        diagnostic["selections"][label] = dict(
            n_light_curves=int(sum(mask)), n_unique_CID=int(len(np.unique(table["CID"][mask]))),
            zmin=float(sn.z[0]), zmax=float(sn.z[-1]), five_radius_diagnostic=matched)
    with (args.output/"supernova-results.csv").open("w") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["selection","n","eta","chi0_over_M","omega_m_DESI","chi2_DESI_shape","delta_DESI_shape",
                         "intercept_DESI_shape","omega_m_SN_fit","chi2_SN_fit","delta_SN_fit",
                         "intercept_SN_fit","independent_chi2_abs_diff"])
        writer.writerows(rows)
    diagnostics = diagnostic["selections"]
    a = diagnostics["full"]["five_radius_diagnostic"]
    b = diagnostics["through_z1"]["five_radius_diagnostic"]
    diagnostic["delta_chi2_branch5_z_above1_conditional_on_lower_SN"] = (a["delta_chi2_from_projection"]
                                                                         - b["delta_chi2_from_projection"])
    (args.output/"supernova-diagnostics.json").write_text(json.dumps(diagnostic, indent=2)+"\n")


if __name__ == "__main__":
    main()
