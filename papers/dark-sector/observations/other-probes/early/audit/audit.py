"""Check that smoothing the z=3 polynomial join preserves the early horizon discrepancy.

Run from any directory inside a checkout containing the parent early model.
"""
import csv
import json
from math import asinh, cosh, exp, log, sqrt, tanh
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.special import expit
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent))

from early_extension import Branches, YC, YJ, horizon_bound, model


class Smoothed:
    def __init__(self, original, width, steps):
        self.original = original
        self.width = width
        self.yjoin = YJ
        # The reconstructed analytic branch is needed only inside the short bridge.
        lookback = np.linspace(YJ, YJ + 0.8, steps)
        curve = original.designer(lookback)
        assert curve["x"][-1] > original.xj + width
        self.designer_u = CubicHermiteSpline(curve["x"], curve["U"], curve["Ux"])
        result = solve_ivp(self.rhs, (YJ, YC),
                           [original.xj, original.atjoin["p"] * np.exp(-3 * YJ)],
                           method="DOP853", rtol=2e-12, atol=2e-14, max_step=0.01,
                           dense_output=True)
        if not result.success:
            raise ArithmeticError(result.message)
        self.solution = result.sol

    def values(self, y, x, momentum):
        e, density, velocity, quad_u, quad_du = self.original.quad_values(y, x, momentum)
        t = (x - self.original.xj) / self.width
        if t >= 1:
            return e, density, velocity, quad_du
        g, dg = 0.0, 0.0
        if t > 0:
            g = expit(-1 / t + 1 / (1 - t))
            dg = g * (1 - g) * (1 / t**2 + 1 / (1 - t)**2) / self.width
        u, du = self.designer_u(x), self.designer_u(x, 1)
        smooth_u = u + g * (quad_u - u)
        smooth_du = du + g * (quad_du - du) + dg * (quad_u - u)
        return np.sqrt(e**2 + (smooth_u - quad_u) / 3), density, velocity, smooth_du

    def rhs(self, y, state):
        x, momentum = state
        e, density, velocity, du = self.values(y, x, momentum)
        return [-velocity / e, np.exp(-3 * y) * (du - density / x) / e]

    def E(self, y):
        if y <= YJ:
            return model.totals(-y)[0]
        return self.values(y, *self.solution(y))[0]


def rapidity_crosscheck():
    # Independent evolution equations and frozen common join inputs, without
    # calling Branches, horizon_bound, or the designer functions.
    ob, op, cold, radiation = .049, .265, .265 / .999, .000092
    dark = 1 - ob - cold - radiation
    x0, xj, vj = 64., 64.07247832002562, -.3293721538451089
    uj, gradient, curvature = 2.111171212068487, 2.6510540282193866, 116.8877240572816
    yjoin, ycut = log(4), log(10001)
    dh = 299792.458 / 67.4

    def densities(y, x):
        b, r, d = 3 * ob * exp(3*y), 3 * radiation * exp(4*y), 3 * op * exp(3*y) * x0 / x
        dx = x - xj
        return b, r, d, uj + gradient*dx + curvature*dx**2/2, gradient + curvature*dx

    def rhs(y, state):
        x, rapidity, distance = state
        b, r, d, u, du = densities(y, x)
        nonkin = b + r + d + u
        e = sqrt(nonkin/3) * cosh(rapidity)
        xn = sqrt(6) * tanh(rapidity)  # d x / d ln(a)
        bn = -3*b - 4*r - 3*d + (du - d/x) * xn
        rn = (-3 - bn/(2*nonkin)) * tanh(rapidity) + (d/x-du)/(sqrt(2*nonkin)*e*cosh(rapidity))
        return [-xn, -rn, exp(y)/e]

    dj = quad(lambda z: 1 / sqrt((ob+cold)*(1+z)**3 + radiation*(1+z)**4 + dark), 0, 3)[0]
    b, r, d, u, _ = densities(yjoin, xj)
    lj = asinh(vj/sqrt(2*(b+r+d+u)))
    result = solve_ivp(rhs, (yjoin, ycut), (xj, lj, dj), method="Radau", dense_output=True,
                       rtol=2e-12, atol=1e-14)
    if not result.success:
        raise ArithmeticError(result.message)
    xc, lc, dc = result.sol(ycut)
    b, r, d, u, _ = densities(ycut, xc)
    ecut = sqrt((b+r+d+u)/3) * cosh(lc)
    rows = []
    for z in (200, 500, 1089):
        _, _, distance = result.sol(log(1+z))
        for label, floor in (("total_radiation", sqrt(radiation)),
                             ("photons_only", sqrt(2.4728e-5/.674**2))):
            cross = sqrt(floor/ecut)
            assert 0 < cross < exp(-ycut)
            tail = quad(lambda a: min(1/floor, 1/(a*a*ecut)), 0, exp(-ycut),
                        points=[cross], epsabs=1e-15)[0]
            rows.append({"z": z, "tail_floor": label, "comoving_distance_Mpc": dh*distance,
                         "known_light_horizon_to_z10000_Mpc": dh*(dc-distance),
                         "early_tail_limit_Mpc": dh*tail,
                         "max_100theta_light": 100*(dc-distance+tail)/distance})
    return rows


def write_csv(name, rows):
    with (OUT / name).open("w", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    original = Branches()
    y = np.log1p(500)
    smooth = []
    for width in (0.001, 0.01, 0.05):
        coarse, b = (Smoothed(original, width, n) for n in (600, 1200))
        bound, _ = horizon_bound(b, 500)
        coarse_bound, _ = horizon_bound(coarse, 500)
        err = 100 * abs(coarse_bound - bound)
        assert err < 1e-8
        exit_y = brentq(lambda val: b.solution(val)[0] - original.xj - width, YJ, YC)
        grid = np.linspace(YJ, YC, 2001)
        x, momentum = b.solution(grid)
        # Negative P yields dx/dy>0 exactly wherever E>0; check along the interval.
        assert np.all(momentum < 0) and np.all(np.diff(x) > 0)
        smooth.append({"transition_width_M": width, "exit_redshift": np.expm1(exit_y),
                       "H_over_Href_z500": b.E(y) / model.totals(-y)[0],
                       "max_100theta_light_z500": bound*100, "coarse_fine_difference": err,
                       "largest_sampled_a3_velocity": float(max(momentum))})
    write_csv("smooth_join.csv", smooth)
    rows = rapidity_crosscheck()
    for item in rows:
        if item["tail_floor"] == "total_radiation":
            original_bound, _ = horizon_bound(original, item["z"])
            assert abs(item["max_100theta_light"] - 100*original_bound) < 2e-10
    write_csv("independent_horizon.csv", rows)
    third = []
    for h in (1e-4, 5e-5, 1e-5):
        l, r = original.designer(YJ+h), original.designer(YJ-h)
        third.append(float((l["Uxx"]-r["Uxx"])/(l["x"]-r["x"])))
    assert max(third)-min(third) < 2e-4
    summary = {"late_designer_dimensionless_third_derivatives_near_join": third,
               "quadratic_third_derivative": 0, "number_of_horizon_comparisons": len(rows),
               "bridge_finished_by_redshift_200_in_backwards_integration": bool(smooth[-1]["exit_redshift"] < 200)}
    (OUT / "audit.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
