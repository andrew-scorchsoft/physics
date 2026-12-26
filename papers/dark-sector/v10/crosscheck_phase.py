#!/usr/bin/env python3
"""Independent slope check in N=log(a). Requires SciPy. Run after phase_benchmark.py."""
import csv
import math
from pathlib import Path

from scipy.integrate import solve_ivp


def slope_in_efolds(s, u, mass_ratio, angle):
    drift = s*(u/2 - 1)

    def rhs(n, state):
        theta, speed = state
        mass = mass_ratio*math.exp(drift*n)
        return speed, -(3 + 2*s)*speed - mass**2*math.sin(theta)

    def maximum(n, state):
        return state[1]

    maximum.direction = -1
    result = solve_ivp(rhs, (0, 2), (angle, 0), method="DOP853", events=maximum,
                       rtol=1e-12, atol=(1e-16, 1e-14))
    if not result.success or len(result.t_events[0]) < 2:
        raise RuntimeError(result.message)
    final_n = result.t_events[0][-1]
    final_angle = result.y_events[0][-1, 0]
    return 3 + s*u + 2*math.log(math.sin(final_angle/2)/math.sin(angle/2))/final_n


def main():
    filename = Path(__file__).with_name("phase_benchmark.csv")
    with filename.open(newline="") as source:
        for row in csv.DictReader(source):
            if row["steps_per_period"] != "512":
                continue
            parameters = (float(row[name]) for name in
                          ("s", "u", "initial_m_over_H", "theta_initial"))
            slope = slope_in_efolds(*parameters)
            error = abs(slope-float(row["comoving_energy_slope"]))
            print(f"{row['case']:16s} slope={slope: .10f}  difference={error:.3g}")
            if error >= 1e-8:
                raise RuntimeError("cross-check differs by at least 1e-8")


if __name__ == "__main__":
    main()
