"""Reproduce the harmonic misalignment table and verify the onset match.

Run python benchmark.py for the table (standard library only).
Run python benchmark.py --verify to integrate the original radiation-era angle
equation for three radius histories (requires NumPy and SciPy).
"""

import argparse
from math import gamma, pi, sqrt


# v9 cosmology. Natural units are eV; the printed displacement uses GeV.
M_REDUCED_EV = 2.435e27
H0_EV = 67.4 * 1000 / 3.0856775814913673e22 * 6.582119569e-16
OMEGA_R = 9.2e-5
OMEGA_DM = 0.265
BETA_REFERENCE = 0.038


def number_ratio(radius_slope):
    """Exact late comoving number / sudden 3H=m result at fixed angle."""
    p = radius_slope
    if not -0.5 < p < 2:
        raise ValueError("Use the branch with an early regular constant angle.")
    nu = (1 + 2 * p) / (2 * (2 - p))
    envelope = 2**nu * gamma(1 + nu) * sqrt(2 / pi)
    return envelope**2 * ((2 - p) / 3) ** (2 * nu + 1)


def constant_radius_result(mass_ev, beta=BETA_REFERENCE):
    a3 = sqrt(3 * H0_EV * sqrt(OMEGA_R) / mass_ev)
    density_today = 3 * M_REDUCED_EV**2 * H0_EV**2 * OMEGA_DM
    displacement_sudden = sqrt(2 * density_today / (mass_ev**2 * a3**3))
    displacement_exact = displacement_sudden / sqrt(number_ratio(0))
    r_max = 2 * beta / (1 - beta) * (displacement_exact / M_REDUCED_EV) ** 2
    return 1 / a3 - 1, displacement_sudden / 1e9, displacement_exact / 1e9, r_max


def verify_number_ratio(p):
    """Integrate in log(a/a3); no Bessel function is used in the evolution."""
    import numpy as np
    from scipy.integrate import solve_ivp

    # s=a/a3, m/H=3*s**(2-p), f/f3=s**p. Use x=integral(m dt) only
    # to sample uniformly over complete oscillations in the measurement.
    x_samples = np.linspace(300, 300 + 20 * pi, 2001)
    log_a_samples = np.log((2 - p) * x_samples / 3) / (2 - p)
    log_a_initial = np.log(1e-5 / 3) / (2 - p)

    def angular_equation(log_a, state):
        theta, velocity = state
        mass_over_hubble = 3 * np.exp((2 - p) * log_a)
        return velocity, -(1 + 2 * p) * velocity - mass_over_hubble**2 * theta

    sol = solve_ivp(
        angular_equation, (log_a_initial, log_a_samples[-1]), (1.0, 0.0),
        t_eval=log_a_samples, method="DOP853", rtol=1e-11, atol=1e-14,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    theta, velocity = sol.y
    scale = np.exp(log_a_samples)
    mass_over_hubble = 3 * scale ** (2 - p)
    # a^3 rho/m divided by the sudden value, a3^3 m3 f3^2 theta_i^2 / 2.
    numbers = scale ** (3 + p) * (theta**2 + (velocity / mass_over_hubble) ** 2)
    measured = np.mean((numbers[1:] + numbers[:-1]) / 2)
    expected = number_ratio(p)
    relative_error = abs(measured / expected - 1)
    if relative_error > 5e-5:
        raise AssertionError(f"p={p}: relative error {relative_error:.3g}")
    print(f"p={p:g}  analytic={expected:.8f}  integrated={measured:.8f}"
          f"  relative difference={relative_error:.2g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="also run the ODE checks")
    args = parser.parse_args()
    print("mass[eV]      z_3H=m    sudden_X[GeV]    exact_X[GeV]    r_ceiling")
    for mass in (1e-20, 3e-20, 1e-19):
        z3, xs, xe, r = constant_radius_result(mass)
        print(f"{mass:.2e}  {z3:.4e}    {xs:.4e}      {xe:.4e}      {r:.4e}")
    if args.verify:
        for slope in (-0.25, 0.0, 1.0):
            verify_number_ratio(slope)
