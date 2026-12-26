#!/usr/bin/env python3
"""Test the homogeneous angular equation of the dark-sector EFT (Python >= 3.9).

Run: python3 phase_benchmark.py > phase_benchmark.csv
Uses the standard library. N=log(a) runs from 0 to 2 at constant H.
f/f0=exp(s*N), B/B0=(f/f0)**u in V=B*(1-cos(theta)); g=d log(m)/dN.
Each reported end point is the last positive turning point in this interval.
"""
import csv
import math
import sys


def rk4_step(rhs, x, theta, speed, h):
    """Fourth-order Runge--Kutta step for the original, unaveraged oscillator."""
    k1 = rhs(x, theta, speed)
    k2 = rhs(x + h/2, theta + h*speed/2, speed + h*k1/2)
    k3 = rhs(x + h/2, theta + h*(speed + h*k1/2)/2, speed + h*k2/2)
    k4 = rhs(x + h, theta + h*(speed + h*k2/2), speed + h*k3)
    return (theta + h*(6*speed + h*(k1 + k2 + k3))/6,
            speed + h*(k1 + 2*k2 + 2*k3 + k4)/6)


def reduced_action(amplitude):
    """Frozen pendulum action in units f^2*m, using regularised Simpson quadrature."""
    k = math.sin(amplitude/2)
    panels = 128
    step = math.pi/(2*panels)
    total = 0.
    for j in range(panels + 1):
        u = step*j
        integrand = math.cos(u)**2 / math.sqrt(1 - (k*math.sin(u))**2)
        weight = 1 if j in (0, panels) else (4 if j % 2 else 2)
        total += weight*integrand
    return 8*k*k/math.pi * total*step/3


def run(s, u, initial_mass_ratio, theta_initial, steps_per_period):
    # In x=int(m/H)dN, m/H=R+g*x. Both angular kinetic energy and
    # angular potential scale with B=f^2*m^2. A prime here is d/dx.
    g = s*(u/2 - 1)
    r = initial_mass_ratio
    damping = 3 + 2*s + g
    x_end = r*math.expm1(2*g)/g if g else 2*r

    def rhs(x, theta, speed):
        return -damping*speed/(r + g*x) - math.sin(theta)

    x, theta, speed = 0., theta_initial, 0.
    step = 2*math.pi/steps_per_period
    peaks = [(x, theta)]
    while x < x_end:
        h = min(step, x_end - x)
        next_theta, next_speed = rk4_step(rhs, x, theta, speed, h)
        if speed > 0 and next_speed <= 0:
            # Bracket the next positive turning point to a common phase.
            left, right = 0., h
            for _ in range(38):
                mid = (left + right)/2
                _, v_mid = rk4_step(rhs, x, theta, speed, mid)
                if v_mid > 0:
                    left = mid
                else:
                    right = mid
            dt = (left + right)/2
            angle, _ = rk4_step(rhs, x, theta, speed, dt)
            peaks.append((x + dt, angle))
        x, theta, speed = x + h, next_theta, next_speed

    if len(peaks) < 2:
        raise ValueError("fewer than one full libration on this time interval")
    # At a turning point E/B=1-cos(theta)=2*sin(theta/2)^2.
    initial_potential = 2*math.sin(theta_initial/2)**2
    initial_action = reduced_action(theta_initial)
    max_harmonic_drift = max_action_drift = 0.
    for x_peak, angle in peaks[1:]:
        n = math.log1p(g*x_peak/r)/g if g else x_peak/r
        log_energy_ratio = s*u*n + math.log(2*math.sin(angle/2)**2/initial_potential)
        measured_slope = 3 + log_energy_ratio/n
        harmonic_drift = math.expm1((3 - g)*n + log_energy_ratio)
        action_drift = math.expm1(damping*n +
                                  math.log(reduced_action(angle)/initial_action))
        max_harmonic_drift = max(max_harmonic_drift, abs(harmonic_drift))
        max_action_drift = max(max_action_drift, abs(action_drift))
    return (len(peaks)-1, n, g, measured_slope, max_harmonic_drift, max_action_drift)


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("case", "s", "u", "initial_m_over_H", "theta_initial",
                     "steps_per_period", "complete_cycles", "N_last",
                     "mass_drift_slope", "comoving_energy_slope",
                     "max_relative_drift_a3E_over_m", "max_relative_drift_action"))
    cases = [
        ("slow_minimal", 0.30, 0, 16, 0.001),
        ("medium_minimal", 0.30, 0, 64, 0.001),
        ("fast_minimal", 0.30, 0, 256, 0.001),
        ("fixed_mass", 0.30, 2, 256, 0.001),
        ("reversed_drift", 0.30, 4, 256, 0.001),
        ("fixed_radius", 0., 0, 256, 0.001),
        ("anharmonic", 0.30, 0, 256, 2.6),
    ]
    for name, s, u, ratio, amplitude in cases:
        for steps in (128, 256, 512):
            cycles, *values = run(s, u, ratio, amplitude, steps)
            writer.writerow((name, s, u, ratio, amplitude, steps, cycles,
                             *(f"{value:.10g}" for value in values)))


if __name__ == "__main__":
    main()
