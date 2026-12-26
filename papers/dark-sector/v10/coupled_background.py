#!/usr/bin/env python3
"""Self-consistent flat-FRW full-cosine/averaged two-field comparison.

Requires Python 3.9+ and SciPy. Use python3 coupled_background.py > coupled_background.csv.
N=ln(a), M_pl=H(0)=1, f=chi>0, constant U=2.1, rho_b(0)=0.15.
The initial turning point and averaged solution have the same energy.
"""
import csv
import math
import sys

from scipy.integrate import solve_ivp


RADIUS0, ENERGY0, POTENTIAL, BARYONS0 = 3.0, 0.75, 2.1, 0.15


def integrate(u, initial_mass, *, relative_tolerance=2e-11):
    b0 = (initial_mass*RADIUS0)**2
    theta0 = 2*math.asin(math.sqrt(ENERGY0/(2*b0)))

    def full(n, state):
        chi, radial_speed, angle, angular_speed, hubble = state
        breaking = b0*(chi/RADIUS0)**u
        angular_potential = 2*breaking*math.sin(angle/2)**2
        angular_kinetic_twice = (chi*angular_speed)**2
        force = chi*angular_speed**2 - u*angular_potential/chi
        return (radial_speed/hubble, -3*radial_speed + force/hubble,
                angular_speed/hubble,
                -(3 + 2*radial_speed/(chi*hubble))*angular_speed
                - breaking*math.sin(angle)/(chi**2*hubble),
                -(BARYONS0*math.exp(-3*n) + radial_speed**2
                  + angular_kinetic_twice)/(2*hubble))

    def averaged(n, state):
        chi, radial_speed, energy, hubble = state
        beta = (u/2 - 1)/chi
        return (radial_speed/hubble, -3*radial_speed - beta*energy/hubble,
                (-3 + beta*radial_speed/hubble)*energy,
                -(BARYONS0*math.exp(-3*n) + radial_speed**2 + energy)/(2*hubble))

    grid = [index/400 for index in range(401)]
    options = dict(method="DOP853", t_eval=grid, rtol=relative_tolerance)
    high = solve_ivp(full, (0, 1), (RADIUS0, 0, theta0, 0, 1),
                     atol=(1e-14, 1e-14, 1e-16, 1e-14, 1e-14), **options)
    low = solve_ivp(averaged, (0, 1), (RADIUS0, 0, ENERGY0, 1),
                    atol=1e-14, **options)
    if not high.success or not low.success:
        raise RuntimeError(high.message + "; " + low.message)
    radius, radial_speed, angle, angular_speed, hubble = high.y
    av_radius, _, _, av_hubble = low.y
    max_friedmann_error = 0.0
    for n, chi, p, theta, v, h in zip(grid, *high.y):
        energy = (chi*v)**2/2 + 2*b0*(chi/RADIUS0)**u*math.sin(theta/2)**2
        total = BARYONS0*math.exp(-3*n) + p**2/2 + POTENTIAL + energy
        max_friedmann_error = max(max_friedmann_error, abs(total/(3*h*h)-1))
    mass_change = (radius[-1]/RADIUS0)**(u/2 - 1) - 1
    return (theta0, radius[-1], av_radius[-1], mass_change, hubble[-1], av_hubble[-1],
            max(abs(hubble/av_hubble - 1)), max(abs(radius/av_radius - 1)),
            max_friedmann_error)


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("u", "initial_m_over_H", "theta_initial",
                     "final_chi", "final_averaged_chi", "final_fractional_mass_change",
                     "final_H", "final_averaged_H", "max_fractional_H_difference",
                     "max_fractional_chi_difference", "max_friedmann_relative_residual"))
    for u in (0, 2, 4):
        for mass in (64., 256.):
            values = integrate(u, mass)
            writer.writerow((u, int(mass), *(f"{value:.11g}" for value in values)))


if __name__ == "__main__":
    main()
