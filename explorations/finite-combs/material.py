"""Uniform lattice bounds for MATERIAL.md. Units are nm until the SI conversion."""
from math import exp, pi, radians, sin, sqrt

a = 0.407894
pitch = 24500 * a
step = 0.001
sigma_min, effective_max = 0.5, 1.0
volume = 4 * (64 * 0.32 * 80.5 + 64 * 0.32)
area_ratio = 1 / 4 + 4 * (64 * 80.5 + 0.32 + 64 * 0.32 + 64) / volume
loss = area_ratio / pitch * (a / 4 + 2 * effective_max / sqrt(pi) + step / 3)
w = exp(-2 * pi**2 * (sigma_min / a)**2)
eta = (6 * w + 2 * w**3) / (1 - w)**3
variance = a**3 / (96 * pi**1.5 * sigma_min**3)
print("Area sum, loss, ripple, variance", area_ratio, loss, eta, variance)
cross_error, self_error = 0.00084, 0.00186
assert 2 * loss + eta + 1e-6 < cross_error
assert 2 * loss + eta + variance + 1e-6 < self_error

# P78 continuum entries, unchanged under a common rescaling.
bx, by = 0.262150345358, -0.275759669004
ux, uy = 0.300617513931, 0.672857458794
for angle, sign in ((80, 1), (82, -1)):
    r = sin(radians(angle))**2
    total = 2 * bx + (by - bx) * r
    print("Angle, signed sum, minimum slack", angle, total, sign * total - 2 * cross_error)
    assert sign * total > 2 * cross_error
rotated_min = ux + (uy - ux) * sin(radians(80))**2
lower = sqrt(2) * (bx - cross_error) - ux - self_error
upper = sqrt(2) * (bx + cross_error) - rotated_min + self_error
assert lower > 0.066 and upper < -0.28
print("x lower and rotated upper margins", lower, upper)
k0 = 4 * pi * 6.67430e-11 * 19277.9**2 * volume * (pitch * 1e-9)**3
hbar = 6.62607015e-34 / (2 * pi)
ceiling = sqrt(2 * hbar * k0 * 0.066)
print("K0 (N/m), sufficient noise limit (N/sqrt(Hz))", k0, ceiling)
assert ceiling > 5.3e-24
