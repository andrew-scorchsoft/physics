"""Heating of an atom by the decoherence term of the two-constant theory.

Off-diagonal elements decay as exp[-K g int dt int d3x (m1-m2)^2],
K = 8 pi^2 G^2/c^3, g = alpha-beta.  This is the master equation
  drho/dt = -(i/hbar)[H,rho] - K g int d3x [m(x),[m(x),rho]].
All rates below are lower bounds, for mass that stays within a of the centre.
"""
from math import pi, sqrt

G, c, hbar, kB = 6.67430e-11, 2.99792458e8, 1.054571817e-34, 1.380649e-23
u, a0, me = 1.66053907e-27, 5.29177e-11, 9.10938e-31
M_RB = 86.909 * u
K = 8 * pi**2 * G**2 / c**3
INV_ALPHA_LIGO = 2.4e-67                 # uniform prior; 8.5e-68 log-uniform
G_MIN = (2 / 3) / INV_ALPHA_LIGO         # alpha-beta >= 2 alpha/3

C_BALL = 45 / (4 * pi)                   # min int|grad m|^2 = C M^2/a^5, support radius a
C_RMS = 35 / (18 * sqrt(3) * pi)         # same, fixed rms mass radius s, m>=0


def power(a, M=M_RB, g=G_MIN, C=C_BALL):
    """Least growth rate of <P^2>/2M in J/s."""
    return hbar**2 * K * g * C * M / a**5


def temp_rate(a, **k):
    """Per-axis M d<v^2>/dt / kB, the convention of 1407.6995 (K/s)."""
    return 2 * power(a, **k) / (3 * kB)


def kick_rate(a, M=M_RB, g=G_MIN, kc=0.0):
    """Least rate of kicks with |k|>kc (1/s): Plancherel + Cauchy-Schwarz."""
    V = 4 * pi * a**3 / 3
    return max(0.0, 2 * K * g * M**2 * (1 / V - kc**3 / (6 * pi**2)))


def watt_per_kg(a, g=G_MIN):
    return power(a, M=1.0, g=g)


# Measurements (sources in REPORT.md)
T_TWEEZER, DEPTH = 6050.0, 0.8e-3 * kB        # 2106.07414: 1/e lifetime, trap depth
KC = sqrt(2 * M_RB * DEPTH) / hbar            # a kick above this leaves the trap
BULK_RAW, BULK_RESID, EARTH = 1e-10, 1e-11, 6.4e-12   # W/kg, 1801.06857


def lens_limit(width, x0=56e-6, v0=0.39e-3, to=1.1, ti=1.8, ideal=True):
    """Per-axis heating (K/s) that gives a refocused width, 1407.6995 numbers."""
    xl2 = x0**2 + (v0 * to)**2
    kap = 1 / ti + (1 - x0**2 / xl2) / to     # lens strength at best focus
    s = 1 - kap * ti
    S = s**2 * to**3 / 3 + s * ti * to**2 + ti**2 * to + ti**3 / 3
    start = (ti * v0 * x0)**2 / xl2 if ideal else 0.0
    return M_RB * (width**2 - start) / S / kB, S
