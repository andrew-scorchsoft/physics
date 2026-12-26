"""Referee's own hydrogen number for Theorem 1 (1s to the d-wave continuum).

The proof's bracket runs over all k and is infinite, so k is limited to [0, kmax*u].
"""
import numpy as np
from scipy import integrate, constants as sc
from referee_part1 import K, RH, H0, G, c, hbar
import mpmath as mp

a0 = sc.physical_constants["Bohr radius"][0]
Eh = sc.physical_constants["Hartree energy"][0]
me = sc.m_e
pi = np.pi


def radial2(E, l=2):
    """|<E l|r^2|1s>|^2 per hartree, in a0^4, energy-normalised Coulomb wave (E in hartree)."""
    p = mp.sqrt(2 * E)
    f = lambda r: 2 * mp.exp(-r) * r * r**2 * mp.coulombf(l, -1 / p, p * r)
    v = mp.quad(f, [0, 2, 5, 10, 20, 45])
    return float(v**2 * 2 / (pi * p))


def g_table(n=60):
    E = np.geomspace(1e-3, 60, n)
    return E, np.array([radial2(x) for x in E])


def bracket(E, R2, t, kmax, eta=None):
    """Integral of k^2 u^2 sqrt(g F_t) over w and k in [0, kmax u]; the fast sin^2 is averaged as |sin| -> 2/pi."""
    w = (E + 0.5) * Eh / hbar
    g = (2 / 3) * (me * a0**2)**2 * R2 * hbar / Eh
    u = w / c
    # integral dk k^2 |sin(c(k-u)t/2)|/|u-k|/c * sqrt(2/(pi t))
    L = 2 / pi * (np.log(w * t / 2 * 1) + 0.5772 + np.log(2 / 1) - 0) * 2   # int |sin y|/|y| dy over |y|<w t/2, leading log
    y = np.geomspace(1e-6, 1, 4000)
    core = L + integrate.trapezoid(2 / pi * ((1 + y)**2 + (1 - y)**2 - 2) / y, y)
    far = 0.0
    if kmax > 2:
        z = np.geomspace(2, kmax, 4000)
        far = integrate.trapezoid(2 / pi * z**2 / (z - 1), z)
    ik = u**2 * np.sqrt(2 / (pi * t)) * (core + far) / c
    # F_t is per unit w at fixed k, so x = w - c k and dk = dx/c
    return integrate.trapezoid(u**2 * np.sqrt(g) * ik * w / 1.0 * (E / (E + .5)), np.log(E))


if __name__ == "__main__":
    E, R2 = g_table()
    tot = integrate.trapezoid(R2 * E, np.log(E))
    print(f"continuum share of <r^4> = 22.5 a0^4: {tot:.3f} (d-wave, ionised)")
    pre = RH**3 / (6 * pi**2) * K / (10 * pi**2)
    for t in (4.3e17, 4.3e12, 1e3):
        for km in (2, 10, 100):
            X = pre * t * H0 * bracket(E, R2, t, km)**2
            print(f"t = {t:.1e} s, k < {km:3d} u: q x (Up + A/2) >= {X:.3e} per s")
    w = (E + .5) * Eh / hbar
    g = (2 / 3) * (me * a0**2)**2 * R2 * hbar / Eh
    A = integrate.trapezoid(2 * G / (5 * hbar * c**5) * w**5 * g * E * Eh / hbar, np.log(E))
    print(f"half the graviton rate, summed over the same states: {A/2:.2e} per s")
    b = integrate.trapezoid((w / c)**4.5 * np.sqrt(g) / c * E * Eh / hbar, np.log(E))
    for d in (1, .1, 1e-3):
        print(f"N level within {d} u of the cone: q x (Up + A/2) >= {RH**3/(6*pi**2)*K*d*c/(5*pi**2)*b**2:.2e} per s")
