"""D264 route T. Free lattice fermions in one dimension: exact thermodynamics per flavour.

Checks (1) static momentum susceptibility = e + p for a relativistic gas, using the
lattice energy current J_E / c^2 as momentum; (2) where that fails on a lattice;
(3) w = p/e against the bound w >= T ln q / W - 1. Units: a = 1, c = slope at k = 0.
The flavour number N multiplies chi, e, p, s, W and ln q alike, so N drops out.
"""
import numpy as np
from scipy.optimize import brentq

M = 200000
k = (np.arange(M) + 0.5) / M * np.pi          # 0..pi, even integrand: average over BZ = mean


def bands(name):
    """|energy|, velocity, central charge (c+cbar)/2; negative energies filled"""
    if name == "hopping |sin k|":            # one state per site, eps = sin k: two Weyl points at 0, pi
        return np.sin(k), np.cos(k), 1.0      # central charge 1
    if name == "straight to zone edge":      # 1/r hopping, one right-mover only, central charge 1/2
        return k.copy(), np.ones(M), 0.5
    if name == "two-site (gapless SSH)":     # eps = 2 sin(k/2): cell of two states -> per cell
        return 2 * np.sin(k / 2), np.cos(k / 2), 1.0
    raise ValueError


def thermo(name, T):
    e, v, _ = bands(name)
    x = e / T
    f = 1 / (np.exp(np.minimum(x, 700)) + 1)
    n = 2.0 if name.startswith("two") else 1.0   # one fermion state (E and -E) per k in each case
    p = n * T * np.mean(np.log1p(np.exp(-x)))    # P = f(0) - f(T) with vacuum energy removed
    en = n * np.mean(e * f)
    chi = n * np.mean((e * v) ** 2 * f * (1 - f)) / T
    W = n * np.mean(e) / 2
    return dict(p=p, e=en, s=(p + en) / T, chi=chi, W=W, lnq=n * np.log(2))


for name in ["hopping |sin k|", "straight to zone edge", "two-site (gapless SSH)"]:
    print("\n==", name)
    d = thermo(name, 1.0)
    print(f"W = {d['W']:.5f}, ln q = {d['lnq']:.5f}, causal ceiling 2W/ln q = {2*d['W']/d['lnq']:.4f} c/a,"
          f" capacity ceiling 3 ln q/(pi n) = {3*d['lnq']/np.pi/bands(name)[2]:.4f} c/a")
    print("   T     chi/(e+p)   p/e     bound on p/e   s/s_CFT")
    for T in [0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0, 2.0]:
        r = thermo(name, T)
        print(f"{T:5.2f}  {r['chi']/(r['p']+r['e']):9.5f} {r['p']/r['e']:9.5f} {T*r['lnq']/r['W']-1:9.4f}   {r['s']/(np.pi*bands(name)[2]*T/3):9.5f}")
        assert r['p'] / r['e'] >= T * r['lnq'] / r['W'] - 1
    for tol in (0.01, 0.1):
        F = lambda T: abs(thermo(name, T)['chi'] / (thermo(name, T)['p'] + thermo(name, T)['e']) - 1) - tol
        print(f"momentum rule off by {tol:.0%} at T = {brentq(F, 0.01, 1.0):.4f} c/a")

# leading lattice correction for sin k: chi/(e+p) = 1 - A T^2
for T in (0.01, 0.02):
    r = thermo("hopping |sin k|", T)
    print("A =", (1 - r['chi'] / (r['p'] + r['e'])) / T ** 2, " exact 14 pi^2/15 =", 14 * np.pi ** 2 / 15)
