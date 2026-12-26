"""Referee's checks for part 5 (the blind report and how it fits with PROOF.md)."""
import numpy as np
from scipy import integrate, constants as sc
from referee_part1 import K, RH, H0, G, c, hbar, pi
mu, eV = sc.u, sc.e
tH, rho_c, B = 1 / H0, 3 * H0**2 / (8 * pi * G) * c**2, RH**3 / (6 * pi**2)

print("Heat floor, any shape inside a: 3 hbar G/(2 a^3)")
for a in (6e-15, 5e-15):
    P = 1.5 * hbar * G / a**3
    print(f"  a = {a*1e15:.0f} fm: {P:.3f} W/kg = 10^{np.log10(P/1e-11):.1f} x 1e-11 W/kg, 10^{np.log10(P/1e-10):.1f} x 1e-10 W/kg")

print("\nCarbon-12, 4.44 MeV. Transition density r d(rho)/dr of a two-parameter Fermi shape, position space")
B2 = 39.7e-60; w = 4.43891e6 * eV / hbar
r = np.linspace(1e-3, 14, 40001) * 1e-15
for R, d in ((2.36e-15, .52e-15), (2.1e-15, .45e-15)):
    x = np.exp((r - R) / d); t = r * x / (1 + x)**2
    t /= integrate.simpson(t * r**4, x=r)
    inner = integrate.cumulative_simpson(t * r**4, x=r, initial=0)
    print(f"  R = {R*1e15:.2f}, d = {d*1e15:.2f} fm: {G/hbar*4*pi/5*4*mu**2*B2*2*integrate.simpson(t*inner/r, x=r):.2e} per s")
print(f"  least for any shape inside 4 fm: {G/hbar*4*pi/5*4*mu**2*B2/(4e-15)**5:.2e} per s")
nC = 1e8 / 120.19 * 9 * sc.N_A
print(f"  Borexino: 1329 events in 488 live days in 100 t: {1329/(488*86400*nC):.1e} per nucleus per s")

A5 = 2 * G * w**5 / (5 * hbar * c**5) * 8 * pi / 15 * 4 * mu**2 * B2
print(f"\nLight cone: 5 x graviton rate = {A5:.2e}. D = |R| gives Up = |R| - Im R, which is ZERO at the pole itself.")
for lab, eps in (("line 0.06 ps wide", 1.68e13 / 2), ("age of the universe", H0)):
    # |R| ~ 1/(2u|k-u|) either side, to 10% of u, against pi/(2u) for the pole
    L = 2 * np.log(.1 * w / eps) / pi
    print(f"  real part of 1/p^2 within 10% of the cone, {lab}: Up >= {(L-1)*A5/2:.1e} per s")
print(f"Friction that hides carbon from 7e-36: {(1.56e-15/2)**2/7e-36:.0e} per s extra downwards (field noise kept that quiet)")

print("\nk^2 running shared with the waves: N = 8 pi l_P^2 k^2, k up to 1/(3 angstrom)")
lp2 = hbar * G / c**3
print(f"  wave energy over critical 10^{np.log10(B*8*pi*lp2*(1/3e-10)**5/5):.0f}")

print("\nThe 1 micrometre survivor")
b, ws = 1e-6, 3e10
fac = lambda W: 1 / (1 + (W / ws)**5)
Lg = lambda W: np.log(W * tH) / (2 * pi)
wh = 510 * sc.k / hbar; Q2 = 2 / 3 * (1.67262e-27 / 2 * (.7414e-10)**2)**2
Up = 2 * G * wh**5 / (5 * hbar * c**5) * Q2 * Lg(wh) / fac(wh) * np.exp(-(b * wh / c)**2)
print(f"  28 um line of H2: {Up:.1e} per s against 1.4e-14 allowed")
W = np.geomspace(1, 1e16, 200001)
q = integrate.simpson(hbar * W**4 * Lg(W) * fac(W) / (pi**2 * c**3), x=np.log(W)) / rho_c
print(f"  travelling waves: {q:.1e} of critical")
print(f"  depth of its hole in N at 28 um: factor {fac(wh):.1e}, on top of N falling as |p^2| towards the cone")
rf = hbar * W**3 * Lg(W) / fac(W) / (pi**2 * c**3) * np.exp(-(b * W / c)**2)
print(f"  loss kernel peaks at w = {W[np.argmax(rf)]:.1e} rad/s, {2*pi*c/W[np.argmax(rf)]*1e6:.0f} um")
def absorbed(P, tau=None):                          # W/m^3, viscosity P tau/(1 + w^2 tau^2); None = largest possible
    eta = P / (2 * W) if tau is None else P * tau / (1 + (W * tau)**2)
    return integrate.simpson(16 * pi * G / c**2 * eta * rf * W, x=np.log(W))
print(f"  copper electrons, largest possible: {absorbed(8.5e28*sc.m_e*1.57e6**2/5)/8960:.1e} W/kg")
Rn = 1.1e4; Vol = 4 / 3 * pi * Rn**3; Lmax = 4 * pi * Rn**2 * sc.sigma * 4.2e4**4
print(f"  neutron star at 42,000 K gives off {Lmax:.1e} W. Mean pressure 1e34 Pa:")
for tau in (None, 1e-12, 1e-10, 1e-8):
    print(f"    collision time {tau}: heated by {absorbed(1e34, tau)*Vol:.1e} W")
S1 = hbar * c / b / pi / 4 / (8 * pi**1.5 * b**3)
print(f"  size of the still-field noise energy (grad Phi)^2/8 pi G up to c/b: {S1/rho_c:.1e} of critical. In Newtonian gravity its sign is NEGATIVE.")
