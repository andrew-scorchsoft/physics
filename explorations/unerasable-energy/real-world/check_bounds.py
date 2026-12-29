"""Rescale published numbers into one language: k = (weight found) / (weight energy conservation asks for).

k = 1 is general relativity. eta = k - 1. Every input is a number printed in the source
named beside it. Nothing here analyses raw data. First-order error propagation throughout.
"""
import math
import random

G, c, MSUN, KB = 6.67430e-11, 2.99792458e8, 1.98841e30, 8.617333e-5  # SI; KB in eV/K
AMU = 931.494  # MeV


def show(name, k, lo, hi, note):
    print(f"{name:46s} k = {k:9.3g}  (-{lo:.3g} / +{hi:.3g})  {note}")


print("1. Lunar composition test, arXiv:2212.09407, |S(Al,Fe)| < 3.9e-14; 1986 value 4e-12")
coul = lambda Z, A: 0.711 * Z * (Z - 1) / A ** (1 / 3) / (A * AMU)   # semi-empirical Coulomb share of mass
dC = coul(26, 56) - coul(13, 27)
dB = (8.7903 - 8.3315) / AMU                                          # binding energy per nucleon, MeV
print(f"   Coulomb share differs by {dC:.2e}, total nuclear binding share by {dB:.2e}")
print(f"   check: 1986 limit gives zeta_3 < {4e-12/(dC/2):.1e} (Will 2014 prints 1e-8)")
print(f"   2023 limit gives |active-passive| for Coulomb energy < {3.9e-14/dC:.1e}, nuclear binding < {3.9e-14/dB:.1e}")

print("\n2. Sun: nuclear energy leaving as light (1 sigma, rates in 1e-14 per year)")
L = 3.828e26; yr = 3.15576e7
rad = L * yr / (c * c * MSUN) * 1e14
print(f"   check: L/(M c^2) = {rad:.3f} (Pitjeva et al. print 6.760)")
Gdot, sG = -0.50, 0.96                                                # LLR, arXiv:2012.12032
for lab, gm, sgm, wind, sw in [
    ("EPM2019, their wind 4.8+-1.8 (3 sigma)", -10.2, 1.4 / 3, 4.8, 0.6),
    ("EPM2019, wind 2-3", -10.2, 1.4 / 3, 2.5, 0.5),
    ("MESSENGER (Genova 2018), wind 4.8", -6.13, 1.47, 4.8, 0.6),
    ("MESSENGER (Genova 2018), wind 2-3", -6.13, 1.47, 2.5, 0.5)]:
    k = (-(gm - Gdot) - wind) / rad
    s = math.sqrt(sgm ** 2 + sw ** 2 + sG ** 2) / rad
    show("   " + lab, k, s, s, "")

print("\n3. Double pulsar: rotation energy leaving as wind and light (arXiv:2112.06795, eqs 42-47)")
obs, sobs = -1.247752e-12, 7.9e-17
gr, sgr = -1.247827e-12, 6.5e-18
pred, sp = 2.9e-17, 0.2e-17
k = (obs - gr) / pred
s = math.hypot(sobs, sgr) / pred
show("   spin-down mass loss", k, s, s, "1 sigma")
I45, P, Pd, Pb, M = 1.27, 0.022699, 1.76e-18, 8834.5, 2.587
mdot = 4 * math.pi ** 2 * I45 * 1e38 * Pd / P ** 3 / c ** 2
print(f"   check: 2 Pb Mdot/M = {2*Pb*mdot/(M*MSUN):.2e} (paper 2.9(2)e-17)")

print("\n4. Black hole mergers: h = hidden energy / gravitational-wave energy, k = 1 + h")
frac = 3.0 / 62.0                                                     # GW150914, arXiv:1602.03837
print(f"   radiated/final mass = {frac:.3f}")
for lab, m, lo, hi in [("GWTC-3 combined (2112.06861)", -0.02, .06, .07),
                       ("GWTC-3 hierarchical", 0.03, .13, .14),
                       ("GW250114 alone (2509.08099)", 0.02, .06, .07),
                       ("GWTC-4.0 hierarchical (2603.19019)", 0.00, .06, .07)]:
    show("   " + lab, 1 + m / frac, lo / frac, hi / frac, "90%")
print("   GW250114 wave energy near the peak from amplitude (2601.13173): "
      f"{(1.06)**2:.2f} (-{1.06**2-0.95**2:.2f} / +{1.19**2-1.06**2:.2f}) of the predicted value, 90%")

print("\n5. Gravitational waves as a source of gravity: memory (2605.27500)")
show("   memory strength A", 0.26, 4.08, 4.09, "1 sigma. GWTC-3 (2404.11919): A < 23 at 95%")

print("\n6. Early universe, first order")
r = 7 / 8 * (4 / 11) ** (4 / 3)
show("   light vs matter, Planck N=2.99+-0.17", 1 + r * (2.99 - 3.046), r * .17, r * .17, "1 sigma, all else standard")
print(f"   (Narimani et al. 2014 fit this directly: k = 1.066+-0.039 with BAO, 1.105+-0.049 with highL)")
de = 1.75 / 3.5                                                        # Delta N per unit change in e+e- weight, inverted
lo, hi = -0.328 * de, 0.708 * de
print(f"   pairs before vs light after (Yeh et al. 2022, 2 sigma): {1+lo:.2f} < k_pairs/k_light < {1+hi:.2f} (rough)")

print("\n7. Double pulsar B: collapse of an O-Ne-Mg core (assumed), mass lost to neutrinos")
m = 1.248868
for R in (11., 12., 13.):
    b = G * m * MSUN / (R * 1e3 * c * c); be = 0.6 * b / (1 - 0.5 * b) * m
    print(f"   R = {R:.0f} km: expected {be:.3f} Msun; found {1.366-m:.3f} to {1.375-m:.3f}; k = {(1.366-m)/be:.2f} to {(1.375-m)/be:.2f}")

print("\n8. Heat as a source: share of weight per kelvin, copper, 3k/(m c^2)")
h = 3 * KB / (63.546 * AMU * 1e6)
print(f"   {h:.1e} per K; a source-mass test good to 2e-6 per K limits k only to about {2e-6/h:.0e}")

print("\n9. Closed box: pressure of the contents and stress of the walls cancel (von Laue)")
random.seed(1); L_ = (1.0, 2.0, 0.5); inside = 0.0; walls = 0.0; N = 20000
for _ in range(N):                                                    # one photon, energy 1, random direction
    z = 2 * random.random() - 1; f = 2 * math.pi * random.random(); q = math.sqrt(1 - z * z)
    for n_i, l_i in zip((q * math.cos(f), q * math.sin(f), z), L_):
        inside += n_i * n_i                                           # integral of T_ii over the photon
        force = 2 * abs(n_i) * abs(n_i) / (2 * l_i)                   # mean push on one wall: 2p per round trip
        walls -= force * l_i                                          # tension that holds the pair of walls
print(f"   photon gas: contents add {inside/N:.4f} E, walls add {walls/N:.4f} E, total {(inside+walls)/N:+.1e} E")
