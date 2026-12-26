"""Referee's own numbers for the heating claim. SI units throughout."""
import numpy as np
G, c, hbar, kB, u = 6.67430e-11, 2.99792458e8, 1.054571817e-34, 1.380649e-23, 1.66053907e-27
K = 8 * np.pi**2 * G**2 / c**3
B = 45 / (4 * np.pi)
MRb = 86.909 * u

def heat(diff, a):
    """Least heating, W/kg, for alpha - beta = diff. No dependence on the material."""
    return hbar**2 * K * diff * B / a**5

caps = {
    "LIGO, uniform prior, transverse positivity": 2 / 3 / 2.4e-67,
    "LIGO, uniform prior, all positive": 3 / 4 / 2.4e-67,
    "LIGO, log-uniform prior, transverse": 2 / 3 / 8.5e-68,
    "LIGO as in 2605.05375v2 (3.3e-67), transverse": 2 / 3 / 3.3e-67,
    # (alpha-beta) D_scalar >= 25/9, eq. (102); LISA Pathfinder D_scalar <= 1.0e-55
    "LISA Pathfinder alone (1.0e-55), transverse": 25 / 9 / 1.0e-55,
}
print("K = %.4e s^-1 (kg^2/m^3)^-1" % K)
print("\nLeast heating in W/kg, and ratio to 1e-10 W/kg, 4e-9 (CUORE), 7.9e-12 (Earth)")
for name, d in caps.items():
    for a in (3e-10, 1e-10, 5e-15):
        P = heat(d, a)
        print("  %-47s a=%.0e m  P=%.3g  gaps %.2g %.2g %.2g" % (name, a, P, P / 1e-10, P / 4e-9, P / 7.9e-12))
for name in list(caps)[0:1] + list(caps)[-1:]:
    d = caps[name]
    print("  smearing that just escapes 1e-10 W/kg, %s: a = %.2g m" % (name, (heat(d, 1e-10) / 1e-10)**0.2 * 1e-10))

d = caps["LIGO, uniform prior, transverse positivity"]
print("\nEveryday: 590 W/kg warms copper (385 J/kg/K) by %.1f K/s, water (4186) by %.2f K/s" % (heat(d, 3e-10) / 385, heat(d, 3e-10) / 4186))
print("Earth: 47 TW / 5.97e24 kg = %.2g W/kg; predicted %.2g W at 3 A" % (47e12 / 5.97e24, heat(d, 3e-10) * 5.97e24))
print("CUORE: 742 kg of crystal, 3 uW at 10 mK: %.1g W/kg; predicted %.0f kW" % (3e-6 / 742, heat(d, 3e-10) * 742 / 1e3))
print("Gloos et al: 1 pW/mol of copper = %.2g W/kg" % (1e-12 / 63.546e-3))

print("\nStrength that varies with distance: power p with alpha-beta ~ (length)^p that removes the gap")
for a in (3e-10, 1e-10):
    for nm, L in (("LIGO wavelength at 25 Hz", c / 25), ("wavelength/2pi", c / 25 / 2 / np.pi)):
        g = heat(d, a) / 1e-10
        print("  a=%.0e: gap %.2g over a ratio %.2g of lengths (%s): p = %.2f" % (a, g, L / a, nm, np.log(g) / np.log(L / a)))
g = heat(caps["LISA Pathfinder alone (1.0e-55), transverse"], 1e-10) / 1e-10
print("  from Pathfinder (5 cm) to 1 A: gap %.2g over %.2g: p = %.2f" % (g, .046 / 1e-10, np.log(g) / np.log(.046 / 1e-10)))

print("\nFriction. Per Rb atom at a = 3 A: P = %.3g W" % (heat(d, 3e-10) * MRb))
Pat = heat(d, 3e-10) * MRb
for T in (300, 0.01):
    print("  velocity damping rate that would balance it at T = %g K: %.3g per s" % (T, Pat / (3 * kB * T)))
w = 1e14
print("  size of gravity's own radiation drag, G M w^2/c^3 at w = 1e14: %.1g per s" % (G * MRb * w**2 / c**3))
print("  extra heating by the noise in the potential, beta = 0, point 3 A atom: about %.1g W/kg" % (0.75 * c**3 * 2.4e-67 * (10 / 7) / (4 * np.pi * 3e-10)))
TH = 4.35e17
for a in (3e-10, 1e-10):
    print("  damping of the waves that would lift LIGO's cap enough, a=%.0e: they'd last %.2g s" % (a, TH / (heat(d, a) / 1e-10)))
print("  waves from a merger 1e9 light years away travel for %.2g s" % (1e9 * 3.156e7))

print("\nReleased cloud (1407.6995), Rb-87, 2.8 s, limit 20+-30 pK/s, use 80 pK/s")
def Phi(q):                                  # form factor of the parabola (a^2-r^2)+
    return np.where(q < 1e-2, 1 - q**2 / 14, 15 * ((3 - q**2) * np.sin(q) - 3 * q * np.cos(q)) / np.maximum(q, 1e-9)**5)
q = np.linspace(1e-4, 400, 400001); dq = q[1] - q[0]
f0 = Phi(q)**2
I2 = np.sum(q**2 * f0) * dq; I4 = np.sum(q**4 * f0) * dq
print("  check: int k^2|m|^2 = %.4f (45/4pi = %.4f)" % (I4 / (2 * np.pi**2), B))
for a in (1e-10, 3e-10, 1e-9, 1e-8):
    dTdt = heat(d, a) * MRb * 2 / 3 / kB
    rate = 2 * K * d * MRb**2 / a**3 * I2 / (2 * np.pi**2)
    ball = 2 * K * d * MRb**2 * 3 / (4 * np.pi * a**3)
    vk = hbar / (MRb * a) * np.sqrt(I4 / I2)
    print("  a=%.0e: mean heating %.2g K/s, ratio %.2g;  kicks/s %.3g (least, uniform ball %.3g), rms kick %.3g m/s, kicks in 2.8 s %.3g" % (a, dTdt, dTdt / 80e-12, rate, ball, vk, ball * 2.8))
print("  so nearly every atom leaves a mm-sized cloud; the test is survival, not width")
MCs = 132.905 * u
for a in (1e-10, 3e-10):
    print("  Cs held apart, uniform ball a=%.0e: least loss rate %.3g per s, exponent in 60 s %.3g" % (a, 2 * K * d * MCs**2 * 3 / (4 * np.pi * a**3), 120 * K * d * MCs**2 * 3 / (4 * np.pi * a**3)))
print("\nLISA Pathfinder sanity check, spheres of R = 28.5 mm: D = 3.0e-30 / (0.2 c^3/(pi R)) = %.2g" % (3e-30 / (0.2 * c**3 / np.pi / 0.0285)))
print("Copper nuclei, zero-point spread 4.3 pm; as a smearing length s: P = %.2g W/kg" % (hbar**2 * K * d * 3 / 16 / np.pi**1.5 / 4.3e-12**5))

print("Same blur as the sodium cluster, a = 4 nm: P = %.2g W/kg, gap %.2g (CUORE %.2g)" % (heat(d, 4e-9), heat(d, 4e-9) / 1e-10, heat(d, 4e-9) / 4e-9))
print("A copper lump that warms by less than 1 K an hour gains under %.2g W/kg; gap at 3 A %.2g" % (385 / 3600, heat(d, 3e-10) / (385 / 3600)))
print("17 kg copper stage of Gloos et al: predicted %.2g kW at 3 A" % (17 * heat(d, 3e-10) / 1e3))
print("Electrons' share of the mass: Rb %.3f%%, Cu %.3f%%" % (100 * 37 * 5.4858e-4 / 86.909, 100 * 29 * 5.4858e-4 / 63.546))
for nm, lim in (("1e-10", 1e-10), ("1e-11", 1e-11)):
    print("Heat below %s W/kg needs scalar noise D >= %.2g (3 A), %.2g (1 A); Pathfinder allows 1.0e-55" % (nm, 25 / 9 / d * heat(d, 3e-10) / lim, 25 / 9 / d * heat(d, 1e-10) / lim))
print("Drag if the theory's waves build up for a day at w = 1e14 (times w T): %.1g per s, against 0.007 needed at 300 K" % (G * MRb * w**3 * 86400 / c**3))
