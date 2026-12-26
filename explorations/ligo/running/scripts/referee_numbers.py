"""Referee's own numbers for the README table, by separate quadrature. Bracket limited to the band given."""
import numpy as np, mpmath as mp
from scipy import integrate, special, constants as sc
from referee_part1 import K, RH, H0, G, c, hbar, pi
from referee_hydrogen import radial2, a0, Eh, me

QMAX, tH, eV = 3.58, 1 / H0, sc.e
B, mN = RH**3 / (6 * pi**2), 1.67377e-27


def hyd(Z, lo, hi, n=40):
    w = np.geomspace(lo, hi, n) * eV / hbar
    E = w * hbar / (Eh * Z * Z) - .5
    R2 = np.array([radial2(e) for e in E])
    return w, (2 / 3) * (me * (a0 / Z)**2)**2 * R2 * hbar / (Eh * Z * Z)


def deut(lo, hi, n=60):
    mu, Eb = mN / 2, 2.2246e6 * eV
    kap = np.sqrt(2 * mu * Eb) / hbar
    w = np.geomspace(lo, hi, n) * eV / hbar
    p = np.sqrt(2 * mu * (hbar * w - Eb)) / hbar
    r = np.linspace(0, 45 / kap, 40001)
    I = np.array([integrate.simpson(np.sqrt(2 * kap) * np.exp(-kap * r) * r**3 * special.spherical_jn(2, q * r), x=r) for q in p])
    # free d wave r j2(pr) sqrt(2/pi) p, per unit p
    return w, mu**2 * (2 / 3) * (2 / pi) * p**2 * I**2 * mu / (hbar * p)


def Lsum(U):                                        # integral of |sin y / y| from -U to U
    return 4 / pi * (np.log(U) + 0.5772 + np.log(2) - 0.0) if U > 50 else 2 * integrate.quad(lambda y: abs(np.sin(y) / y), 0, U, limit=500)[0]


def products(w, g, t=tH, z0=.5):
    """(level N within 50%, any N) lower limits on q x (Up + A/2); and A/2."""
    u, I = w / c, lambda f: integrate.simpson(f * w, x=np.log(w))
    level = B * K / (10 * pi**2) * (2 * .5) * I(u**4.5 * np.sqrt(g / c))**2
    J = I(u**4 * np.sqrt(g))
    core = lambda z: z**2                            # k^2 >= z0^2 u^2 for k in [z0 u, (2-z0) u]
    line = np.sqrt(2 / (pi * t)) / c * Lsum((1 - z0) * w[0] * t / 2)
    anyN = B * t / tH * K / (10 * pi**2) * (core(z0) * J * line)**2
    better = B * t / tH * K / (10 * pi**2) * (J * line)**2
    return level, anyN, better, G / (5 * hbar) * I(u**5 * g)


rows = (("hydrogen 14-100 eV", hyd(1, 14, 100), 1e-16), ("hydrogen 14-1000 eV", hyd(1, 14, 1000), 1e-16),
        ("xenon K 41-60 keV", hyd(54, 41e3, 60e3), 3.45e-32), ("deuteron 2.3-10 MeV", deut(2.3e6, 1e7), 3.9e-36),
        ("deuteron 2.3-5 MeV", deut(2.3e6, 5e6), 3.9e-36))
if __name__ == "__main__":
    for name, (w, g), lim in rows:
        lv, an, be, A = products(w, g)
        f = lambda x: np.log10(x / QMAX / (lim + A))
        print(f"{name:21s} A/2 {A:.1e}/s; excess: level 10^{f(lv):.1f}, any N 10^{f(an):.1f} (their k^2 cut), 10^{f(be):.1f} (k^2 near u^2)")
        print(f"{'':21s} so with q <= {QMAX}, Up >= {lv/QMAX:.1e}/s (level), {an/QMAX:.1e}/s (any N)")
    print("\nDamped waves, rate gamma in place of 1/t: any-N product relative to undamped (xenon frequency)")
    w0 = 7e19
    for gw in (1e-30, 1e-10, 1e-3, .1):
        x = np.geomspace(1e-9 * gw, 1, 200001)
        # line gamma/pi/(x^2+gamma^2), lifetime 1/(2 gamma)
        s = 2 * integrate.trapezoid(np.sqrt(gw / pi / (x**2 + gw**2)) * x, np.log(x))
        ref = 2 / pi * (4 / pi * np.log(w0 * tH))**2 / 1
        print(f"  gamma/w = {gw:.0e}: {s**2 / (2*gw) / ref:.2e}")
    print("\nMolecular hydrogen, J = 0 to 2")
    r0, mp_ = 0.7414e-10, 1.67262e-27
    w = 510 * sc.k / hbar; u = w / c; Q2 = 2 / 3 * (mp_ / 2 * r0**2)**2
    for heat in (1e-34, 1e-35):
        Up = heat / (hbar * w)
        X = lambda l, p: B * K / (10 * pi**2) * u**10 * Q2 * integrate.quad(lambda z: z**2 * np.exp(-p * (z * u * l)**2), .5, 1.5)[0] / Up / QMAX
        print(f"  heat {heat:.0e} W: allowed rate {Up:.1e}/s, 1/u = {1/u:.2e} m, no blur 10^{np.log10(X(0, 1)):.2f}")
        for p, lab in ((1, "energy of the field itself, loss ~ exp(-k^2 l^2)"), (2, "only the noise that blurred matter feels, exp(-2 k^2 l^2)")):
            from scipy.optimize import brentq
            l = brentq(lambda l: np.log(X(l, p)), 1e-7, 1e-4)
            l1 = np.sqrt(np.log(B*K/(10*pi**2)*u**10*Q2/Up/QMAX)/p)/u
            print(f"    {lab}: l > {l*1e6:.1f} um over the band, {l1*1e6:.1f} um if all at k = u")
