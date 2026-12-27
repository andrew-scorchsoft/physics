"""Every number in the README that comes from measured limits. SI units. Sources are listed in README.md."""
import numpy as np
G, HB, KB, SB, MSUN, U = 6.67430e-11, 1.054572e-34, 1.380649e-23, 5.670374e-8, 1.98841e30, 1.66054e-27


def star(T, R, M):
    """Heat given off per kilogram, if all of it leaked out as thermal light."""
    return 4 * np.pi * R ** 2 * SB * T ** 4 / M


def shortest(P, c=1.0):
    return (c * G * HB / P) ** (1 / 3)


LIMITS = [  # name, W/kg allowed for unknown heat
    ("cold copper, as quoted (10 pW/kg)", 1e-11),
    ("cold copper, ten times looser", 1e-10),
    ("Earth, heat not accounted for", 3e-12),
    ("Neptune, everything it gives off", 1.99e-11),
    ("neutron star J2144-3933, under 42,000 K, 13 km, 1.4 suns", star(4.2e4, 1.3e4, 1.4 * MSUN)),
    ("white dwarf by J2222-0137, under 3,000 K, 0.0073 solar radii, 1.05 suns",
     star(3000., 0.0073 * 6.957e8, 1.05 * MSUN)),
    # CUORE's coldest stage lifts 4 microwatts at 10 mK; 1,520 kg sits below 10 mK (1805.06209). Crude: no background removed
    ("CUORE, all the cooling power over the 1,520 kg below 10 mK", 4e-6 / 1520),
]
A0 = 50e-6


def main():
    print(f"G hbar = {G*HB:.3e} W m^3/kg")
    print("\n1. Shortest a allowed, in picometres, for heat of c G hbar/a^3 per kg: c = 1, 2 (proved), 4.4 (best cut)")
    for n, P in LIMITS:
        print(f"   {n:92s} {P:.1e} W/kg  " + "  ".join(f"{shortest(P, c)*1e12:5.1f}" for c in (1, 2, 4.4)))

    print("\n2. The other way: heat owed if a = 50 micrometres")
    f = G * HB / A0 ** 3
    print(f"   G hbar/a^3 = {f:.1e} W/kg; times 2: {2*f:.1e}; times 4.4: {4.4*f:.1e}")
    for n, P in LIMITS:
        print(f"   {n:92s} short by 10^{np.log10(P/(4.4*f)):.1f} (10^{np.log10(P/(2*f)):.1f} on the proved floor)")
    print(f"   heat limit needed is met only up to a = {shortest(1e-11)*1e12:.0f} pm; 50 um is 10^{np.log10(A0/shortest(1e-11)):.1f} longer")

    print("\n3. Copper atoms as points, 2.556 angstroms apart: the floor doesn't grow if regions are made smaller")
    for c in (2, 4.6, 7.1):
        print(f"   c = {c}: {c*G*HB/2.556e-10**3:.1e} W/kg, below today's 1e-11 by 10^{np.log10(1e-11/(c*G*HB/2.556e-10**3)):.1f}")
    for a in (1e-12, 4.6e-12):
        print(f"   c G hbar/a^3 with c = 2 at a = {a:.1e}: {2*G*HB/a**3:.1e} W/kg, {2*G*HB/a**3/(7.1*G*HB/2.556e-10**3):.0e} times more")

    print("\n4. Slow messages: a fraction 3 (rate/w_D)^2 of copper's heat is left (single-stage smoothing)")
    wD = KB * 343 / HB
    print(f"   copper Debye rate {wD:.1e} per second")
    for lag in (1e-11, 1e-10, 1e-9, 1e-6):
        print(f"   lag {lag:.0e} s: {3/(lag*wD)**2:.1e}")

    print("\n5. Force noise. Thermal push 4 k T g M against hbar times Newton's gradient: compare T g with hbar (K/M)/(4k)")
    rho = 2.2e4
    kg = 4 * np.pi / 3 * G * rho    # largest pull gradient per mass near a dense body, about
    need = HB * kg * 2 / (4 * KB)   # two-sided hbar K written one-sided
    print(f"   dense metal: T times damping rate must be below {need:.1e} K/s")
    rows = [("levitated silica, 2 pi x 69 nHz at 300 K", 300 * 2 * np.pi * 69e-9),
            ("LISA Pathfinder, noise read as heat (1.7 fm/s^2 for a pair, 1.93 kg)", (1.7e-15) ** 2 / 2 * 1.928 / (4 * KB))]
    for n, tg in rows:
        print(f"   {n:72s} {tg:.1e} K/s, too loud by 10^{np.log10(tg/need):.1f} in power")
    m, d = 1.928, 0.376
    K = 2 * G * m * m / d ** 3
    S1 = 2 * HB * K / m ** 2       # one-sided, per mass, if shared equally
    print(f"   Pathfinder, only its two cubes held not to entangle: {np.sqrt(2*S1):.1e} m/s^2/rtHz for the pair,"
          f" short by 10^{np.log10(1.7e-15/np.sqrt(2*S1)):.1f} in amplitude (and nothing at all if both cubes may shake together)")

    print("\n6. Does size help? pull noise hbar K and thermal noise 4kTgM both grow in step with mass")
    for M in (1e-3, 1., 1e3, 1e6):
        print(f"   {M:8.0e} kg: needed push noise / mass = {2*HB*kg:.1e} (same for all)")
    print("   Dense stars: hbar x gradient per mass is larger by the density,"
          f" 10^{np.log10(4e17/rho):.0f} for a neutron star, but heat per kg at fixed a has no density in it")


if __name__ == "__main__":
    main()
