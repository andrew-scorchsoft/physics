"""Scales for a real 68-sun remnant, what discrete lines do to the count, and where the two papers part."""
import numpy as np
import check_ideas_widths as c

EV_KG, HBAR_EVS, C, MSUN_S, KB = 1.78266192e-36, 6.582119569e-16, 2.99792458e8, 4.925490947e-6, 8.617333e-5
a = c.SPIN; q = np.sqrt(1 - a*a)
for label, Msun in (("detector frame", 67.93), ("source frame, z = 0.09", 67.93/1.09)):
    ms = Msun*MSUN_S; T = HBAR_EVS/ms*q/(4*np.pi*(1 + q)); Om = HBAR_EVS/ms*a/(2*(1 + q))
    print(f"{label}: Hawking temperature {T:.2e} eV (no spin {HBAR_EVS/ms/(8*np.pi):.2e}), hbar Omega {Om:.2e} eV, 2 hbar Omega {2*Om:.2e} eV")
ms = 67.93/1.09*MSUN_S; T = HBAR_EVS/ms*q/(4*np.pi*(1 + q))
m21, m3n, m3i = 7.49e-5, 2.513e-3, 2.484e-3                              # NuFIT 6.0, arXiv:2410.05380 table 1
print(f"normal order: masses at least {np.sqrt(m21):.2e} and {np.sqrt(m3n):.2e} eV, {np.sqrt(m21)/T:.1e} and {np.sqrt(m3n)/T:.1e} times T")
print(f"inverted order: at least {np.sqrt(m3i - m21):.2e} and {np.sqrt(m3i):.2e} eV")

# the count if quanta leave only on the allowed lines w = m Omega + n alpha kappa/(8 pi)
Om = a/(2*(1 + q)); kap = c.kappa(a); T1 = kap/(2*np.pi)
for name, al in (("4 ln 2", 4*np.log(2)), ("8 ln 2", 8*np.log(2)), ("8 pi", 8*np.pi)):
    D = al*kap/(8*np.pi); parts = {}
    for f in ("neutrino", "photon", "graviton"):
        s = c.S_OF[f]; tot = 0
        for i in range(3):
            l = s + i
            for m in np.arange(-l, l + 1):
                n = np.arange(np.ceil(-m*Om/D - 1e-9), np.ceil(14*T1*(1 + l/4)/D) + 1); w = m*Om + n*D + 1e-6; w = w[w > 2e-4]
                if len(w): tot += D/np.pi*np.sum(c.greybody(a, s, l, m, w, 2500)/(np.exp((w - m*Om)/T1) + (1 if s == .5 else -1)))
        parts[f] = tot
    pg = parts["photon"] + parts["graviton"]
    for lab, g in (("gravitons only", parts["graviton"]), ("photons+gravitons", pg), ("and one light family", pg + parts["neutrino"])):
        print(f"{name}, {lab}, discrete lines: width/spacing {g/D:.4f}, return {np.exp(-2*np.pi*g/D):.3f}")

# 1909.01254 at zero spin, 4 ln 2: their black-body power against photons plus gravitons
al = 4*np.log(2); D = al/(32*np.pi); sb = 4*np.pi*27*np.pi**2/60/(8*np.pi)**4
P = N = 0
for f in ("photon", "graviton"):
    v, _ = c.emission(0.0, f, extra=1, steps=2500); N += v[0]; P += v[1]
print(f"zero spin: their power {sb:.3e}, computed {P:.3e}, ratio {sb/P:.2f}; mean energy/lowest line {P/N/D:.2f}; width/spacing theirs {sb/D/D:.4f} (formula {9*np.pi/20/al**2:.4f}), counted {N/D:.4f}")
F = 4.474
print(f"spin {a}: their width/spacing {9*np.pi/20/al**2*F:.3f}; with computed power {P/D/D*F:.3f}, return {np.exp(-2*np.pi*P/D/D*F):.3f}")
need = np.log(1/.077)/(2*np.pi)
print(f"4 ln 2 stays above the 7.7% limit while width/spacing is under {need:.3f}")

# natural width is not total width: microwave background photons swallowed per second
Tc = 2.7255*KB; n = 2*1.2020569/np.pi**2*(Tc/HBAR_EVS/C)**3
r = 27*np.pi*(67.93/1.09*1476.625)**2*n*C
print(f"microwave photons absorbed per second {r:.1e}; Hawking quanta per second {1.364e-3/ms:.1f}")
for ne in (1e-7, 1e-2): print(f"plasma frequency energy for {ne} electrons per cc: {HBAR_EVS*5.64e4*np.sqrt(ne):.1e} eV")
