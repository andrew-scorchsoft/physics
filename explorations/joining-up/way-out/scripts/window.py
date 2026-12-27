"""Does the flat law F = F_Einstein g1(p^2) g2(w) keep known physics, and what does it do to matter?  1/kap = 10 um unless said."""
import numpy as np
from law import step, g2
from glow_limit import limit, excess, flux, budget
hb, c, G, eV = 1.054571817e-34, 299792458., 6.6743e-11, 1.602176634e-19; hbc = hb*c/eV; GeV2 = 1/(1.220890e28)**2
L0, E0 = 10e-6, 2.76e4; kap = hbc/L0
print("1. NEWTON.  Share of the potential missing at separation r (g2 = 1 at rest), against a Yukawa term of strength 1 and range 38.6 um (Lee et al. 2020)")
u = np.linspace(1e-9, 4000, 4000001); gu = step(1/(1+u), 6, 3).real
for L in (10e-6, 15e-6):
    out = []
    for r in (52e-6, 100e-6, 200e-6, 1e-3, 3e-3):
        x = r/L; f = np.trapezoid(np.sin(u*x)/u*gu, u)*2/np.pi if x < 150 else np.nan
        out.append(f"{r*1e6:.0f} um: {1-f:+.1e} ({np.exp(-r/38.6e-6):.1e})")
    print(f"   1/kap = {L*1e6:.0f} um   "+"  ".join(out))
print("   long-range tail, share = C (1/(kap r))^3 with C =", round(-(1-np.trapezoid(np.sin(u*50)/u*gu, u)*2/np.pi)*50**3, 1))
print("2. MOVING LAB / STARS / WAVES.  g2 - 1 = 10 (w tau)^2 at 1/tau = %.2g eV" % E0)
v = 370e3/c
for n, w in (("lab at 52 um, w = v/r", hbc/52e-6*v), ("neutron star, w = v/R", hbc/12e3*v), ("light past the Sun, w = v/R", hbc/7e8*v), ("gravitational wave, 1 kHz", 6.582e-16*2*np.pi*1e3)):
    print(f"   {n:30s} w = {w:.1e} eV: change {10*(w/E0)**2:.1e};  1% change if 1/tau = {w*10**1.5:.1e} eV")
print("   The massless pole stays at p^2 = 0 in every case, so waves travel at exactly the speed of light.")
print("3. HEATING of slow matter, N = 4 pi G g1/k^2:  power per particle = hbar G m kap^3 c3/pi")
x = np.geomspace(1e-6, 1e7, 400001); c3 = np.trapezoid(x*x*step(1/(1+x), 6, 3).real, x); mn = 1.675e-27
pw = lambda L: hb*G*mn*c3/L**3/np.pi
print(f"   c3 = {c3:.2f}.  DP form hbar G m/(8 sqrt(pi) r^3) (Tilloy and Stace, eq 11) matches at r = {(np.pi/(8*np.pi**.5*c3))**(1/3):.2f}/kap")
for L in (10e-6, 2.5e-10, 1e-13): print(f"   1/kap = {L:.1e} m: {pw(L):.1e} W per nucleon, {pw(L)*1e57:.1e} W per neutron star (coldest seen radiates about 1e26 W)")
print("   1/kap at which a neutron star would shine at 1e26 W: %.1e m" % (pw(1.)*1e57/1e26)**(1/3))
print("4. FAST PARTICLES.  Kicks at spacelike p from the least frame-bound noise, N = |g| (8 pi G/p^2) sum|T_ab|^2")
print("   rate = (4/pi) G E^2 ln(kap^2 E^2/m^2 w^2) int |g2| dw")
Iw = np.trapezoid(abs(g2(np.geomspace(1e-9, 1e4, 200001), 1.)), np.geomspace(1e-9, 1e4, 200001)); w = np.geomspace(1e-9, 1e4, 200001)
Iw2 = np.trapezoid(w*w*abs(g2(w, 1.))*(w < 50), w)
for n, E, m, t in (("proton 1e20 eV, 100 Mpc", 1e20, 9.4e8, 1.03e16), ("proton 1e20 eV, checked with 1/tau = 1 eV", 1e20, 9.4e8, 1.03e16), ("LHC proton, one day", 7e12, 9.4e8, 8.6e4), ("photon 1e13 eV, 1 Gpc", 1e13, 1e-3, 1.03e17)):
    e0 = 1. if "1 eV" in n else E0; Lg = np.log((kap*E/(m*e0))**2) if (kap*E/(m*e0)) > 2.7 else 2.; rate = 4/np.pi*GeV2*E*E*Lg*e0*2/6.582e-16
    dE = np.sqrt(rate*t*Iw2*e0**2/Iw*Iw)                       # random walk
    print(f"   {n:42s}: {rate*Iw:.1e} kicks/s, energy spread {np.sqrt(rate*Iw*t*Iw2/Iw)*e0:.1e} eV ({np.sqrt(rate*Iw*t*Iw2/Iw)*e0/E:.0e} of E), turn {np.sqrt(rate*Iw*t)*kap/E:.0e} rad")
print("5. ANY FILTER THAT ONLY DELAYS (kernel h >= 0, mean delay T).  For w < 1/(4T): Re g2 >= 3/4, |Im g2| <= 1/4, so |g2| + Im g2 >= 0.54.")
import glow_limit as gl
old = gl.budget; gl.budget = lambda E: 2*old(E)                # weight 1/2
rho = 5e17
for L in (40e-6, 10e-6, 1e-6):
    K = limit(hbc/L, (6, 3, 4, 2), True); T = 6.582e-16/(4*K); a = 4*np.pi*G/3*rho*T*3.7e5
    print(f"   sharp softening at {L*1e6:3.0f} um: pairs up to {K:.1e} eV allowed, so T >= {T:.1e} s; neutron star at 370 km/s: a >= {a:.1e} m/s^2, stops in {3.7e5/a/3.156e7:.1e} yr")
gl.budget = old
print("6. PULSAR DATA.  J1713+0747 (1802.09206): alpha3 < 4e-20, a = (alpha3/3)s_p 2 pi nu v (their eqs 16, 19); de/dt = 3 a/(2 V_O)")
P, sp, Mt, Pb = 4.57e-3, .16, 1.62*1.989e30, 67.825*86400
aa = 4e-20/3*sp*2*np.pi/P*3.7e5; VO = (G*Mt*2*np.pi/Pb)**(1/3); ab = 2/3*VO*2.5e-17
Td = aa/(4*np.pi*G/3*rho*3.7e5)
print(f"   from alpha3: a < {aa:.1e} m/s^2 at 370 km/s;  from |de/dt| < 2.5e-17 /s: a < {ab:.1e} m/s^2")
print(f"   so T < {Td:.1e} s, hbar/T > {6.582e-16/Td:.1e} eV")
Pb, pd, acc = 8834.535, 1.25e-12, 1.3e-4            # J0737-3039, 2112.06795: decay agrees with Einstein to 1.3e-4 (95%)
Gam = acc*pd/Pb/3; T2 = Gam/(4*np.pi*G/3*rho)
print(f"   Double pulsar: self-drag shrinks the orbit at dP/dt = -3 Gamma P.  Decay agrees to {acc}: Gamma < {Gam:.1e} /s, T < {T2:.1e} s, hbar/T > {6.582e-16/T2:.1e} eV")
print("7. LORENTZ VIOLATION FED INTO MATTER by one-graviton loops, of order G/tau^2: %.0e at 1/tau = %.2g eV" % (GeV2*E0**2, E0))
