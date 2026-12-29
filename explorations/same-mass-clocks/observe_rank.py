"""D259 track E. Ranks observables at fixed mass-energy: signal / one-sigma uncertainty. Sources are in OBSERVE.md."""
import cmath, math
from scipy.optimize import brentq
G, c, u = 6.67430e-11, 299792458., 931494.10          # u in keV
rows = []
add = lambda n, s, e, t: rows.append((s/e, n, s, e, t))
# --- A. ordinary gravity: measured quantities that depend on internal dynamics
add("Saturn mode W84.64: pattern speed in the rings (deg/day)", 1860.75, 0.03, "A frequency")
add("Saturn mode W84.64: fitted amplitude (paper's units, fit error only)", 1.389, 0.035, "A amplitude")
add("Earth k2, LAGEOS (0.3016/0.3006, half-spread doubled)", 0.3011, 0.001, "A response")
add("Moon k2, GRAIL", 0.02416, 0.00022, "A response")
add("Jupiter k22, Juno", 0.565, 0.006, "A response")
add("Jupiter k22 minus hydrostatic (model dependent)", 0.025, 0.006, "A dynamic part")
add("Beam at 42 Hz, near field (2.3% offset taken as error)", 6.67430, 0.147, "A motion")
add("Core resonance, gravimeter K1-O1 factor", 1.1546-1.1367, 0.0005*1.1546*math.sqrt(2), "A dynamic part")
add("Frame dragging, LARES/LAGEOS", 0.991, 0.03, "A spin")
add("Frame dragging, Gravity Probe B (mas/yr)", 37.2, 7.2, "A spin")
add("Clocks: whole tide, Shanghai-Wuhan", 0.95, 0.11, "A response")
# k2 share of the clock tide: measured |g*3.41/g0 + 1.42 e^{i20deg}| = A*4.77, g = 1+k-h, h fixed at 0.606
g0 = 1 + 0.299 - 0.606; f = lambda g: abs(3.41*g/g0 + 1.42*cmath.exp(1j*math.radians(20)))
sol = lambda A: brentq(lambda g: f(g) - A*4.77, -0.2, 3)
g, dg = sol(0.95), (sol(1.06) - sol(0.84))/2
k, kr = g - 1 + 0.606, f(1 - 0.606)/4.77
add("Clocks: induced part only, k2 (h2 held, our estimate)", k, dg, "A response")
print(f"clock-only k2 = {k:.2f} +- {dg:.2f}; if k2 were 0 the clock response would be {kr:.2f}, observed 0.95 +- 0.11")
# --- B. closest scalar-tensor rival, at the Cassini-allowed coupling
a2 = 2.3e-5/2
add("Pulsar triple J0337: Brans-Dicke at Cassini 1-sigma, s=0.15", 2*0.15*a2, 1.8e-6/2, "B rival")
# --- C. one energy form X gravitates with weight 1+kappa; signal for kappa = 1
nuc = lambda a, b: abs(a-b)/u
eAl, eCu, ePt = 2.6e-7, 7.7e-7, 3.3e-6                # Carlip, electron kinetic fraction
eFe = eCu*(26/29)**(7/3)*(63.546/55.845)              # Thomas-Fermi scaling from Cu
wep = math.hypot(2.3, 1.5)*1e-15
add("Active: nuclear binding, Moon Al/Fe", nuc(8331.553, 8790.356), 3.9e-14, "C source")
add("Active: electron orbital motion, Moon Al/Fe", eFe-eAl, 3.9e-14, "C source")
add("Active: nuclear binding, Kreuzer F/Br", nuc(7779.019, 8691.7), 5e-5, "C source")
add("Passive: nuclear binding, MICROSCOPE Ti/Pt", nuc(8723.012, 7926.553), wep, "C weight")
add("Passive: electron orbital motion, MICROSCOPE Ti/Pt (order)", ePt-7e-7, wep, "C weight")
lab = 1.16e-5                                         # best single G determination, fractional
for n, J in (("nuclear isomer 178m2Hf, pure", 2446./(178*u)*c**2), ("natural-spin isomer 180mTa, pure", 77./(180*u)*c**2),
             ("chemical, H2+O2", 1.3e7), ("heat, steel +100 K", 5e4), ("flywheel rim", 1e6),
             ("atomic excitation, 1 eV per 50 u", 1.602e-19/(50*1.6605e-27)), ("elastic strain", 1e4), ("light, 1 kJ in 10 kg", 100.)):
    add("Lab torsion balance: " + n, J/c**2, lab, "C source")
add("Lab clock at 0.2/0.4 m: the ENTIRE 10 kg", G*10/c**2*2.5, 7.6e-21, "C clock")
add("Lab clock: chemical energy in 10 kg", G*10/c**2*2.5*1.3e7/c**2, 7.6e-21, "C clock")
for r in sorted(rows, reverse=True): print(f"{r[0]:9.2g}  {r[4]:15s} {r[1]:66s} {r[2]:.3g} / {r[3]:.2g}")
# --- clock-rate size of the induced (k2) field at the body's surface
print("\nInduced field at the surface facing the tide raiser, k2 GM' R^2/(a^3 c^2)")
for n, k2, GMp, R, a in (("Earth by Moon", .301, 4.9028e12, 6.378e6, 3.844e8), ("Moon by Earth", .02416, 3.986e14, 1.7374e6, 3.844e8),
                         ("Jupiter by Io", .565, 5.9599e12, 7.1492e7, 4.218e8)):
    print(f"  {n:14s} {k2*GMp*R**2/a**3/c**2:.1e}")
