"""W-BOUND, numbers. D263, Claude Code agent. Published values only; no raw data."""
import numpy as np
out = lambda *a: print(*a)

out("1. Tensor waves gapped between orbit size and wavelength (linear bigravity, strengths G1 massless, G2 massive)")
for q in (0.01, 0.1, 1.0):
    GN, drag = 1 + 4*q/3, 1 + q
    out(f"   G2/G1={q}: mu={drag/GN:.4f}, P={1/GN:.4f}, P/mu={1/drag:.4f}; both light: P={drag/GN:.4f}")

out("2. Scalar-tensor, two equally scalarised stars, Earth's alpha0=0 so mu=1 (Kramer+ eq C8, no dipole)")
for a in (0.03, 0.1, 0.3):
    out(f"   alpha={a}: total P/P_GR at the same orbit = {(1+a*a/6)/(1+a*a):.5f}; tensor and own mu_AB = {1/(1+a*a):.5f}")

out("3. Massive scalar: floor carried from orbit r1 (dragging) to r2 (binary), coupling a2=alpha^2")
f = lambda x: (1+x)*np.exp(-x)
bad = 0; rng = np.random.default_rng(0)
for _ in range(100000):
    a2 = 10**rng.uniform(-3, 1); m = 10**rng.uniform(-3, 3); r1 = 1.; r2 = 10**rng.uniform(-2, 2)
    mu1, P2 = 1/(1+a2*f(m*r1)), 1/(1+a2*f(m*r2))
    if r2 >= r1 and P2 < mu1*(1-1e-12): bad += 1
out(f"   violations with binary wider than satellite orbit: {bad}")
out(f"   opposite order, alpha^2=0.1, m r1=5, m r2=0.05: mu={1/(1+.1*f(5)):.4f}, P={1/(1+.1*f(.05)):.4f}")

out("4. Dragging")
s = np.hypot(.001, .002)
out(f"   LARES 2 mu = 1.001 +- {s:.4f}; 95% floor {1.001-1.645*s:.4f} (one-sided)")
out(f"   GP-B mu = {37.2/39.2:.3f} +- {7.2/39.2:.3f}")
out(f"   PPN route: |mu-1| <= {2.3e-5/2+1e-4/8:.1e} (Cassini gamma, lunar alpha1 1e-4)")
out(f"   DHOST gamma0 = mu-1: {.001-2*s:+.4f} to {.001+2*s:+.4f} (2 sigma)")

out("5. Pulsars")
def mc53(a, b): return a*b/(a+b)**(1/3)
g = mc53(1.338185, 1.248868)
c, d, u = mc53(1.3379, 1.2487), mc53(1.3379+.0029, 1.2487+.0014), mc53(1.3379-.0029, 1.2487-.0014)
P = .999963*g/c; dP = (d-u)/2/c
out(f"   double pulsar, masses from R and s only: P/P_GR = {P:.4f} +- {dP:.4f}")
for n, p, e in (("double pulsar (GR masses)", .999963, 6.3e-5), ("double pulsar (R,s)", P, dP),
                ("Hulse-Taylor", .9983, .0016), ("J1738+0333", 25.9/27.7, np.hypot(3.2/27.7, 25.9*1.7/27.7**2))):
    t = np.hypot(e, s); out(f"   {n}: P={p:.5f}+-{e:.5f}; P-mu(LARES 2)={p-1.001:+.4f}+-{t:.4f} ({(p-1.001)/t:+.1f} s)")
out(f"   P-1 with PPN mu: {-3.7e-5:.1e} +- {np.hypot(6.3e-5, 2.4e-5):.1e}")
w = 2*(.999963-1.001+2*np.hypot(6.3e-5, s)); out(f"   vector budget sum w/c^2 < {w:.4f} (LARES 2, 2 sigma), < {2*(-3.7e-5+2*6.7e-5):.1e} (PPN)")

out("6. Siren GW170817: d_GW = 43.8 (+2.9 -6.9) Mpc")
for n, H in (("Planck", 67.74), ("SHoES", 73.24)):
    D = 3017/H; dD = D*166/3017
    out(f"   {n}: d={D:.1f}+-{dD:.1f} Mpc, ratio {43.8/D:.2f} (+{np.hypot(2.9/43.8,dD/D)*43.8/D:.2f} -{np.hypot(6.9/43.8,dD/D)*43.8/D:.2f})")
