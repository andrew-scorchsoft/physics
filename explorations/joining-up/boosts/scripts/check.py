"""Checks for PROOF.md. One core, about 30 seconds. Needs NumPy and SciPy.  python scripts/check.py
Units hbar = c = 1 unless stated."""
import numpy as np
from scipy import integrate
rng = np.random.default_rng(7)
ok = lambda name, c: print(("PASS " if c else "FAIL ") + name)

# ---------- 1. R_2(s) for light: sum over the five unit spin-2 tensors of |<two photons|T|0>|^2 ----------
# (a) free photon states with explicit polarisations, stress tensor built from E and B.
def T_amp(n, w, e1, e2):
    """<k1 e1, k2 e2| T_ij |0> for back-to-back photons of energy w; traceless part."""
    E1, E2 = 1j*w*(-1)*e1, 1j*w*(-1)*e2                 # E = -dA/dt on exp(+iwt); overall phases drop out
    B1, B2 = -1j*np.cross(w*n, e1), -1j*np.cross(-w*n, e2)
    T = -(np.outer(E1, E2) + np.outer(E2, E1) + np.outer(B1, B2) + np.outer(B2, B1))
    dens = E1 @ E2 + B1 @ B2                             # delta_ij * (E.E + B.B)/2 with two contractions
    return T + np.eye(3)*dens, dens                      # T_ij, T_00
w = 0.5; s = 4*w*w; tot = []
for _ in range(2000):
    n = rng.normal(size=3); n /= np.linalg.norm(n)
    a = np.cross(n, [0.3, 0.5, 0.81]); a /= np.linalg.norm(a); b = np.cross(n, a)
    x = 0
    for e1 in (a, b):
        for e2 in (a, b):
            T, T00 = T_amp(n, w, e1, e2); x += (abs(T)**2).sum() - abs(np.trace(T))**2/3
            assert abs(np.trace(T)) < 1e-12 and abs(T00) < 1e-12   # traceless and conserved
    tot.append(x)
R2_a = 0.5*np.mean(tot)/(8*np.pi)                         # identical photons; two-body phase space 1/8pi
print("R_2/s^2 for light (states):", R2_a, " in units of 1/(8 pi):", R2_a*8*np.pi/s**2)
# (b) a second route: moving pairs, seen through the
#     energy density T_00, by summing over moving photon pairs.
P0, K = 1.0, 0.6
q = rng.uniform((P0-K)/2, (P0+K)/2, 400000)               # two-body phase space is flat in one photon's energy
c12 = (K*K - q*q - (P0-q)**2)/(2*q*(P0-q))                # cosine of the angle between the photons
# polarisation sum of |E1.E2 + B1.B2|^2 from explicit vectors
def polsum(w1, w2, c):
    n1 = np.array([0, 0, 1.]); n2 = np.array([np.sqrt(1-c*c), 0, c]); y = np.array([0, 1., 0])
    out = 0
    for e1 in (np.array([1., 0, 0]), y):
        for e2 in (np.cross(y, n2), y):
            E = -w1*w2*(e1@e2); B = -w1*w2*(np.cross(n1, e1)@np.cross(n2, e2)); out += abs(E+B)**2
    return out
i = rng.integers(0, len(q), 20000)
r00 = 0.5*np.mean([polsum(q[j], P0-q[j], c12[j]) for j in i])/(8*np.pi)
s2 = P0*P0-K*K
# T_00 = k_i k_j T_ij/w^2, so rho_00 = (R_2/5) * (2/3) k^4/s^2 for a pure spin-2 source
print("rho_00 direct:", r00, " from R_2:", R2_a*s2**2/5*(2/3)*K**4/s2**2, " (MC error about 1%)")
ok("two routes to light's spin-2 strength agree", abs(r00/(R2_a*2/15*K**4)-1) < 0.03)
cW = 8*np.pi*R2_a
print("Floor for light: W >= c_W G s with c_W =", cW)

# ---------- 2. |Tr F1 X F2 X^T| <= Tr N1 X N2 X^T whenever v.N.v >= |v.F.v| ----------
def noisy(F):
    n = len(F); A = rng.normal(size=(n, n)); M = A@A.T*np.exp(rng.normal()*2)
    return M + F@np.linalg.inv(M)@F/4                      # M + least D allowed by 4MD >= F^2
worst = 0
for _ in range(20000):
    F1, F2 = [(lambda A: A+A.T)(rng.normal(size=(5, 5))) for _ in range(2)]
    X = rng.normal(size=(5, 5))+1j*rng.normal(size=(5, 5)); N1, N2 = noisy(F1), noisy(F2)
    worst = max(worst, abs(np.trace(F1@X@F2.T@X.conj().T))/np.trace(N1@X@N2.T@X.conj().T).real)
print("largest ratio in 20,000 tries:", worst); ok("noise lemma", worst <= 1+1e-9)

# ---------- 3. Second order: pairs from two spacelike kicks. Trace gravity, massive scalar ----------
# conformal coupling: L_int = -(m^2/2) chi^2 (2 phi + phi^2); |M| = |4m^4(1/d1+1/d2) - 2m^2|
def Mamp(p1, p2, q1, q2, m):
    d = lambda a, b: m*m + ((a[1:]-b[1:])**2).sum() - (a[0]-b[0])**2
    return 4*m**4*(1/d(q1, p1)+1/d(q1, p2)) - 2*m*m
def phase(p1, p2, w, m, ng=48):
    """integral of |M|^2 over two-body phase space, half for identical particles"""
    qk = np.sqrt(w*w-m*m); x, wx = np.polynomial.legendre.leggauss(ng); t = 0
    for c, wc in zip(x, wx):
        q1 = np.array([w, qk*np.sqrt(1-c*c), 0, qk*c]); q2 = np.array([w, -q1[1], 0, -q1[3]])
        t += wc/2*Mamp(p1, p2, q1, q2, m)**2
    return 0.5*t*(qk/w)/(8*np.pi)
def w2_direct(w, m, a0, a1, n=24):
    """(1/2)(2pi)^-8 int d^4p1 N(p1)N(p2)|M|^2, N = 1/Q^2 for a0<Q^2<a1 (units 4 pi G = 1)"""
    x, wx = np.polynomial.legendre.leggauss(n); la = np.log(a0)+(x+1)/2*np.log(a1/a0); jac = np.log(a1/a0)/2
    t = 0
    for i in range(n):
        for j in range(n):
            a, b = np.exp(la[i]), np.exp(la[j]); d = (b-a)/(4*w); k = np.sqrt(a+(w+d)**2)
            if k <= abs(d): continue
            p1 = np.array([w+d, 0, 0, k]); p2 = np.array([w-d, 0, 0, -k])
            t += wx[i]*wx[j]*jac**2*4*np.pi*k*k/(8*w*k)*phase(p1, p2, w, m)
    return 0.5*t/(2*np.pi)**4        # leaves d^4P/(2pi)^4 outside
def w2_log(w, m, a0, a1):
    L = np.log(a1/a0); p = np.array([w, 0, 0, w])
    return 0.5*np.pi/2*L*L*phase(p, np.array([w, 0, 0, -w]), w, m)/(2*np.pi)**4
for ww in (1.1, 1.5, 3.0):
    A, B = w2_direct(ww, 1., 1e-12, 1e-6), w2_log(ww, 1., 1e-12, 1e-6)
    print(f"w={ww}: direct {A:.5e}  log formula {B:.5e}"); ok("second-order rate is positive, two ways", A > 0 and abs(A/B-1) < 1e-3)

# ---------- 4. Toy check that kicks below threshold excite at second order ----------
# oscillator H = p^2/2 + x^2/2 + g xi(t) x^2/2, xi classical noise with no power above 1.4 (first-order line: 2)
def osc(g, T, N=400, nm=600):
    dt = 0.02; nt = int(T/dt); t = np.arange(nt)*dt
    om = rng.uniform(0.6, 1.4, (N, nm)); ph = rng.uniform(0, 2*np.pi, (N, nm)); S = 1.0   # flat spectrum on both sides
    amp = np.sqrt(2*S*0.8/np.pi/nm)          # <xi xi> = int dw/(2pi) S over 0.6<|w|<1.4
    u = np.ones(N, complex)/np.sqrt(2); v = -1j*u           # mode function starting in the vacuum
    c = np.exp(1j*ph); step = np.exp(1j*om*dt)
    for _ in range(nt):
        xi = amp*c.real.sum(1); c *= step
        v = v - dt*(1+g*xi)*u; u = u + dt*v
    beta2 = np.abs(u*np.sqrt(.5) - 1j*v*np.sqrt(.5))**2     # quanta made
    beta2 = np.minimum(beta2, np.abs(u*np.sqrt(.5) + 1j*v*np.sqrt(.5))**2)
    return np.mean(beta2), np.std(beta2)/np.sqrt(N)
theory = integrate.quad(lambda v: 1/(v*(2-v))**2, 0.6, 1.4)[0]/(4*np.pi)      # PROOF.md, section 3
g = 0.10; (r1, e1), (r2, e2) = osc(g, 300.), osc(g, 900.)
r, e = (r2-r1)/600/g**4, np.hypot(e1, e2)/600/g**4      # the difference removes switch-on effects
print(f"toy oscillator: quanta per unit time / g^4 = {r:.4f} +- {e:.4f}, formula {theory:.4f}")
ok("toy oscillator is excited at the predicted second-order rate", abs(r-theory) < 3*e and e < 0.2*theory)

# ---------- 5. How far up can classical gravity's average response stay relativistic? ----------
G = 1/(1.22089e28)**2; hbarc_cm = 1.97327e-5; mu = hbarc_cm/52e-4      # eV units; 52 micrometres
age = 13.8e9*3.156e7/6.58212e-16
def glow(L): return G/(2*np.pi)**4 * integrate.quad(lambda t: t/2, 0, mu**2)[0] * 4*np.pi/3*L**3
# same thing with the exact region |P| < L, 0 < s < mu^2, by a direct integral over energy and momentum
def glow_direct(L):
    f = lambda t: t*np.sqrt(1)*integrate.quad(lambda k: 4*np.pi*k*k*0.5, 0, L)[0]
    return G/(2*np.pi)**4*integrate.quad(f, 0, mu**2)[0]
budget = 1e-17*6.2415e18/1e6*hbarc_cm**3        # J/m^3 -> eV^4: X-rays and gamma rays, generous ceiling
Lmax = (budget/(glow(1.)*age))**(1/3)
print(f"mu = {mu*1e3:.2f} meV; glow so far at Lambda = 1 MeV: {glow(1e6)*age/hbarc_cm**3:.2e} eV/cm^3; "
      f"ceiling {budget/hbarc_cm**3:.1e} eV/cm^3")
print(f"Lambda_max = {Lmax/1e6:.2f} MeV, boost Lambda/mu = {Lmax/mu:.1e}")
ok("two integrals agree", abs(glow(1e6)/glow_direct(1e6)-1) < 1e-6)
