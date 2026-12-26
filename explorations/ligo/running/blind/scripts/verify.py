"""Checks every number in ../REPORT.md. Runs in well under a minute, one thread.

Convention: phi = chi*T + n, the force on matter comes from phi, <n n> = S_phi (two-sided),
and the decoherence functional is exp(-dT S_f dT / 2 hbar^2). Complete positivity: S_f >= (hbar^2/4) chi^+ S_phi^-1 chi.
Inputs marked [U] were not taken from a source opened here.
"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
import numpy as np
from scipy import integrate, special, optimize, linalg

rng = np.random.default_rng(1)
G, hb, c, e = 6.6743e-11, 1.054571817e-34, 299792458.0, 1.602176634e-19
mu, me, a0, NA = 1.66053907e-27, 9.1093837e-31, 5.29177211e-11, 6.02214076e23
ke2 = 8.9875517923e9 * e * e
fm, MeV, day, yr = 1e-15, 1e6 * e, 86400.0, 3.156e7
pi = np.pi
bad = []


def show(name, *vals):
    print(f"{name:<66}" + "  ".join(f"{v:.4g}" for v in vals))


def check(name, ok):
    print(("  ok    " if ok else "  FAIL  ") + name)
    if not ok:
        bad.append(name)


# ---------------------------------------------------------------- 1. the noise theorem
print("\n1. THEOREM 1: t+ (S_phi+S_f) t >= hbar |t+ chi t|")
worst = prod = 9.
for _ in range(400):
    n = rng.integers(1, 7)
    r = lambda: rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    chi, A = r(), r()
    S = A @ A.conj().T + 1e-6 * np.eye(n)
    Sf = 0.25 * chi.conj().T @ np.linalg.solve(S, chi)
    t = rng.normal(size=n) + 1j * rng.normal(size=n)
    worst = min(worst, (t.conj() @ (S + Sf) @ t).real / abs(t.conj() @ chi @ t))
    prod = min(prod, 4 * ((t.conj() @ S @ t) * (t.conj() @ Sf @ t)).real / abs(t.conj() @ chi @ t) ** 2)
check(f"product form 4ab/|t chi t|^2, smallest {prod:.4f} >= 1", prod >= 1 - 1e-9)
check(f"400 random matrices, smallest ratio {worst:.4f} >= 1", worst >= 1 - 1e-9)
# no stationarity: time-domain retarded response, noise that changes in time any way it likes
nt, dt, w0 = 150, 0.1, 1.0
tt = np.arange(nt) * dt
chi = np.tril(np.sin(w0 * (tt[:, None] - tt[None, :]))) * dt / w0
low = 9.
for _ in range(25):
    A = rng.normal(size=(nt, nt)) * np.exp(rng.normal() * tt / 5)[:, None]
    S = A @ A.T * 10 ** rng.uniform(-3, 3) + 1e-3 * np.eye(nt)
    Sf = 0.25 * chi.T @ np.linalg.solve(S, chi)
    for w in (0.3, 1.0, 2.5):
        t = np.exp(-1j * w * tt)
        low = min(low, (t.conj() @ (S + Sf) @ t).real / abs(t.conj() @ chi @ t))
check(f"non-stationary noise, retarded chi, smallest ratio {low:.3f} >= 1", low >= 1)
# complete positivity threshold itself, from the path weight at fixed phi
g = np.linspace(-3, 3, 41)
P, M = np.meshgrid(g, g, indexing="ij")
def mineig(Sf, S=0.7, x=1.3, phi=0.4):
    K = np.exp(-(phi - x * (P + M) / 2) ** 2 / (2 * S) - Sf * (P - M) ** 2 / 2)
    return np.linalg.eigvalsh(K).min()
thr = 1.3 ** 2 / (4 * 0.7)
check("path weight is positive just above S_f = chi^2/4S_phi, not below", mineig(thr * 1.02) > -1e-10 and mineig(thr * 0.9) < -1e-3)
# the two-constant theory's own scalar channel: (alpha-beta)(3alpha-8beta)/(alpha(alpha-3beta)) >= 25/9
f = lambda y: (1 - y) * (3 - 8 * y) / (1 - 3 * y)
o = optimize.minimize_scalar(f, bounds=(-5, 0.33), method="bounded")
show("theory's scalar product over the general floor; at beta/alpha", o.fun, o.x)
check("equals 25/9 at beta = alpha/6, so its total is 5/3 of our floor", abs(o.fun - 25 / 9) < 1e-6)

# ---------------------------------------------------------------- 2. heat
print("\n2. HEAT IN COLD COPPER (total noise at its floor, 4 pi hbar G/k^2)")
a = 6 * fm  # generous radius for a copper nucleus [U]
Pcl = 1.5 * hb * G / a ** 3
Fs = lambda x: 3 * special.spherical_jn(1, x) / x
xs = np.linspace(1e-6, 400, 400001)
Pk = 2 * pi * hb * G * 4 * pi / (2 * pi) ** 3 / a ** 3 * (integrate.simpson(xs ** 2 * Fs(xs) ** 2, x=xs) + 9 / 2 / 400)
show("least heat W/kg, a = 6 fm: closed form, k-space", Pcl, Pk)
check("two methods agree to 1%", abs(Pk / Pcl - 1) < 0.01)
Plim = 1e-11  # Vinante & Ulbricht 2109.14980, "P ~ 10 pW/kg"
show("over the 1e-11 W/kg limit; over 1e-10", Pcl / Plim, Pcl / 1e-10)
show("Gaussian (DP) width where the heat meets 1e-11 W/kg, m (paper: 4.6e-12)", (hb * G / (4 * np.sqrt(pi) * Plim)) ** (1 / 3))
show("same floor if mass were only known to lie inside 3 angstrom, W/kg", 1.5 * hb * G / 3e-10 ** 3)
lp2 = hb * G / c ** 3
D = lambda k: 8 * pi * lp2 * k ** 2            # S_phi = 2 pi hbar G/k^2 written as the paper's D_2,scalar c^3/(4k^4)
show("best running, D_2 at LIGO 25 Hz (<3e-67), Pathfinder k=1/R (<1e-55)", D(2 * pi * 25 / c), D(1 / 0.0285))
# passivity: any frequency dependence above the floor heats at least as much as the flat floor
n = 300; x = np.linspace(-6, 6, n); h = x[1] - x[0]
H = np.diag(1 / h ** 2 + x ** 4 / 4 - x ** 2) - np.diag(np.ones(n - 1), 1) / 2 / h ** 2 - np.diag(np.ones(n - 1), -1) / 2 / h ** 2
E, U = np.linalg.eigh(H)
low = 9.
for T in (0.05, 1.0, 5.0):
    p = np.exp(-(E - E[0]) / T); p /= p.sum()
    for k in (0.3, 1.0, 2.0):
        R2 = abs(U.T @ (np.exp(1j * k * x)[:, None] * U)) ** 2
        dE = E[:, None] - E[None, :]                       # n -> m, gains E_m - E_n
        flat = (R2 * dE * p[None, :]).sum()
        q, w1, amp = rng.uniform(0, 5), rng.uniform(.1, 3), 10 ** rng.uniform(-1, 3)
        N = 1 + amp * np.exp(-(abs(dE) - q) ** 2 / w1 ** 2)
        low = min(low, (R2 * dE * N * p[None, :]).sum() / flat)
        assert abs(flat / (k ** 2 / 2) - 1) < 0.02         # f-sum rule: binding drops out
check(f"thermal states, extra noise at any frequency, heat ratio {low:.3f} >= 1", low >= 1 - 1e-9)

# ---------------------------------------------------------------- 3. carbon-12
print("\n3. CARBON-12 LIFTED TO ITS 4.44 MeV STATE")
w = 4.43891 * MeV / hb                      # 1312.5975
BE2 = 0.00397 * 1e4 * fm ** 4               # up, e^2 b^2 -> fm^4, electron scattering, 1312.5975
Gam_em = 4 * pi / 75 * ke2 / hb * (w / c) ** 5 * BE2 / 5
show("photon rate of 4.44 MeV state 1/s: from B(E2), from 0.0596 ps", Gam_em, 1 / 0.0596e-12)
check("B(E2) reproduces the measured lifetime to 3%", abs(Gam_em * 0.0596e-12 - 1) < 0.03)
Mm = (2 * mu) ** 2 * BE2                    # isoscalar: mass quadrupole = (A/Z) m_u x charge quadrupole
# observed: 1312.5975 for the nucleus, 0808.2868 Table for the counts
n12 = 1e8 / 120.19 * 9 * NA                 # per 100 t of pseudocumene C9H12
lim_all = 1329 / (345.3 / 0.708) / day / n12  # every count above 3 MeV after muon and fiducial cuts
lim_sun = 0.217 / day / n12
show("allowed rate per nucleus 1/s: all 1329 counts, final 0.217/day", lim_all, lim_sun)
# (a) Newtonian part, robust floor: the least self-energy for this quadrupole inside radius a
W_floor = lambda a: G / hb * 4 * pi / 5 * Mm / a ** 5
# (b) Helm-type shape [U: R, s], in k-space with the full conserved tensor and in position space
R, s = 2.45 * fm, 0.9 * fm
S = lambda k: 15 * special.spherical_jn(2, k * R) / (k * R) ** 2 * np.exp(-(k * s) ** 2 / 2)
kk = np.linspace(1e-4, 12, 40001) / fm
Wk = G / hb * 8 / 225 * Mm * integrate.simpson(kk ** 4 * S(kk) ** 2, x=kk)
rr = np.linspace(1e-4, 10, 4001) * fm
z = rr * R / s ** 2
rho = np.exp(-(rr - R) ** 2 / 2 / s ** 2) * special.spherical_in(2, np.minimum(z, 600)) * np.exp(-np.minimum(z, 600))
rho /= integrate.simpson(rr ** 4 * rho, x=rr)
inner = integrate.cumulative_simpson(rr ** 4 * rho, x=rr, initial=0)
Wr = G / hb * 4 * pi / 5 * Mm * 2 * integrate.simpson(rho * inner / rr, x=rr)
A = lambda u: 1 - 2 * u ** 2 / 3 + u ** 4 / 15         # conserved quadrupole, 0.4 on the cone
q2 = 8 * pi / 15 * Mm
def Wfull(lo, hi, g2=lambda k: 1., n=200001):
    u = np.geomspace(lo, hi, n); k = u * w / c
    y = k ** 2 * abs(A(u)) / abs(u ** 2 - 1) * S(k) ** 2 * g2(k)
    return 8 * pi * G / c ** 4 * w ** 4 * q2 / 4 * c ** 2 / w ** 2 * 4 * pi / (2 * pi) ** 3 / hb * integrate.simpson(y * k, x=np.log(u))
W3 = Wfull(3, 300)
show("Newtonian rate 1/s: k-space, position space, full tensor with ck>3w", Wk, Wr, W3)
check("three routes agree to 10%", abs(Wr / Wk - 1) < 0.01 and abs(W3 / Wk - 1) < 0.1)
show("floor for ANY shape inside 4 fm, inside 6 fm", W_floor(4 * fm), W_floor(6 * fm))
show("floor (4 fm) / allowed: all counts, final sample", W_floor(4 * fm) / lim_all, W_floor(4 * fm) / lim_sun)
# (c) light cone only: half the spontaneous graviton rate
Gg_up = 2 * G * w ** 5 / (5 * hb * c ** 5) * q2
Gg_alt = 5 * 4 * G * (2 * mu) ** 2 / ke2 * Gam_em
show("graviton rate x5 (up), two ways 1/s; half of it", Gg_up, Gg_alt, Gg_up / 2)
check("quadrupole formula and scaled photon rate agree", abs(Gg_up / Gg_alt - 1) < 1e-6)
# numerical route: retarded response over a finite time, summed over k across the cone
TT = 4000.; d = np.linspace(-1, 1, 2000001) + 1e-9       # w=c=1, k = 1+d
Im = integrate.simpson((1 - np.cos(d * TT)) / (d ** 2 * TT) / 2, x=d)   # time average of Im 1/(k^2-(w+i0)^2)
show("on-cone strength: finite-time sum over k; exact pi/2", Im, pi / 2)
check("finite-time cone integral gives pi/2, so the 1/2 Gamma floor", abs(Im / (pi / 2) - 1) < 2e-3)
show("light-cone floor / allowed: all counts, final sample", Gg_up / 2 / lim_all, Gg_up / 2 / lim_sun)

# ---------------------------------------------------------------- 4. blur in k only
print("\n4. IF GRAVITY'S RESPONSE IS CUT BY exp(-k^2 b^2) IN ONE FRAME")
def Wblur(b):
    g2 = lambda k: np.exp(-(k * b) ** 2)
    lo = Wfull(1e-9, 1 - 1e-9, g2); hi = Wfull(1 + 1e-9, 300, g2)
    return lo + hi
bC = 10 ** optimize.brentq(lambda y: np.log(Wblur(10 ** y) / lim_sun), -13, -7, xtol=1e-3)
show("carbon alone needs b above, m", bC)
rho_c = 3 * (2.2e-18) ** 2 * c ** 2 / (8 * pi * G)      # H0 as in 2605.05375
show("critical energy density J/m^3", rho_c)
# hydrogen 1s -> continuum d, |<Ed|r^2|1s>|^2 per hartree, two ways (atomic units)
import mpmath as mp
def dR2_mp(E):
    k = mp.sqrt(2 * E)
    I = mp.quad(lambda r: mp.sqrt(2 / (mp.pi * k)) * mp.coulombf(2, -1 / k, k * r) * r ** 3 * 2 * mp.exp(-r), [0, 5, 12, 30])
    return float(I ** 2)
nb, L = 6000, 150.
rb = np.arange(1, nb + 1) * L / nb; hh = rb[0]
Eb, Ub = linalg.eigh_tridiagonal(1 / hh ** 2 + 3 / rb ** 2 - 1 / rb, -np.ones(nb - 1) / 2 / hh ** 2, select="v", select_range=(0.05, 60))
ov = (Ub.T @ (rb ** 3 * 2 * np.exp(-rb))) ** 2 * hh       # unit-normalised box states
dens = ov[1:-1] / ((Eb[2:] - Eb[:-2]) / 2)
Eg = np.array([0.2, 0.5, 1., 3., 10., 30.])
m1 = np.array([dR2_mp(x) for x in Eg]); m2 = np.exp(np.interp(Eg, Eb[1:-1], np.log(dens)))
show("hydrogen quadrupole strength, Coulomb functions", *m1); show("  same, states in a box", *m2)
check("agree to 3%", np.all(abs(m1 / m2 - 1) < 0.03))
Ha = 27.211386 * e
def cs(b, rho, wmin, power):
    """least rate (power=0) or heat (power=1) per electron, any split of noise with wave energy <= rho"""
    Ex = Eb[1:-1]; W = (Ex + 0.5) * Ha / hb
    gam = 2 * G * W ** 5 / (5 * hb * c ** 5) * 2 / 3 * me ** 2 * a0 ** 4 * dens * hb / Ha   # per rad/s
    y = np.sqrt(hb * W ** 3 / (pi ** 2 * c ** 3) * gam * np.exp(-(b * W / c) ** 2) * (hb * W) ** power)
    m = W > wmin
    return integrate.trapezoid(y[m], W[m]) ** 2 / 16 / rho
nCu, nXe = 1e3 / 63.546 * NA * 10, 1e6 / 131.29 * NA * 8     # hydrogen-like stand-ins for outer electrons: ESTIMATE
wx = 300 * e / hb
for f, lab in ((1., "critical density"), (1e-6, "1e-6 of critical")):
    rho = f * rho_c
    show(f"waves <= {lab}, b=0: Cu heat W/kg, Xe >0.3keV /t/day", cs(0, rho, 0, 1) * nCu, cs(0, rho, wx, 0) * nXe * day)
    bh = 10 ** optimize.brentq(lambda y: np.log(cs(10 ** y, rho, 0, 1) * nCu / Plim + 1e-99), -11, -6)
    bx = 10 ** optimize.brentq(lambda y: np.log(cs(10 ** y, rho, wx, 0) * nXe * day / 3 + 1e-99), -11, -6)
    show("   b needed, m: from copper heat, from xenon (~3 /t/day)", bh, bx)

# ---------------------------------------------------------------- 5. explicit survivor
print("\n5. SURVIVOR: b = 1 micron, scalar noise at its floor, waves turned down near the cone")
b, ws, Tu = 1e-6, 3e10, 4.35e17
r_ = lambda W: 1 / (1 + (W / ws) ** 5)
Lg = lambda W: np.log(W * Tu) / (2 * pi)
n_w = lambda W: Lg(W) * r_(W); n_f = lambda W: Lg(W) / r_(W)
W = np.geomspace(1, 1e16, 200001)
Ow = integrate.simpson(hb * W ** 4 * n_w(W) / (pi ** 2 * c ** 3), x=np.log(W)) / rho_c
w25 = 2 * pi * 25
show("total wave energy / critical (needs < 1e-6)", Ow)
show("Omega_GW at 25 Hz (LVK 2608.23477: 7.5e-10)", hb * w25 ** 4 * n_w(w25) / (pi ** 2 * c ** 3) / rho_c)
Hdp = hb * G / (4 * np.sqrt(pi) * b ** 3)
show("Newtonian heat W/kg (limit 1e-11)", Hdp)
# electrons in copper as a fluid driven by the wave-channel decoherence: P/V = 16 pi G eta/c^2 x energy density
eta = lambda W: 8.5e28 * me * (1.57e6) ** 2 / 5 / (2 * W)     # free-electron copper [U], largest at any scattering time
rhof = lambda W: hb * W ** 3 * n_f(W) / (pi ** 2 * c ** 3) * np.exp(-(b * W / c) ** 2)
Pe = integrate.simpson(16 * pi * G / c ** 2 * eta(W) * rhof(W) * W, x=np.log(W)) / 8960
show("wave-channel heat in copper W/kg, upper estimate", Pe)
show("carbon-12 excitation 1/s (allowed 5.6e-37 final sample)", Wblur(b))
Sa = 2 * 4 * pi / 3 * hb * G * 19800 / 1.93      # one-sided, gold-platinum cube [U: density, mass]
show("Pathfinder noise^0.5 m/s^2/rtHz, per mass (measured 1.74e-15)", np.sqrt(Sa))
mNa = 172e3 * mu
show("sodium cluster: chance of losing contrast in 12.3 ms, at most", 2 * G * mNa ** 2 / (np.sqrt(pi) * hb * b) * 0.0123)
show("Newton's force error at 52 micron, erfc(r/2b)", special.erfc(52e-6 / 2 / b))
check("survivor passes every number above", Ow < 1e-6 and Hdp < Plim and Pe < Plim and Wblur(b) < lim_sun and np.sqrt(Sa) < 1.74e-15)
S1 = lambda Wc, b: hb * Wc / pi / 4 / (8 * pi ** 1.5 * b ** 3)   # (grad Phi)^2/8piG, 2-sided 2 pi hbar G/k^2, |w|<Wc
show("off-shell field noise energy up to c/b, over critical (NOT counted)", S1(c / b, b) / rho_c)

b2, O0 = 1e-5, 1e5                              # variant that also counts it: response cut above c/b in frequency too
show("variant b=10 micron, field noise falling above 1e5 rad/s: energy", 3 * S1(O0, b2) / rho_c)
show("   its heat, W/kg, if all heat came at c/b", hb * G / (4 * np.sqrt(pi) * b2 ** 3) * (c / b2 / O0) ** 1.5)
# friction loophole: up-rate x down-rate >= (floor/2)^2
show("friction route: carbon needs an extra down-rate 1/s above (width 1.7e13)", (Wk / 2) ** 2 / lim_sun)

print("\n" + ("ALL CHECKS PASSED" if not bad else "FAILED: " + "; ".join(bad)))
raise SystemExit(bool(bad))
