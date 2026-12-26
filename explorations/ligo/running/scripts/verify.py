"""Second-method checks of squeeze.py. Under a minute. Prints ok or FAIL, exits non-zero on failure."""
import os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, mpmath as mp
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import genlaguerre, spherical_jn
import squeeze as s
bad = 0
def check(name, got, want, tol=0.01):
    global bad
    ok = abs(got/want - 1) <= tol; bad += not ok
    print("%-4s %-78s %.6g  (want %.6g)" % ("ok" if ok else "FAIL", name, got, want))
def true(name, cond, note=""):
    global bad
    bad += not cond; print("%-4s %-78s %s" % ("ok" if cond else "FAIL", name, note))
rng = np.random.default_rng(1)

# ---- constants: loss x wave noise = response^2/4, and the known least-decoherence heat ----
N, p2 = 3.7, 1.9
D = 2*s.K/N; M = s.c**3*N/(s.hbar**2*p2**2); Gr = 8*np.pi*s.G/(s.hbar*p2)
check("4 x loss x wave noise = response^2", 4*D*M, Gr**2, 1e-12)
R0 = s.dp_floor()
# least noise |4 pi G/(hbar k^2)|, Gaussian density: heat per kg = hbar^2 x (1/2) int d3k/(2pi)^3 k^2 D e^{-k^2 R0^2}
heat = s.hbar**2*0.5*quad(lambda x: x**2*np.exp(-x*x)*4*np.pi*s.G/s.hbar/(2*np.pi**2), 0, 20)[0]/R0**3
check("least noise gives the published heat formula (2109.14980)", heat, s.COPPER, 1e-6)

# ---- angles, by random directions ----
n = rng.normal(size=(400000, 3)); n /= np.linalg.norm(n, axis=1)[:, None]
def tt2(T):
    P = np.eye(3)[None] - n[:, :, None]*n[:, None, :]
    X = P@T@P; tr = np.trace(X, axis1=1, axis2=2)
    return np.mean(np.sum(X*X, axis=(1, 2)) - tr**2/2)
A = rng.normal(size=(3, 3)); A = A + A.T; A -= np.eye(3)*np.trace(A)/3
check("wave part of a traceless stress, averaged: 2/5", tt2(A)/np.sum(A*A), 2/5)
v = np.array([0, 0, 1.]); check("wave part of v v, averaged: 4/15", tt2(np.outer(v, v)), 4/15)

# ---- layouts ----
def J1(prof):                                     # int k^3 |form factor| dk for a round density on r < 1
    r = np.linspace(0, 1, 2001); m = prof(r); norm = np.trapezoid(r*r*m, r)
    k = np.linspace(1e-3, 400, 8001)
    f = np.array([np.trapezoid(r*r*m*spherical_jn(0, q*r), r) for q in k])/norm
    return np.trapezoid(k**3*abs(f), k)
vals = {p: J1(lambda r: (1 - r*r)**p) for p in (3, 4, 5, 7)}
true("every layout tried lies above the layout constant %.2f" % s.layout_const(), min(vals.values()) > s.layout_const(), str({k: round(float(v), 1) for k, v in vals.items()}))
a, k = 3e-10, np.geomspace(1e6, 1.5e11, 40001)      # explicit best N(k) for a Gaussian of width a/3: energy x heat, summed directly
f2 = np.exp(-(k*a/3)**2); w = s.hbar**2*s.K*(2/3)*k**4*f2/(2*np.pi**2)
Nk = np.sqrt(w/k**2); Nk *= np.trapezoid(w/Nk, k)/s.COPPER
q = s.B*np.trapezoid(k*k*Nk, k)
true("best N(k) for a Gaussian atom (3 widths = 3 A) lies above the any-layout floor", q > s.q_shared(a), "10^%.1f against 10^%.1f" % (np.log10(q/s.QMAX), np.log10(s.q_shared(a)/s.QMAX)))

# ---- hydrogen and deuteron strengths ----
x = 1.3; mp.mp.dps = 20
I = mp.quad(lambda r: r**6*mp.exp(-(1 + 1j*x)*r)*mp.hyp1f1(3 + 1j/x, 6, 2j*x*r), [0, 5, 15, 40]).real
check("hydrogen radial integral, closed form against quadrature", s.coulomb_I(x), float(I), 1e-6)
g, w0 = s.g_hydrogenic(1); unit = s.me**2*s.a0**4*2/3
cont = quad(lambda y: g(w0*(1 + np.exp(y)))*w0*np.exp(y), -14, 7, limit=300)[0]/unit
def Rn(nn, l, r):
    from math import factorial as F
    return np.sqrt((2/nn)**3*F(nn - l - 1)/(2*nn*F(nn + l)))*np.exp(-r/nn)*(2*r/nn)**l*genlaguerre(nn - l - 1, 2*l + 1)(2*r/nn)
def rad(nn): return quad(lambda r: 2*np.exp(-r)*r**4*Rn(nn, 2, r), 0, 60, limit=300)[0]
b = [rad(nn)**2 for nn in range(3, 31)]; bound = sum(b) + b[-1]*30/2
check("hydrogen strengths, bound + free, add up to <r^4> = 22.5", bound + cont, 22.5, 0.005)
gd, wd = s.g_deuteron(); mu = s.mN/2; kap = np.sqrt(2*mu*wd*s.hbar)/s.hbar
check("deuteron strengths add up to <r^4> = 3/(2 kappa^4)", quad(lambda y: gd(wd*(1 + np.exp(y)))*wd*np.exp(y), -16, 16, limit=300)[0]/(mu**2*2/3), 1.5/kap**4, 1e-3)
w31 = 13.605693*s.eV*(1 - 1/9)/s.hbar             # 3d -> 1s: average over 5 upper states
A31 = 2*s.G/(5*s.hbar*s.c**5)*w31**5*unit*rad(3)**2/5
check("GR emission 3d to 1s in hydrogen, against the published 5.7e-40 per s", A31, 5.7e-40, 0.05)

# ---- the product bound for any N(w,k): toy numbers, then try to beat it ----
T, kk, ww = 60., np.linspace(.5, 1.5, 501), np.linspace(.6, 1.4, 401)
W, Kk = np.meshgrid(ww, kk, indexing="ij"); da = (kk[1] - kk[0])*(ww[1] - ww[0])
F = T/(2*np.pi)*np.sinc((W - Kk)*T/(2*np.pi))**2 + 1e-300; S = np.exp(-W)
floor = (np.sum(Kk**2*W**2*np.sqrt(F*S))*da)**2
prod = lambda N: np.sum(Kk**2*N*F)*da*np.sum(Kk**2*W**4*S/N)*da
check("product at the best N equals the floor", prod(W**2*np.sqrt(S/F)), floor, 1e-9)
tries = [prod(np.exp(rng.normal(size=W.shape)*rng.uniform(0, 2))*(abs(W - Kk) + 10**rng.uniform(-4, 0))**rng.uniform(-1, 3)) for _ in range(400)]
true("400 random N(w,k), with and without dips, all lie above it", min(tries) >= floor, "closest %.2f times" % (min(tries)/floor))
sig = []                                          # energy given to a mode by noise with a spectrum is the F_t average of it
for _ in range(3000):
    dt = .05; t = np.arange(0, T, dt); xi = rng.normal(size=len(t))/np.sqrt(dt)
    y = np.cumsum(xi)*0; phase = np.exp(1j*1.0*t); 
    fl = np.convolve(xi, [.5, .5], "same")        # coloured: N(w) = cos^2(w dt/2)
    sig.append(abs(np.sum(fl*phase)*dt)**2/T)
check("energy of a mode after t is t x (N averaged over the line)", np.mean(sig), np.cos(.025)**2, 0.06)

# ---- noise that depends on p^2 only: steady waves and finite loss can't both hold ----
for sl in (0.5, 1.0, 1.5):
    e = [1e-6, 1e-12, 1e-24]
    steady = [quad(lambda y: np.exp((sl - 1)*y), np.log(x), 0)[0] for x in e]
    loss = [quad(lambda y: np.exp((1 - sl)*y), np.log(x), 0)[0] for x in e]
    lg = [np.log(1/x)**2 for x in e]
    true("p^2 noise, power %.1f: (steady noise)(loss) >= log^2 and grows" % sl, all(u*z >= L*(1 - 1e-9) for u, z, L in zip(steady, loss, lg)) and steady[2]*loss[2] > steady[0]*loss[0], "%.3g" % (steady[2]*loss[2]))

# ---- headline numbers ----
check("shared N(k), 3 angstroms: powers of ten too much", np.log10(s.q_shared(3e-10)/s.QMAX), 50.0, 0.002)
check("wave part only, 370 km/s, 3 angstroms", np.log10(s.q_moving(3e-10)/s.QMAX), 38.0, 0.002)
for nm, want in (("xenon", (63.7, 28.9)), ("deuteron", (74.9, 37.9))):
    (gg, _), lo, hi, r = next(v for k_, v in s.SYSTEMS.items() if k_.startswith(nm))
    e = s.excess(gg, lo, hi, r); check(nm + ", dip half as wide as the frequency", e[0], want[0], .003); check(nm + ", any N(w,k) at all", e[2], want[1], .004)
print("FAILED: %d" % bad if bad else "all ok"); sys.exit(bool(bad))
