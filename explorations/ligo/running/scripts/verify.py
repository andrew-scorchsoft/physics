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

# ---- the floor with no waves: heat in copper, carbon-12 (round 2) ----
t = rng.normal(size=(2000, 2))*10
true("noise + loss >= hbar |response| when noise x loss >= (hbar response)^2/4", np.all(np.exp(t[:, 0]) + np.exp(2*t[:, 1])/4/np.exp(t[:, 0]) >= np.exp(t[:, 1])*(1 - 1e-12)))
def kheat(form, kmax):                            # by Fourier: (1/2) hbar^2 int d3k/(2pi)^3 k^2 (4 pi G/hbar k^2) F^2, per kg
    k = np.linspace(1e-3, kmax, 200001); return s.hbar*s.G/np.pi*np.trapezoid(k*k*form(k)**2, k)
ball = lambda x: 3*spherical_jn(1, x)/x           # beyond kmax its k^2 F^2 averages 9/(2 k^2)
check("copper within 6 fm: W/kg by Fourier sum against 3 hbar G/2a^3", (kheat(ball, 400) + s.hbar*s.G/np.pi*4.5/400)/(6*s.fm)**3, s.heat_within(6*s.fm), 1e-3)
check("copper within 6 fm, W/kg", s.heat_within(6*s.fm), 0.049, .01)
def layout(p, d=0.):                              # (1 - r^2)^p round density, with a bump: int m^2 x rms^3 / M^2
    r = np.linspace(0, 1, 20001); m = (1 - r*r)**p*(1 + d*r*r); I = lambda f: np.trapezoid(4*np.pi*r*r*f, r)
    return I(m*m)*(I(m*r*r)/I(m))**1.5/I(m)**2
want = s.heat_rms(1.)/(2*np.pi*s.hbar*s.G)
check("rms-radius floor is reached by 1 - r^2/R^2", layout(1), want, 1e-4)
true("and by no other of 60 layouts", min(layout(p, d) for p in np.linspace(.2, 5, 10) for d in np.linspace(-.9, 4, 6)) >= want*(1 - 1e-6))
fits = {n: s.fermi(*v) for n, v in s.CU_PROTONS.items()}
true("copper's Fermi fits leave 2 to 5% beyond 6 fm, and all give over 0.07 W/kg", all(.02 < f[1] < .05 and f[0] > .07 for f in fits.values()), str({n: "%.1f%%" % (100*f[1]) for n, f in fits.items()}))
check("rms mass radius that still gives 0.049 W/kg, fm", (s.heat_rms(s.fm)/s.heat_within(6*s.fm))**(1/3), 4.42, .002)
true("which is over 0.5 fm more than either measured charge radius", 4.42*s.fm - max(s.CU_CHARGE_RMS.values()) > .5*s.fm)
r = np.linspace(1e-3, 16, 20001)*s.fm
for R, d in ((2.36, .52), (2.1, .45)):            # carbon: two soft surface shapes, position space
    x_ = np.exp((r/s.fm - R)/d); tr = r*x_/(1 + x_)**2; tr /= np.trapezoid(tr*r**4, r)
    inner = np.concatenate([[0], np.cumsum((tr*r**4)[1:] + (tr*r**4)[:-1])*(r[1] - r[0])/2])
    rate = s.G/s.hbar*4*np.pi/5*(2*s.mu)**2*s.C12_BE2*2*np.trapezoid(tr*inner/r, r); share = inner[np.searchsorted(r, 4*s.fm)]
    true("carbon-12, soft shape R = %.2f fm: above the 4 fm floor" % R, rate > s.carbon_floor(), "%.1e/s against %.1e; %.0f%% of the strength lies beyond 4 fm" % (rate, s.carbon_floor(), 100*(1 - share)))
check("carbon-12, powers of ten too much", np.log10(s.carbon_floor()/s.BOREXINO), 20.0, .003)
nq = np.geomspace(1e-3, 1e3, 200001); up = nq + 1/(16*nq) - .5
check("light cone: least upward rate (4n-1)^2/16n is zero at n = 1/4", nq[np.argmin(up)], .25, 1e-3); true("and never negative", up.min() > -1e-9)

# ---- friction: watch x + i lam p. Same record, same noise. lam = 1 watches the lowering operator ----
kap, res = .1, []
for lam in (0, .5, 1.):                           # exact Heisenberg equations for the means and spreads of L = sqrt(kap/2)(x + i lam p)
    al = np.sqrt(kap/2); V, m_, dt = np.eye(2)/2, np.array([.4, .2]), 1e-2
    A_ = np.array([[-al*al*lam, 1], [-1, -al*al*lam]]); Dn = np.diag([al*al*lam**2, al*al])
    sig0 = 2*al*m_[0]
    f_ = lambda V: A_@V + V@A_.T + Dn
    for _ in range(4000):
        a1 = f_(V); a2 = f_(V + dt/2*a1); a3 = f_(V + dt/2*a2); V = V + dt/6*(a1 + 2*a2 + 2*a3 + f_(V + dt*a3))
    upr, dnr = kap*(1 - lam)**2/4, kap*(1 + lam)**2/4
    res.append((sig0, V.trace()/2 - .5, upr, (upr + dnr)/2))
true("records of x and of the lowering operator carry the same signal", len({round(z[0], 12) for z in res}) == 1)
true("both obey (Up + Down)/2 >= kap/4", all(z[3] >= kap/4 - 1e-15 for z in res))
true("yet the ground state gains %.3f, %.3f and %.0e quanta" % tuple(abs(z[1]) for z in res), abs(res[0][1] - kap*40/4) < .05 and abs(res[2][1]) < 1e-8)
w_, z_ = 1., np.array([1, 10, 100, 1000]); br = [quad(lambda k: k*k*np.sqrt(2/(np.pi*1e4))/abs(k - 1), 1.5, z)[0] if z > 1.5 else 0 for z in z_]
check("Theorem 1's bracket over all k grows like k^2: FALSE as first written", br[3]/br[2], 100, .03)

# ---- headline numbers ----
check("shared N(k), 3 angstroms: powers of ten too much", np.log10(s.q_shared(3e-10)/s.QMAX), 50.0, 0.002)
check("wave part only, 370 km/s, 3 angstroms", np.log10(s.q_moving(3e-10)/s.QMAX), 38.0, 0.002)
for nm, want in (("hydrogen, 14 to 1,000", (35.5, 2.5)), ("xenon", (63.7, 28.9)), ("deuteron", (74.9, 37.9))):
    (gg, _), lo, hi, r = next(v for k_, v in s.SYSTEMS.items() if k_.startswith(nm))
    e = s.excess(gg, lo, hi, r); check(nm + ", dip half as wide as the frequency", e[0], want[0], .003); check(nm + ", any N(w,k) at all", e[2], want[1], .02 if "hyd" in nm else .004)
check("least blur, micrometres", 1e6*s.least_blur(), 11.1, .01); check("least blur if only the noise that blurred matter feels counts", 1e6*s.least_blur(True), 7.9, .01)
print("FAILED: %d" % bad if bad else "all ok"); sys.exit(bool(bad))
