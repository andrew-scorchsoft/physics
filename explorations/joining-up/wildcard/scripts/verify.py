"""Checks for PROOF.md. Needs numpy, scipy, mpmath. About a minute on one core.
Hyperbolic plane with metric (dx^2+dy^2)/y^2, Laplacian D = y^2(d_x^2+d_y^2).
Canonical field distance d = r/sqrt(2). Cutoff L = E^(-1/6) in Planck units."""
import numpy as np, mpmath as mp
from scipy.special import k1, legendre_p, eval_legendre, zeta, hyp2f1
rng = np.random.default_rng(7)
ok = True
def check(name, cond, info=""):
    global ok; ok &= bool(cond); print(("PASS " if cond else "FAIL ")+name, info)

# --- the actual IIB coefficient, two ways -------------------------------------------------
def sigma(n, k): return sum(d**k for d in range(1, n+1) if n % d == 0)
SIG = [0]+[sigma(n, -2) for n in range(1, 40)]
def E_fourier(x, y):            # sum' y^{3/2}/|m tau+n|^3
    s = 2*zeta(3)*y**1.5 + (2*np.pi**2/3)*y**-0.5
    for n in range(1, 40):
        s = s + 16*np.pi*np.sqrt(y)*n*SIG[n]*k1(2*np.pi*n*y)*np.cos(2*np.pi*n*x)
    return s
def E_lattice(x, y, N=1500):    # brute sum plus integral tail
    m, n = np.meshgrid(np.arange(-N, N+1), np.arange(-N, N+1))
    q = (m*x+n)**2+(m*y)**2; q[N, N] = np.inf
    R = N*min(1.0, y)*0.6; w = q < R*R
    return y**1.5*((q[w]**-1.5).sum() + 2*np.pi/(y*R))
v = [(0., 1.), (.5, 3**.5/2), (.3, 1.7)]
check("Fourier series = lattice sum", all(abs(E_fourier(*p)/E_lattice(*p)-1) < 2e-4 for p in v),
      [round(float(E_fourier(*p)), 5) for p in v])
check("minimum/64 matches 0.1389 of 2612.37743", abs(E_fourier(.5, 3**.5/2)/64-0.1389) < 1e-4,
      E_fourier(.5, 3**.5/2)/64)

def grad(f, x, y, h=1e-5):      # hyperbolic |grad log f|, and D f / f
    fx = (f(x+h, y)-f(x-h, y))/(2*h); fy = (f(x, y+h)-f(x, y-h))/(2*h); f0 = f(x, y)
    H = 1e-3
    lap = y*y*(f(x+H, y)+f(x-H, y)+f(x, y+H)+f(x, y-H)-4*f0)/H**2/f0
    return y*np.hypot(fx, fy)/f0, lap
X, Y = np.meshgrid(np.linspace(0, .5, 61), np.geomspace(.866, 40, 200)); w = X**2+Y**2 >= 1
g, l = grad(E_fourier, X[w], Y[w])
check("IIB: eigenvalue 3/4", abs(l-.75).max() < 1e-3, abs(l-.75).max())
check("IIB: slope < 3/2 everywhere (Theorem 3)", g.max() < 1.5, f"max {g.max():.4f}")

# --- random positive solutions: E = sum c_i P(tau, xi_i)^{3/2} ----------------------------
def P(x, y, xi): return y/((x-xi)**2+y*y)
def make(c, xi): return lambda x, y: sum(ci*P(x, y, a)**1.5*(1+a*a)**1.5 for ci, a in zip(c, xi))
worst = 0
for _ in range(300):
    k = rng.integers(1, 6); f = make(rng.exponential(size=k), rng.standard_cauchy(k))
    x, y = rng.normal(size=400)*2, np.exp(rng.normal(size=400)*1.5)
    worst = max(worst, grad(f, x, y, 1e-6*1)[0].max())
check("random positive solutions: slope <= 3/2", worst <= 1.5+1e-4, f"largest {worst:.6f}")
f = make([1, -.6], [0., 1.])
x, y = rng.normal(size=4000)*2, np.exp(rng.normal(size=4000)); v0 = f(x, y); w = v0 > 1e-6
check("planted failure: a sign-changing solution breaks 3/2", grad(f, x[w], y[w], 1e-7)[0].max() > 1.6,
      f"{grad(f, x[w], y[w], 1e-7)[0].max():.2f}")

# --- mean over a circle of radius r equals P_{1/2}(cosh r) E(centre) -----------------------
def phi(r): return float(mp.legenp(.5, 0, mp.cosh(r), type=3).real)
def circle(x0, y0, r, n=20001):
    a = np.linspace(0, 2*np.pi, n)[:-1]
    z = np.tanh(r/2)*np.exp(1j*a); t = 1j*(1+z)/(1-z)
    return x0+y0*t.real, y0*t.imag
def E_any(x, y):                 # reduce to the fundamental domain first
    x, y = np.array(x, float), np.array(y, float)
    for _ in range(200):
        x -= np.round(x); q = x*x+y*y; w = q < 1-1e-14
        if not w.any(): break
        x[w], y[w] = -x[w]/q[w], y[w]/q[w]
    return E_fourier(x, y)
bad = 0
for r in (.5, 1., 2., 3.):
    cx, cy = circle(.2, 1.3, r); e = E_any(cx, cy)
    bad = max(bad, abs(e.mean()/E_fourier(.2, 1.3)/phi(r)-1))
    print(f"   r={r}: mean ratio {e.mean()/E_fourier(.2,1.3):.5f}, P_1/2(cosh r) {phi(r):.5f}, max ratio {e.max()/E_fourier(.2,1.3):.4f}, cap e^(3r/2) {np.exp(1.5*r):.3f}")
check("circle mean theorem", bad < 1e-4, bad)
check("P_1/2(cosh r) e^{-r/2} -> 4/(2 pi) and is never below that",
      all(phi(r)*np.exp(-r/2) >= 2/np.pi for r in np.linspace(0, 20, 81)) and abs(phi(25)*np.exp(-12.5)-2/np.pi) < 1e-3, 2/np.pi)

# --- rates in canonical distance -----------------------------------------------------------
s2 = 2**.5
check("3/2 -> 1/sqrt(8), 1/2 -> 1/sqrt(72)", abs(1.5*s2/6-8**-.5) < 1e-12 and abs(.5*s2/6-72**-.5) < 1e-12)

# --- nine dimensions: L = (7/4)(nu d_nu)^2 + (1/2) nu d_nu + D, eigenvalue 6/7 --------------
def slope9(E, nu, x, y, h=1e-5):  # |grad log E|/6 in canonical distance
    e = E(nu, x, y)
    a = (E(nu*np.exp(h), x, y)-E(nu*np.exp(-h), x, y))/(2*h)*np.sqrt(3.5)
    b = y*(E(nu, x+h, y)-E(nu, x-h, y))/(2*h)*s2; c = y*(E(nu, x, y+h)-E(nu, x, y-h))/(2*h)*s2
    return np.sqrt(a*a+b*b+c*c)/e/6
actual = lambda nu, x, y: nu**(-3/7)*E_fourier(x, y)+(2*np.pi**2/3)*nu**(4/7)
nu = np.exp(rng.normal(size=20000)*4); y = np.exp(np.abs(rng.normal(size=20000))*1.5); x = rng.uniform(0, .5, 20000)
m = slope9(actual, nu, x, y).max()
check("9D string coefficient: slope <= 1/sqrt(7)", m <= 7**-.5+1e-6, f"{m:.5f} vs {7**-.5:.5f}")
worst = 0
for _ in range(300):
    terms = []
    for _ in range(rng.integers(1, 6)):
        th = rng.uniform(0, 2*np.pi)               # point on the circle of allowed exponents
        X_, Y_ = -1/14**.5+(16/7)**.5*np.cos(th), 1/2**.5+(16/7)**.5*np.sin(th)
        if Y_ < 1/2**.5: Y_ = 2**.5-Y_             # s >= 1/2
        a, s = X_/3.5**.5, Y_/2**.5
        assert abs(1.75*a*a+.5*a+s*(s-1)-6/7) < 1e-12
        terms.append((rng.exponential(), a, s, rng.standard_cauchy()))
    F = lambda n, x, y: sum(c*n**a*(P(x, y, xi)*(1+xi*xi))**s for c, a, s, xi in terms)
    n = np.exp(rng.normal(size=300)*3); x = rng.normal(size=300)*2; y = np.exp(rng.normal(size=300))
    worst = max(worst, slope9(F, n, x, y, 1e-6).max())
check("9D random positive solutions: slope <= 1/sqrt(7)", worst <= 7**-.5+1e-4, f"{worst:.6f}")

# --- uniqueness: exponentially growing Fourier modes destroy positivity --------------------
from scipy.special import i1
yy = np.linspace(1, 6, 60)
bad = E_fourier(.5, yy)-1e-9*np.sqrt(yy)*i1(2*np.pi*yy)*1.0
check("a growing Fourier mode as small as 1e-9 turns E negative by y = 6", bad.min() < 0, f"{bad.min():.3g}")
# =========================================================================================
# Added in the revision. No referee has read the checks below.
# --- D=9 from eq. (5.40) of 1505.05861: f = e^{-9s/14} F + C e^{6s/7} ----------------------
C9 = 2*np.pi**2/3
def f9(s, x, y): return np.exp(-9*s/14)*E_fourier(x, y)+C9*np.exp(6*s/7)
def d(f, h): return (f(h)-f(-h))/(2*h)
def d2(f, h): return (f(h)+f(-h)-2*f(0))/h**2
err = 0
for s0, x0, y0 in ((.3, .2, 1.1), (-1., .4, 1.5), (2., .1, .95)):
    f0 = f9(s0, x0, y0); fs = d(lambda h: f9(s0+h, x0, y0), 1e-4); h = 1e-3
    lap = y0*y0*(d2(lambda e: f9(s0, x0+e, y0), h)+d2(lambda e: f9(s0, x0, y0+e), h))
    fx = lambda s: d(lambda e: f9(s, x0+e, y0), 1e-4); fy = lambda s: d(lambda e: f9(s, x0, y0+e), 1e-4)
    err = max(err, abs(lap+fs/2-3*f0/7)/f0, abs(d2(lambda h: f9(s0+h, x0, y0), h)-3*fs/14-27*f0/49)/f0,
              abs(d(lambda h: fx(s0+h), 1e-3)+9/14*fx(s0))/f0, abs(d(lambda h: fy(s0+h), 1e-3)+9/14*fy(s0))/f0)
check("D=9: (5.42) obeys all three equations (5.40)", err < 1e-5, err)
# exponents from dimensional reduction alone: n extra dimensions open at rate sqrt(n/((D+n-2)(D-2)))
rate = lambda n: (n/((9+n-2)*7))**.5
check("D=9: exponents 9/14 and 6/7 = opening one and two extra dimensions, no string input",
      abs(9/14*7**.5/3*s2/6-rate(1)) < 1e-12 and abs(6/7*7**.5/3*s2/6-rate(2)) < 1e-12, (rate(1), rate(2)))
check("D=9: both ways down have combined rate sqrt(2/63)",
      abs(np.hypot(3/(2*7**.5), .5)*s2/6-(2/63)**.5) < 1e-12)
a1 = b1 = 0                                 # slope for random positive F and C
for _ in range(300):
    k = rng.integers(1, 5); F = make(rng.exponential(size=k), rng.standard_cauchy(k)); c = rng.exponential()
    G = lambda n, x, y: n**(-3/7)*F(x, y)+c*n**(4/7)
    a1 = max(a1, slope9(G, np.exp(rng.normal(size=300)*3), rng.normal(size=300)*2, np.exp(rng.normal(size=300)), 1e-6).max())
check("D=9: slope <= 1/sqrt(7) for random F, C >= 0", a1 <= 7**-.5+1e-4, a1)
G = lambda n, x, y: n**(-3/7)*y**1.5-.1*n**(4/7)
n = np.exp(rng.uniform(-3, 1.5, 4000)); y = np.exp(rng.uniform(0, 1, 4000)); w = G(n, 0*y, y) > 0
check("D=9 planted failure: C < 0 breaks the bound", slope9(G, n[w], 0*y[w], y[w], 1e-7).max() > .5)
check("1009.0743 (2.6): geometric Laplacian is 4/7 on the C term but 15/14 on the F term",
      abs(7/4*(4/7)**2-4/7) < 1e-12 and abs(7/4*(3/7)**2+3/4-15/14) < 1e-12)

# --- one direction: Lebesgue-a.e. ray gives e^{r/2}, an atom gives e^{3r/2}, Cantor in between
def ray(mu_pts, mu_w, th, r):               # sum of P^{3/2} at distance r from the disc centre towards th
    d_ = np.sin((mu_pts-th)/2); q = np.exp(-r)
    return (mu_w*(q/(q*q*np.cos((mu_pts-th)/2)**2+d_**2))**1.5).sum()
pts = np.array([0.]); 
for j in range(14): pts = np.concatenate([pts, pts+2*3.**-(j+1)])
wts = np.ones(len(pts))/len(pts); R = np.linspace(2, 12, 6)
g = [np.log(ray(pts, wts, pts[k], R[-1])/ray(pts, wts, pts[k], R[0]))/(R[-1]-R[0]) for k in rng.integers(0, len(pts), 40)]
check("one-direction step: rays into the support of a Cantor measure grow at least as e^{r/2}", min(g) > .5, (min(g), max(g)))
o = [np.log(ray(pts, wts, t, 12)/ray(pts, wts, t, 9))/3 for t in rng.uniform(2, 6, 20)]
check("... and rays that miss the support fall (e^{-3r/2}): a direction must be chosen", max(o) < -1.4, max(o))
u_ = np.linspace(0, 2*np.pi, 400001)[:-1]
check("uniform measure: every ray grows at exactly 1/2", abs(np.log(ray(u_, 1/len(u_), 1., 9)/ray(u_, 1/len(u_), 1., 7))/2-.5) < 1e-2)

# --- assumption 5 against weakly coupled strings, by direct residues (units M_s = 1) -------
def low_cut(T):                             # sum of poles 1..T over the pole at 0; high precision, big cancellations
    mp.mp.dps = 60; T = mp.mpf(T); q = 30*T*mp.mpc(1, .25)
    c = [mp.binomial(T, n)**2*(1/(q-n)+1/(T-q-n)) for n in range(int(T)+1)]
    return float((sum(c[1:])/c[0]).real)
v = [low_cut(T) for T in (1, 5, 20, 40.5)]
check("assumption 5 fails in string theory: the low cut cancels the graviton pole (-1 = complete)", max(v) < -.9 and max(abs(q+1) for q in v[:3]) < 1e-12, v)

print("ALL PASS" if ok else "SOMETHING FAILED")
