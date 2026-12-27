"""Referee checks for Gravity 25 (NumPy, SciPy). Independent of the manuscript's scripts. A few seconds.
A  off-axis wave speeds of the self-dual action, all angles, random D and B (Sec. 4 of the paper)
B  growth factor in the paper's extremal patch for other de Sitter flat-slicing congruences
C  near-Nariai Schwarzschild- and Reissner-Nordstrom-de Sitter: growth with radial tide within 1%
D  weak-field coefficient k forced up as the lambda<1 supremum is approached
E  loss bound against random multi-shell dust profiles, and the paper's Table 1
"""
import math
from functools import lru_cache
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

rng = np.random.default_rng(1)

# ---------- A: the paper's explicit law (Sec. 7), Hamiltonian form of Russo-Townsend (1.21)
x0 = 25/9
def step(t):
    if t <= 0: return 0.
    if t >= 1: return 1.
    a, b = math.exp(-1/t), math.exp(-1/(1-t)); return a/(a+b)
def beta(x):
    if x <= 2: return 1.
    c = 1/(2*(1.25*math.sqrt(x)-1))
    return c if x >= x0 else 1+step((x-2)/(x0-2))*(c-1)
ust = lambda x: 1.25-1/math.sqrt(x)
expo = lambda x: quad(lambda z: beta(z)/z, x, x0, epsabs=1e-14, epsrel=1e-13)[0]
k = ust(x0)*math.exp(-expo(2.))/2
def u(x): return ust(x) if x >= x0 else (k*x if x <= 2 else ust(x0)*math.exp(-expo(x)))
h0 = 2*k+quad(u, 2, x0, epsabs=1e-14)[0]
lam = 5*x0/4-2*math.sqrt(x0)+3-h0
print(f"A  k={k:.10f}  lambda={lam:.10f}")
nu = lru_cache(None)(lambda s: 1. if s <= 2 else u(math.sqrt(2*s))/(k*math.sqrt(2*s)))
def grad(z):
    D, B = z[:3], z[3:]
    s = .5*(D@D+B@B); C = np.cross(D, B); ph = math.sqrt(s*s-C@C)
    uu, v = .5*(s-ph), .5*(s+ph)
    q = brentq(lambda q: (v-q)*nu(q)**2-uu, 0, v, xtol=1e-15, rtol=1e-14) if uu > 0 else v
    n = nu(q)                                  # H_v = nu, H_u = 1/nu
    dp2 = np.concatenate([2*np.cross(B, C), 2*np.cross(C, D)])
    return .5*(n+1/n)*z+.5*(n-1/n)*(2*s*z-dp2)/(2*ph)
top = im = 0; dmin = 9
for _ in range(1500):
    B, D = rng.normal(size=3), rng.normal(size=3)
    B *= rng.uniform(.1, 8)/np.linalg.norm(B); D *= rng.uniform(0, 8)/np.linalg.norm(D)
    z = np.concatenate([D, B]); e = 1e-4
    H = np.array([(grad(z+e*w)-grad(z-e*w))/(2*e) for w in np.eye(6)]); H = .5*(H+H.T)
    dmin = min(dmin, np.linalg.eigvalsh(H[:3, :3])[0])
    n = rng.normal(size=3); n /= np.linalg.norm(n)
    K = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    w = np.linalg.eigvals(np.block([[-K@H[3:, :3], -K@H[3:, 3:]], [K@H[:3, :3], K@H[:3, 3:]]]))
    top, im = max(top, abs(w.real).max()), max(im, abs(w.imag).max())
print(f"A  random fields: max speed={top:.12f}  max imaginary part={im:.1e}  min eig H_DD={dmin:.4f}")
assert top < 1+1e-8 and im < 1e-6 and dmin > 0

# ---------- B: extremal patch y=b-r from alpha to b, geodesics ydot^2=y^2-alpha^2+E^2, J=e^tau
for l in (0., .5):
    g = (3-l)/(1-l)                            # b/alpha in the limit
    for E in (1, .5, 0):                       # E in units of alpha; paper has E=1
        T = quad(lambda t: 2*t/math.sqrt((1+t*t)**2-1+E*E), 0, math.sqrt(g-1))[0]
        print(f"B  lambda={l}  E/alpha={E}: factor={math.exp(T):.6f}")
    print(f"B  lambda={l}  g+sqrt(g^2-1)={g+math.sqrt(g*g-1):.6f}")

# ---------- C: f=1-2M/r+Q^2/r^2-Lambda r^2/3 near the double root r0 (Lambda=1)
def grow(Q, eps, tol=.01):
    r0 = math.sqrt((1+math.sqrt(1-4*Q*Q))/2); H2 = 1-Q*Q/r0**4
    M = .5*(r0+Q*Q/r0-r0**3/3)-eps**2*r0/2; c = -3*Q*Q/r0**2
    f = lambda y: -y*y*((r0-y)**2+2*r0*(r0-y)+c)/(3*(r0-y)**2)+eps**2*r0/(r0-y)
    rate = lambda y: 2*M/(r0-y)**3-3*Q*Q/(r0-y)**4+1/3          # -f''/2
    E2 = f(0); ys = 2*eps/math.sqrt(H2)
    ye = brentq(lambda y: abs(rate(y)/H2-1)-tol, 1e-9, .5*r0)
    def rhs(s, z):
        y = math.exp(s); d = y/math.sqrt(E2-f(y)); return [z[1]*d, rate(y)*z[0]*d]
    sol = solve_ivp(rhs, (math.log(ys), math.log(ye)), [1, math.sqrt(H2)], rtol=1e-10, atol=1e-12)
    return 1/H2, sol.y[0, -1]
for Q in (0, .2):
    for eps in (1e-3, 1e-5, 1e-7):
        print("C  Q=%.1f eps=%.0e: Lambda/H^2=%.4f factor=%.4g" % (Q, eps, *grow(Q, eps)))

# ---------- D: k >= (u0/x0)/(4d), d=1-h/(xu) at the join, for b=1/2, lambda=0
for de in (1e-2, 1e-3, 1e-4):
    R = (1-de)/3; d = (1/R-3)/(1/R**2-1)
    print(f"D  R=(1-{de:g})R*: d={d:.2e}; k x0/u0 >= {1/(4*d):.0f}; Maxwell slope halves below x/x0 <= {8*d:.1e}")

# ---------- E
def par(al):
    b = .5*math.sqrt(1-al*al); rp = (2*b+math.sqrt(b*b+3*al*al))/3
    return b, rp*(al*al-(b-rp)**2)/2
def evolve(al, C, shells, yend):
    """shells: list of (proper time, dm); exact jumps, constant m between them."""
    b, _ = par(al); y, yd, vd, m, t = C*al, C*al, 1/(al*(1+C)), 0., 0.
    ev = lambda t, z: yend-z[0]
    ev.terminal = True
    for end, dm in list(shells)+[(60, 0)]:
        if end > t:
            s = solve_ivp(lambda t, z: [z[1], z[0]+m/(b-z[0])**2, -(z[0]+m/(b-z[0])**2)*z[2]**2],
                          (t, end), [y, yd, vd], events=ev, rtol=1e-11, atol=1e-17, method="DOP853")
            y, yd, vd = s.y[:, -1]; t = s.t[-1]
            if s.status == 1: break
        yd += dm*vd/(b-y); m += dm
    return math.log(yend/(C*al))-t
for al in (1e-2, 1e-3, 1e-4, 1e-5):
    print(f"E  alpha={al:g}: critical thin shell loss to y=1/8: {evolve(al, 2, [(0, par(al)[1])], .125):.9f}")
worst = -9; al = 1e-4; b = par(al)[0]
for _ in range(60):
    C, mu, n = 1+rng.exponential(1), rng.exponential(1), rng.integers(1, 5)
    ts = np.sort(rng.uniform(0, 3, n)*rng.choice([.01, 1])); ws = rng.dirichlet(np.ones(n))
    loss = evolve(al, C, [(t, w*mu*al*al) for t, w in zip(ts, ws)], b-1e-7)
    assert loss > -1e-6
    worst = max(worst, loss-math.log(1+mu/(2*b*C*(1+C))))
print(f"E  max(loss - bound) over 60 random profiles at alpha=1e-4: {worst:.2e}")
