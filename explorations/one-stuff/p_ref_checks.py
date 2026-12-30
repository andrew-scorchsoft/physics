"""Referee checks for P-REFEREE.md. Runs in a few seconds."""
import numpy as np, sympy as sp
rng = np.random.default_rng(1)

# 1. Positive covariant spin-2 exchange, transverse current, k along z, J along x.
w, k, mu = sp.symbols('omega k mu', positive=True)
eta = sp.diag(-1, 1, 1, 1); q = sp.Matrix([-w, 0, 0, k])     # lower index
def chi(T, m):
    """L_eff = (1/2) T chi T, normalised so that dust has rho^2 (1-c) k^-2, c=1/3 massive."""
    P = eta.inv() + (eta.inv()*q)*(eta.inv()*q).T/m**2       # upper-index projector
    Tl = eta*T*eta                                           # lower indices
    a = sum(P[i, a1]*P[j, b]*Tl[i, j]*Tl[a1, b] for i in range(4) for j in range(4) for a1 in range(4) for b in range(4))
    tr = sum(P[i, j]*Tl[i, j] for i in range(4) for j in range(4))
    return sp.factor(sp.simplify((a - tr**2/3)/(k**2 + m**2 - w**2)))
Jonly = sp.zeros(4); Jonly[0, 1] = Jonly[1, 0] = 1
c1 = chi(Jonly, mu)
Tcons = Jonly.copy(); Tcons[1, 3] = Tcons[3, 1] = w/k          # w J = k T_xz
c2 = chi(Tcons, mu)
for name, c in (('J alone', c1), ('conserved J', c2)):
    c0, ci = sp.factor(c.subs(w, 0)), sp.factor(sp.limit(c, w, sp.oo))
    print(name, 'chi =', c, '| static', c0, '| instant', ci, '| difference', sp.factor(c0-ci))
print('conserved J, mu->0:', sp.simplify(sp.limit(c2, mu, 0)))

# 2. Rectangular on/off cycle: work put in = J.[h(t)-h(0+)] for a random passive finite system
#    H = p^2/2 + x K x/2 - J b.x + seagull, driven through the cycle by exact normal modes.
worst = 1e9
for _ in range(2000):
    n = 6; A = rng.normal(size=(n, n)); K = A@A.T; W2, V = np.linalg.eigh(K); b = V.T@rng.normal(size=n)
    t = 10**rng.uniform(-2, 3)
    worst = min(worst, np.sum(b**2*(1-np.cos(np.sqrt(W2)*t))/W2))
print('smallest step response, 2000 passive systems:', worst)

# 3. A passive gapless isotropic medium (waves at speed u) flowing past the body at speed V.
def static(mu_, m): return 1/(1-(m*mu_)**2)                # chi*k^2, m=V/u, mu_=cos(k,V)
print('V=2u: chi*k^2 at cos=0, 0.4, 0.6, 1:', [round(static(x, 2.), 3) for x in (0, .4, .6, 1.)])
def avgs(m):                                                # principal values, exact
    L = np.log(abs((1+m)/(1-m)))/m; I2 = (L-2)/m**2
    return L/2, (L-I2)*3/4, (L+I2)*3/8                       # all k; spin along wind; spin across wind
for m in (.5, 1.2, 2, 5, 50): print('V/u', m, 'mean over directions, spin along, spin across:', np.round(avgs(m), 5))

# 4. Contact term big enough to hide the wrong sign down to k=1/L, against kinetic energy density.
G, c = 6.674e-11, 2.998e8
for rho, L in ((5.5e3, 1.23e7), (2.3e17, 1.23e7)):
    print('rho', rho, 'L', L, 'contact/kinetic energy = 16 pi G rho L^2/c^2 =', 16*np.pi*G*rho*L**2/c**2)
