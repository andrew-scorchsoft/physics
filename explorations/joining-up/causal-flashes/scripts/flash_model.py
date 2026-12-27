"""The causal flash of PROOF.md section 3.  Part 1: its algebra, by brute force in truncated Fock space.
Part 2: the whole sum over speeds in 3+1 dimensions, free fields, m1 = 1 (receiver), m2 = 3 (pusher)."""
import numpy as np
from scipy.linalg import expm
dag = lambda z: z.conj().T
print("1. One flash, one mode of each species, full matrices")
M, Nr = 8, 22; a2 = np.diag(np.sqrt(np.arange(1., M)), 1); a1 = np.diag(np.sqrt(np.arange(1., Nr)), 1)
C = a2 + dag(a2); eta = .05; E = -(1 - eta)*1j*(a2 - dag(a2))*(1.)            # B = (C + iE)/2 nearly the lowering operator
B = (C + 1j*E)/2; I1, I2 = np.eye(Nr), np.eye(M); o1, o2 = np.eye(Nr)[0], np.eye(M)[0]; ok = slice(0, M - 3)
print(f"   ||B|0>|| = {np.linalg.norm(B@o2):.3f} (= eta/2), B + B+ - C: {abs(B + dag(B) - C).max():.0e}")
for d in (.5, .3):
    s = np.sqrt(2*.05/d); W = [expm(t*s*(dag(a1) - a1)) for t in (1, -1)]                      # push: a -> a +- s
    K = [((d*I2 + B)/2, w) for w in W] + [((d*I2 - B)/np.sqrt(2), I1)]
    pull = lambda Y: sum(dag(k)@k*(o1@dag(u)@Y@u@o1) for k, u in K)
    ab, n = pull(a1@a1), pull(dag(a1)@a1); want = .05*(C + d*I2 + dag(B)@B/d)
    print(f"   d={d}: change in <aa> and <a+a> minus lambda(C + d + B+B/d): {abs(ab - want)[ok, ok].max():.0e}, {abs(n - want)[ok, ok].max():.0e}; vacuum glow {n[0,0].real:.4f}, with one particle {n[1,1].real:.4f}")
    rho2 = [dag(k)@k for k, _ in K]; assert abs(sum(rho2) - (d*d*I2 + dag(B)@B)).max() < 1e-12
O = np.random.default_rng(1).normal(size=(M, M)); O = O + O.T; H = (C@E + E@C)/8; cm = lambda x, y: x@y - y@x
L2 = dag(B)@O@B - .5*(dag(B)@B@O + O@dag(B)@B) + 1j*cm(H, O)
R2 = -cm(E, cm(E, O))/8 - cm(C, cm(C, O))/8 + .25j*(E@cm(C, O) + cm(C, O)@E)
print(f"   species 2 alone: flash + H = 'measure E, then push by C' to {abs(L2 - R2).max():.0e}")
# partial transpose test: species 2 entangled with a 2-level helper; first-order output, traced to (species 1 | species 2 + helper)
d, s = .3, np.sqrt(2*.05/.3); W = [expm(t*s*(dag(a1) - a1)) for t in (1, -1)]; K = [((d*I2 + B)/2, w) for w in W] + [((d*I2 - B)/np.sqrt(2), I1)]
m2 = 4; v = np.zeros((M, 2)); v[0, 0] = v[1, 1] = np.sqrt(.5); eps = .05; r1 = np.eye(Nr)[1]
K0 = I2 - eps*(.5*(d*d*I2 + dag(B)@B) + 1j*H); terms = [(K0@v, r1)] + [(np.sqrt(eps)*k@v, u@r1) for k, u in K]
rho = sum(np.outer(np.kron(x.reshape(-1), y), np.kron(x.reshape(-1), y).conj()) for x, y in terms); D2 = 2*M
pt = rho.reshape(D2, Nr, D2, Nr).transpose(0, 3, 2, 1).reshape(D2*Nr, -1); print(f"   excited receiver, pusher tied to a helper: least partial-transpose eigenvalue {np.linalg.eigvalsh(pt)[0]:+.0e}")

print("2. All speeds together.  Flash frames u on the mass hyperboloid; d(u) = 0.3/gamma(u)^4; ||B0|| set equal to d")
m1, m2_, lam = 1., 3., .05
g2 = lambda w: np.exp(-(w - 3)**2/2)*(w >= 0)          # pusher's smearing on shell, as a function of the energy seen by the flash
g1 = lambda w: np.exp(-(w - 1.5)**2/2)                 # push, likewise. (Gaussian tails stand in for the transforms of bumps.)
dfun = lambda G: .3/G**4
P0 = np.array([m2_, 0, 0, 0.]); q = np.sqrt(m2_**2/4 - m1**2); nd = np.array([.3, .5, np.sqrt(1 - .34)])
p0, pp0 = np.r_[m2_/2, q*nd], np.r_[m2_/2, -q*nd]
def boost(v, e): c, s = np.cosh(e), np.sinh(e); return np.array([c*v[0] + s*v[3], v[1], v[2], s*v[0] + c*v[3]])
eta = (np.arange(1600) + .5)*.0075; cth, wt = np.polynomial.legendre.leggauss(400); ph = 2*np.pi*(np.arange(24) + .5)/24    # flash rapidity up to 12
sh, ch = np.sinh(eta), np.cosh(eta)
def over_u(f):
    tot = 0
    for c, w in zip(cth, wt):
        st = np.sqrt(1 - c*c); val = 0
        for x in ph: val = val + f(lambda v: ch*v[0] - sh*(st*np.cos(x)*v[1] + st*np.sin(x)*v[2] + c*v[3]), ch)
        tot += w*np.sum(val*sh*sh)*.0075*2*np.pi/24
    return tot
print("   speed of the matter   pull on the pair   drag on the pusher   heat it causes, own frame   glow from vacuum at p, per mode")
for e in (0, .7, 1.4, 2.1, 2.8):
    P, p, pp = (boost(v, e) for v in (P0, p0, pp0))
    pull = lam*over_u(lambda k, G: g2(k(P))*g1(k(p))*g1(k(pp))); drag = .25*over_u(lambda k, G: g2(k(P))**2)
    heat = lam*over_u(lambda k, G: g2(k(P))**2/dfun(G)); glow = 2*lam*over_u(lambda k, G: dfun(G)*g1(k(p))**2)
    print(f"   gamma = {np.cosh(e):6.3f}        {pull:.6f}           {drag:.6f}             {heat:12.4g}                 {glow:.3e}", flush=True)
G = np.cosh(eta)
for nm, f in (("number", 1), ("energy", G)):
    c = np.cumsum(4*np.pi*sh**2*2*lam*dfun(G)*f)*.0075; c2 = np.cumsum(4*np.pi*sh**2*dfun(G)**2*f)*.0075
    print(f"   {nm} made per unit 4-volume up to flash rapidity 3, 6, 9, 12: receiver", np.round(c[[399, 799, 1199, 1599]], 5), " pusher", np.round(c2[[399, 799, 1199, 1599]], 5))
rng = np.random.default_rng(3); 
def mc(e, n=4000000):                                    # second method: random flash frames around the matter's own frame
    r = rng.uniform(0, 5, n); c = rng.uniform(-1, 1, n); x = rng.uniform(0, 2*np.pi, n); s = np.sqrt(1 - c*c); u = np.array([np.cosh(r), np.sinh(r)*s*np.cos(x), np.sinh(r)*s*np.sin(x), np.sinh(r)*c])
    w = np.sinh(r)**2*4*np.pi*5; U = boost(u, e); k = lambda v: U[0]*v[0] - U[1]*v[1] - U[2]*v[2] - U[3]*v[3]; P, p, pp = (boost(v, e) for v in (P0, p0, pp0))
    f, h = lam*w*g2(k(P))*g1(k(p))*g1(k(pp)), lam*w*g2(k(P))**2/dfun(U[0]); return f.mean(), f.std()/n**.5, h.mean()
for e in (0, 2.1): m = mc(e); print(f"   Monte Carlo at gamma = {np.cosh(e):.3f}: pull {m[0]:.5f} +- {m[1]:.5f}, heat {m[2]:.4g}")
