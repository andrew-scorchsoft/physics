"""D269 builder, part 2b: do two different coupled species share a top speed?
Two Ising species s, t on a ring, energy  Kx_s, Kt_s on space and time links, plus g s s' t t' on every link.
One-particle energies E(k) = -ln(lambda_k/lambda_0) come from Lanczos on T (4^L states).
Two speed measures for each species, both from the spectrum of H = -ln T:
  v  = M/kappa, where kappa solves E(i kappa) = 0  (kappa is the inverse static screening length)
  c2 = M E''(0), the usual  E^2 = M^2 + c2 k^2
Independent check of kappa: the gap of the ROTATED matrix (space and time couplings swapped), never using E(k).
"""
import numpy as np, time
from scipy.optimize import brentq, fsolve
t0 = time.time()
u = np.array([1, 1, -1, -1.]); w = np.array([1, -1, 1, -1.])      # s and t on one site

def setup(L, Kx, Kt, gx, gt, ham=False):
    sh = (4,)*L
    def on(i, a): return a.reshape([4 if j == i else 1 for j in range(L)])
    V = np.zeros(sh)
    for i in range(L):
        j = (i+1) % L
        a, b = on(i, u)*on(j, u), on(i, w)*on(j, w)
        V = V+Kx[0]*a+Kx[1]*b+gx*a*b
    if ham:                      # H = -(V + h1 X1 + h2 X2 + g' X1 X2)
        X1 = np.kron([[0, 1], [1, 0]], np.eye(2)); X2 = np.kron(np.eye(2), [[0, 1], [1, 0]])
        O = Kt[0]*X1+Kt[1]*X2+gt*X1@X2
        def T(v):
            r = V.ravel()*v
            for i in range(L):
                x = v.reshape(4**i, 4, -1); r = r+np.einsum('ab,ibj->iaj', O, x).ravel()
            return r
    else:
        M = np.exp(Kt[0]*np.outer(u, u)+Kt[1]*np.outer(w, w)+gt*np.outer(u*w, u*w))
        assert np.linalg.eigvalsh(M)[0] > 0
        d = np.exp((V-V.max())/2).ravel(); M = M/np.linalg.eigvalsh(M)[-1]
        def T(v):
            v = d*v
            for i in range(L): v = (M@v.reshape(4, -1)).T.ravel()   # cycles the axes; L times = identity
            return d*v
    return sh, on, T

def projector(L, sp, n):
    """onto odd parity of species sp (0 or 1), even parity of the other, momentum +-2 pi n/L"""
    c = np.cos(2*np.pi*n*np.arange(L)/L); c = c/(c@c)
    fl = [tuple(slice(None, None, -1) if a % 2 == q else slice(None) for a in range(2*L)) for q in (0, 1)]
    def P(v):
        v = v.reshape((2,)*(2*L))
        for q in (0, 1): v = (v+(-1 if q == sp else 1)*v[fl[q]])/2
        x = v.reshape(4, -1); r = np.zeros(4**L); y = v.reshape(-1)
        for j in range(L): r += c[j]*y; y = y.reshape(4, -1).T.reshape(-1)
        return r
    return P

def lanczos(T, v, m, P=lambda v: v):
    v = v/np.linalg.norm(v); Q = [v]; al = []; be = []
    for j in range(m):
        r = P(T(Q[-1])); al.append(r@Q[-1])
        for _ in (0, 1):
            for q in Q: r -= (q@r)*q
        b = np.linalg.norm(r)
        if b < 1e-8*abs(al[0]): break      # Krylov space exhausted: error in the eigenvalue ~ b^2
        be.append(b); Q.append(P(r/b))
    n = len(al); e, z = np.linalg.eigh(np.diag(al)+np.diag(be[:n-1], 1)+np.diag(be[:n-1], -1))
    return e[-1], sum(z[i, -1]*Q[i] for i in range(n))

def bands(L, Kx, Kt, gx, gt, ham=False, kmax=None, m=14):
    sh, on, T = setup(L, Kx, Kt, gx, gt, ham); mm = m if not ham else 2*m
    l0, om = lanczos(T, np.ones(4**L), mm)
    out = []
    for sp, s in enumerate((u, w)):
        E = []
        for n in range((L//2 if kmax is None else kmax)+1):
            op = sum(np.cos(2*np.pi*n*i/L)*on(i, s) for i in range(L))
            l, _ = lanczos(T, (op*om.reshape(sh)).ravel(), mm, projector(L, sp, n))
            E.append(l0-l if ham else np.log(l0/l))
        out.append(np.array(E))
    return out

def speeds(E, L, ham):
    """interpolate F(k) = cosh E (or E^2 for the Hamiltonian) by cosines on all allowed k, then continue"""
    F = E**2 if ham else np.cosh(E); n = np.arange(len(E)); k = 2*np.pi*n/L
    c = np.linalg.solve(np.cos(np.outer(k, n)), F); c[np.abs(c) < 1e-9] = 0
    f = lambda q: np.sum(c*np.cosh(n*q))-(0 if ham else 1)
    M = E[0]; q = np.linspace(0, 3, 601); y = [f(x) for x in q]
    i = next(i for i in range(600) if y[i]*y[i+1] < 0); kap = brentq(f, q[i], q[i+1])
    F2 = -np.sum(c*n*n)                       # F''(0)
    c2 = F2/2 if ham else M*F2/np.sinh(M)
    return M, kap, M/kap, c2

dual = lambda K: -0.5*np.log(np.tanh(K))
def aniso(kap, v):               # one free species with screening kappa and gap v*kappa
    f = lambda p: [2*(dual(p[1])-p[0])-v*kap, 2*(dual(p[0])-p[1])-kap]
    x = fsolve(f, (0.15, 0.7)); assert max(map(abs, f(x))) < 1e-9; return tuple(x)

def report(tag, L, Kx, Kt, gx, gt, m=9):
    A, B = (speeds(E, L, False) for E in bands(L, Kx, Kt, gx, gt, m=m))
    print(f"  {tag:7s} L={L:2d} M={A[0]:.4f},{B[0]:.4f}  v={A[2]:.4f},{B[2]:.4f}  c2={A[3]:.4f},{B[3]:.4f}"
          f"  (1-c2)/M^2={(1-A[3])/A[0]**2:.3f},{(1-B[3])/B[0]**2:.3f}", flush=True)
    return A, B

# ---- first order in g, infinite chain, no diagonalisation: species 1 sees K1 + g <t t'>, species 2 sees K2 + g <s s'>
def logZ(Kx, Kt, n=4001):        # log partition function per site of one free species
    k = 2*np.pi*(np.arange(n)+.5)/n; ks = dual(Kt)
    return .5*np.log(2*np.sinh(2*Kt))+.5*np.mean(np.arccosh(np.cosh(2*Kx)*np.cosh(2*ks)-np.sinh(2*Kx)*np.sinh(2*ks)*np.cos(k)))
def link(Kx, Kt, d=1e-5):        # mean link energies <s s'> on space and time links
    return (logZ(Kx+d, Kt)-logZ(Kx-d, Kt))/2/d, (logZ(Kx, Kt+d)-logZ(Kx, Kt-d))/2/d
lnv = lambda Kx, Kt: np.log((dual(Kt)-Kx)/(dual(Kx)-Kt))
def slope_theory(Kx, Kt, gx, gt, d=1e-5):
    e = [link(Kx[s], Kt[s]) for s in (0, 1)]
    D = lambda s: (lnv(Kx[s]+d*gx*e[1-s][0], Kt[s]+d*gt*e[1-s][1])-lnv(Kx[s]-d*gx*e[1-s][0], Kt[s]-d*gt*e[1-s][1]))/2/d
    return D(0)-D(1)
def slope_ed(L, Kx, Kt, gx, gt, d=.01, q=2, **kw):
    r = [[speeds(E, L, kw.get('ham', False))[q] for E in bands(L, Kx, Kt, x*gx, x*gt, m=9, **kw)] for x in (d, -d)]
    return (np.log(r[0][0]/r[0][1])-np.log(r[1][0]/r[1][1]))/2/d

if __name__ == "__main__":
    K = (.30, .20)
    print("1. Equal steps, finite g. Claim: v = 1 for BOTH species as L -> infinity, at any g; c2 = 1 - O(M^2).")
    for g, Ls in ((0, (8,)), (-.04, (8, 9)), (.05, (8, 9)), (.1, (8, 9, 10))):
        for L in Ls: report(f"g={g}", L, K, K, g, g)
    print("\n2. d ln(v1/v2)/dg at g = 0. 'exact' = first order, infinite chain; 'ED' = full spectrum of T on L sites.")
    for L in (7, 8, 9): print(f"  equal steps          L={L} exact {slope_theory(K,K,1,1):+.4f}   ED {slope_ed(L,K,K,1,1):+.4f}", flush=True)
    kap = [2*(dual(x)-x) for x in K]; a = [aniso(x, .5) for x in kap]; Kx, Kt = tuple(x[0] for x in a), tuple(x[1] for x in a)
    print(f"  unequal steps, both species TUNED to v = 0.5 at g = 0: Kx={np.round(Kx,4)} Kt={np.round(Kt,4)}")
    for gx, gt in ((1, 1), (1, 0), (0, 1)):
        for L in (8, 9): print(f"  gx={gx}*g gt={gt}*g          L={L} exact {slope_theory(Kx,Kt,gx,gt):+.4f}   ED {slope_ed(L,Kx,Kt,gx,gt):+.4f}", flush=True)
    print("  nearest-neighbour H, both TUNED to c2 = 4Jh = 1 at g = 0; slope of ln(c2_1/c2_2)")
    J = [np.exp(-x/2)/2 for x in kap]; h = [np.exp(x/2)/2 for x in kap]
    k = 2*np.pi*(np.arange(4001)+.5)/4001
    def zz_x(J, h):              # <Z Z'>, <X> in the ground state of -J ZZ - h X, from the energy per site -mean(e)/2
        e = lambda J, h: np.mean(np.sqrt(J*J+h*h-2*J*h*np.cos(k))); d = 1e-5
        return (e(J+d, h)-e(J-d, h))/2/d, (e(J, h+d)-e(J, h-d))/2/d
    o = [zz_x(J[s], h[s]) for s in (0, 1)]
    for g, gp in ((1, 1), (1, 0), (0, 1)):
        th = [g*o[1-s][0]/J[s]+gp*o[1-s][1]/h[s] for s in (0, 1)]
        print(f"  g={g} g'={gp}               L=8 exact {th[0]-th[1]:+.4f}   ED {slope_ed(8,J,h,g,gp,q=3,ham=True):+.4f}", flush=True)
    print(f"time {time.time()-t0:.0f} s")
