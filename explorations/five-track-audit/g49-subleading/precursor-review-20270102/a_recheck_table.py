"""Independent recomputation of rows of the section 7.2 table of GIANT-PAPER-DRAFT.

Direct route: weights from the ADHM tangent character T = W^*V + V^*W t1t2 - V^*V(1-t1)(1-t2)
expanded numerically (no arm/leg formula), m^2 derivative and round limit as circle means,
Gauss-Hermite integration.  Reduced route: (3.6),(4.4),(5.2),(5.3) coded afresh, with a
complex-step for the derivative.  No other repository script is imported."""
import sys, math, itertools, os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from collections import Counter
from math import comb, factorial, lgamma
bad = []
def ok(n, a, b, tol):
    print(f"{n}: {a:.12f}  {b:.12f}  diff {abs(a-b):.1e}")
    if abs(a-b) > tol: bad.append(n)

def parts(n, m=None):
    m = n if m is None else m
    if n == 0: yield (); return
    for a in range(min(n, m), 0, -1):
        for r in parts(n-a, a): yield (a,)+r
def coloured(N, k):
    if N == 1:
        for p in parts(k): yield (p,)
        return
    for j in range(k+1):
        for p in parts(j):
            for r in coloured(N-1, k-j): yield (p,)+r
def tangent(Y):
    """Counter of (colour a, colour b, n1, n2): weight  s_a - s_b + n1 e + n2 f"""
    V = [(c, i, j) for c, lam in enumerate(Y) for i, r in enumerate(lam) for j in range(r)]   # box offset i*e+j*f
    T = Counter(); N = len(Y)
    for (c, i, j) in V:
        for a in range(N):
            T[(c, a, -i, -j)] += 1            # V^* W  (V box character e^{s_c} t1^-i t2^-j)
            T[(a, c, i+1, j+1)] += 1          # W^* V t1 t2
        for (d, p, q) in V:
            for s, u, v in ((-1, 0, 0), (1, 1, 0), (1, 0, 1), (-1, 1, 1)):
                T[(c, d, p-i+u, q-j+v)] += s
    T = Counter({x: n for x, n in T.items() if n})
    assert all(n > 0 for n in T.values()) and sum(T.values()) == 2*N*len(V)
    return V, T

def direct(N, k, y, SU=False, nodes=48, nd=18, rd=.2, nu=2):
    sg = 1/math.sqrt(4*math.pi*y)
    t, w = np.polynomial.hermite_e.hermegauss(nodes); t = t*sg; w = w/w.sum()
    g = np.array(list(itertools.combinations(range(nodes), N))).T          # x1<...<xN: no coincidence
    x = t[g]; M = np.prod(w[g], axis=0)
    for a in range(N):
        for b in range(a): M = M*(x[a]-x[b])**2
    M = M/M.sum()
    X = x-x.mean(axis=0) if SU else x
    # normal-ordered determinant, constants from orthogonality: N=2: e2+c;  N=3: e3+c e1
    def D(p):
        if N == 1: return p[0]
        if N == 2: return (p[0]**2-p[1])/2+c
        return (p[0]**3-3*p[0]*p[1]+2*p[2])/6+c*p[0]
    P = [sum(xx**j for xx in X).astype(complex) for j in range(1, N+1)]
    c = 0
    if N == 2: c = -(M*D(P)).sum()
    if N == 3: c = 0 if SU else -(M*D(P)*P[0]).sum()/(M*P[0]**2).sum()
    D0 = D(P); norm = (M*D0*D0).sum()
    data = [tangent(Y) for Y in coloured(N, k)]
    tot = 0
    for a in range(nd):
        d = rd*np.exp(2j*math.pi*(a+.3)/nd); e, f = 1+d, 1-d
        ins = 0; con = 0
        for V, T in data:
            E = [((X[q[0]]-X[q[1]])/1j+q[2]*e+q[3]*f, n) for q, n in T.items()]
            for b in range(nu*k*N+1):
                u = .5*np.exp(2j*math.pi*b/(nu*k*N+1)); m = np.sqrt(u)
                W = 1
                for (ee, n) in E:
                    W = W*((ee-1-1j*m)/ee)**n
                W = 2*W*M/u/(nu*k*N+1)
                sh = []
                for j in range(1, N+1):
                    s = 0
                    for (cc, i1, i2) in V:
                        H = X[cc]/1j+i1*e+i2*f
                        s = s-(H**j+(H+2)**j-(H+e)**j-(H+f)**j)
                    sh.append(P[j-1]+1j**j*s)
                ins += (W*D0*D(sh)).sum(); con += W.sum()
        tot += (ins/norm-con)/nd
    return tot.real, abs(tot.imag)

# ---- reduced route, U(N) ----
def Ufun(n, A, B, sg):
    """(5.3); compression determinant by Gauss-Hermite, u integral by the map u = tan"""
    t, w = np.polynomial.hermite_e.hermegauss(160); w = w/w.sum()
    H = np.zeros((n, len(t))); H[0] = 1
    if n > 1: H[1] = t
    for j in range(2, n): H[j] = t*H[j-1]/math.sqrt(j)*1-math.sqrt((j-1)/j)*H[j-2]
    C = A+B; rho = 1j*A*1j*B/(1j*C); K = 1600
    th = (np.arange(K)+.5)*math.pi/K-math.pi/2; uu = np.tan(th); s = 0
    for q, th_ in zip(uu, th):
        ph = 1-A*B/((q-t*sg)**2+C*C/4)
        s += (np.linalg.det((H*w*ph)@H.T)-1)/math.cos(th_)**2
    return s*math.pi/K/(2j*math.pi*rho)
def T(N, A, B, sg):
    C = A+B; s, w = np.polynomial.legendre.leggauss(400); L = 30; s = (s+1)*L/2; w = w*L/2
    def I(d):
        z = s*(d+sg*sg*s); term = np.ones_like(z*1j); tot = term.copy()
        for j in range(1, N+1): term = term*z/j; tot = tot+term
        return (w*np.exp(-C*s-(sg*s)**2)*tot).sum()
    if abs(A-B) < 1e-12:
        h = 1e-3; return 1-A*B*(I(A+h)-I(A-h)-(I(A+2*h)-I(A-2*h))/8)*2/(3*h)
    return 1-A*B*(I(A)-I(B))/(A-B)
def J(N, A, B, sg): return 1+Ufun(N+1, A, B, sg)-Ufun(N, A, B, sg)-2*T(N, A, B, sg)
def reduced(N, k, y):
    sg = 1/math.sqrt(4*math.pi*y); tot = 0
    for p in range(1, k+1):
        q = k//p
        if k % p or p > q: continue
        if p == q: tot += -2*J(N, p, p, sg)/p
        else:
            h = 1e-3
            F = lambda d: J(N, p*(1+d), q*(1-d), sg)
            dF = (8*(F(h)-F(-h))-(F(2*h)-F(-2*h)))/(12*h)
            tot += -2*(p+q)/k*F(0)+2*(q-p)/k*dF
    return complex(tot).real

if __name__ == "__main__":
    rows = [("U", 2, 1, 1., -0.610460731847), ("U", 2, 2, 1., -0.478640147544), ("U", 2, 3, 1., -0.024738859515),
            ("U", 3, 2, 1., -1.04162488039), ("SU", 2, 1, 1., -0.813947642463), ("SU", 2, 2, 1., -0.638186863392)]
    for g, N, k, y, spec in rows:
        d, im = direct(N, k, y, g == "SU", nodes=26 if N == 3 else 48)
        ok(f"{g}({N}) k={k} y={y} direct vs table spectral", d, spec, 3e-6 if N == 3 else 2e-8)
        if g == "U": ok(f"{g}({N}) k={k} y={y} reduced vs table spectral", reduced(N, k, y), spec, 2e-7)
    ok("U(6) k=6 y=0.8 reduced vs table", reduced(6, 6, .8), -1.25094530120, 1e-6)
    if bad: print("FAILED", bad); sys.exit(1)
    print("all table rows reproduced")
