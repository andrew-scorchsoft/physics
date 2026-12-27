"""Two-kick pairs for ANY mix of spin 2 and spin 0 (PROOF.md section 5).

A minimally coupled scalar of mass m = 1.  X_{ab}(n): amplitude for kicks p1 (indices a) and p2 (indices b) to make a pair
back to back along n, in the pair's rest frame.  Written before its author saw ../referee-gap-code, with which it shares no code.  We build the two pole diagrams with full 4 x 4 tensors, remove pair spins
0 to 3 component by component, and contract with F1 and F2.
 1. After the removal X is conserved, and terms that depend on conventions have gone.
 2. The double pole at d1 = 0 has size A(Q1) A(Q2), A = T.F.T for a particle and its twin at rest: their static pull.
 3. The contraction is not zero for real pairs, for a wide scan of mixes and kicks.
 4. Nor is it for the tuned mix with A = 0, where there is no double pole.
    f2 and f0 here are strengths relative to Einstein's, as in PROOF.md.
Run: OMP_NUM_THREADS=1 python mix.py    (about 10 s)
"""
import numpy as np
from scipy.special import sph_harm_y
rng = np.random.default_rng(11)
eta = np.diag([-1., 1, 1, 1]); dot = lambda a, b: a @ eta @ b
x, wx = np.polynomial.legendre.leggauss(60); NP = 24; ph = 2*np.pi*np.arange(NP)/NP
C, PH = [a.ravel() for a in np.meshgrid(x, ph, indexing='ij')]; W = (wx[:, None]*np.ones(NP)*2*np.pi/NP).ravel()
S = np.sqrt(1-C*C); DIRS = np.stack([S*np.cos(PH), S*np.sin(PH), C], 1)
Y = np.array([sph_harm_y(J, M, np.arccos(C), PH) for J in range(4) for M in range(-J, J+1)])
def T(a, b):
    """upper-index vertex, line a in, line b out (b - a = kick), kept off shell: a_m b_n + b_m a_n - eta (a.b + 1)"""
    o = np.einsum('ni,nj->nij', a, b)
    return o+o.transpose(0, 2, 1)-np.linalg.inv(eta)*(np.einsum('ni,ij,nj->n', a, eta, b)+1)[:, None, None]
def poles(n, w, p1, p2, coef=0.):
    """pole diagrams for directions n (may be complex); returns X[n,4,4,4,4], d1, d2"""
    q = np.sqrt(w*w-1); N = len(n); e = np.full((N, 1), w)
    q1, q2 = np.hstack([e, q*n]), np.hstack([e, -q*n])
    out = 0; ds = []
    for qa, qb in ((q1, q2), (q2, q1)):           # p1 lands on the qa end, p2 on the qb end
        r = qa-p1                                  # line between the kicks
        d = 1+np.einsum('ni,ij,nj->n', r, eta, r); ds.append(d)
        V, U = T(r, qa), T(-qb, r)
        V = V+coef*(dot(p1, p1)*np.linalg.inv(eta)-np.outer(p1, p1)); U = U+coef*(dot(p2, p2)*np.linalg.inv(eta)-np.outer(p2, p2))
        out = out+np.einsum('nij,nkl->nijkl', V, U)/d[:, None, None, None, None]
    return out, ds[0], ds[1]
def low(X):
    """coefficients of pair spins 0..3"""
    return np.einsum('an,n,nijkl->aijkl', Y.conj(), W, X)
def form(p, f2, f0):
    """F/(8 pi G/p^2) as a function of two upper-index tensors: f2 (A.B - trA trB/3) - f0/6 trA trB, on the space at right angles to p"""
    th = eta-np.outer(eta@p, eta@p)/dot(p, p)
    I = (np.einsum('ik,jl->ijkl', th, th)+np.einsum('il,jk->ijkl', th, th))/2; tt = np.einsum('ij,kl->ijkl', th, th)
    return f2*(I-tt/3)-f0/6*tt
def kicks(w, w1, k): return np.array([w1, 0, 0, k]), np.array([2*w-w1, 0, 0, -k])
def trace(X, F1, F2): return np.einsum('nijkl,ijab,klcd,nabcd->n', X, F1, F2, X, optimize=True)
def A(p, f2, f0, coef=0.):
    """static pull of a particle on its twin at rest: T.F.T with T = 2RR + (1/2+coef) p^2 theta, R^2 = -(1+p^2/4)"""
    Q2 = dot(p, p); R2 = -(1+Q2/4); tr = 2*R2+3*(.5+coef)*Q2
    return f2*8/3*R2**2-f0/6*tr**2
def Yc(n):
    """spherical harmonics J <= 3 at complex unit vectors, by fitting degree-3 polynomials exactly"""
    mon = lambda v: np.stack([v[:, 0]**a*v[:, 1]**b*v[:, 2]**c for a in range(4) for b in range(4-a) for c in range(4-a-b)], 1)
    sol = np.linalg.lstsq(mon(DIRS), Y.T, rcond=None)[0]; return (mon(n)@sol).T
# 1
w = 1.7; p1, p2 = kicks(w, 1.2, 2.6); X, d1, d2 = poles(DIRS, w, p1, p2); c = low(X); Xh = X-np.einsum('an,aijkl->nijkl', Y, c).real
div = lambda Z: np.abs(np.einsum('nijkl,i->njkl', Z, eta@p1)).max()/np.abs(Z).max()
X2, _, _ = poles(DIRS, w, p1, p2, .3)
print(f"1. conservation p1.X: before removing low spins {div(X):.1e}, after {div(Xh):.1e}")
# 2
print("2. double pole at d1 = 0 (complex direction), against A(Q1) A(Q2):")
for t in range(4):
    f2, f0 = rng.uniform(-4, 4, 2); w = rng.uniform(1.1, 3); w1 = rng.uniform(.5, 1.5)*w; k = max(w1, 2*w-w1)*rng.uniform(1.05, 1.6); co = rng.uniform(-.3, .3) if t > 1 else 0.
    p1, p2 = kicks(w, w1, k); X, _, _ = poles(DIRS, w, p1, p2, co); c = low(X)
    q = np.sqrt(w*w-1); c0 = (dot(p1, p1)+2*w*w1)/(2*q*k); v = []
    for e in (1e-3, 1e-4):
        cc = c0*(1+e); a = rng.uniform(0, 6.28); s = np.sqrt(complex(1-cc*cc)); n = np.array([[s*np.cos(a), s*np.sin(a), cc]])
        Z, D1, _ = poles(n, w, p1, p2, co); Z = Z-np.einsum('an,aijkl->nijkl', Yc(n), c)
        v.append((trace(Z, form(p1, f2, f0), form(p2, f2, f0))*D1**2)[0])
    lim = (10*v[1]-v[0])/9
    print(f"   f2={f2:5.2f} f0={f0:5.2f} pole {lim.real:12.4f} (imag {abs(lim.imag):.0e})   A1 A2 {A(p1,f2,f0,co)*A(p2,f2,f0,co):12.4f}")
# 3
worst = 9e9; frac = []
for t in range(150):
    w = 1+10**rng.uniform(-2, .7); w1 = rng.uniform(.3, 1.7)*w; k = max(w1, 2*w-w1)*(1+10**rng.uniform(-3, 0))
    p1, p2 = kicks(w, w1, k); X, _, _ = poles(DIRS, w, p1, p2); Xh = X-np.einsum('an,aijkl->nijkl', Y, low(X)).real
    Ein = np.sum(W*np.abs(trace(Xh, form(p1, 1, 1), form(p2, 1, 1))))
    for _ in range(4):
        g = rng.uniform(-6, 6, 2); gg = [(a, 4*a-3) for a in g]         # both kicks obey (2/3) f2 - (1/6) f0 = 1/2
        v = np.sum(W*np.abs(trace(Xh, form(p1, *gg[0]), form(p2, *gg[1])))); worst = min(worst, v/Ein)
print(f"3. integral of |Tr(F1 X F2 X+)| over directions, spins 4 and up, 600 random mixes: least value / Einstein's = {worst:.2e} (must be > 0)")
# 4
def tuned(p, f2):
    Q2 = dot(p, p); return f2, 16*f2*(1+Q2/4)**2/(2*(1+Q2/4)-1.5*Q2)**2
out = []
for t in range(40):
    w = 1+10**rng.uniform(-1.5, .7); w1 = rng.uniform(.3, 1.7)*w; k = max(w1, 2*w-w1)*(1+10**rng.uniform(-3, 0))
    p1, p2 = kicks(w, w1, k); X, _, _ = poles(DIRS, w, p1, p2); Xh = X-np.einsum('an,aijkl->nijkl', Y, low(X)).real
    assert abs(A(p1, *tuned(p1, 1.))) < 1e-9
    out.append(np.sum(W*np.abs(trace(Xh, form(p1, *tuned(p1, 1.)), form(p2, *tuned(p2, 1.)))))/np.sum(W*np.abs(trace(Xh, form(p1, 1, 1), form(p2, 1, 1)))))
print(f"4. tuned mix with no pull between twins: least value / Einstein's over 40 settings = {min(out):.2e} (NUMERICAL: not zero)")
