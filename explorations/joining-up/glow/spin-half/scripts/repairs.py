"""Our own checks of the repairs in ../REFEREE.md, before they went into PROOF.md.  Written without the referee's code.
1. A local operator that makes one Dirac pair, with 0 or 1 relative derivatives, makes only J <= 2: all 16 gamma products, free indices.
2. A_a A_b and F_ab F_cd make only J <= 2 for two massive spin-1 particles; F_ab F_cd for two photons.
3. Massive spin 1: a and b exactly, by algebra.   4. Tuned case: F2 R2 + F0 R0 = 0, by algebra.
Run: OMP_NUM_THREADS=1 python repairs.py   (a few seconds)"""
import itertools, numpy as np, sympy as sp
import dirac as D
from wigner import dJ
# 1
w = 1.8; n = D.DIRS.astype(complex); q, r, ub, v = D.spinors(n, w, 1.); K = q-r
G = [np.eye(4)]
for k in range(1, 5):
    for c in itertools.combinations(range(4), k): G.append(np.linalg.multi_dot([D.gU[i] for i in c]) if k > 1 else D.gU[c[0]])
print(f"1. {len(G)} gamma products; largest J >= 3 share for any of them and any index")
def share(f):                                                  # f[n, 4 components]
    low = np.einsum('knc,n,nc->k', D.BF.conj(), D.W, f); return np.sqrt(max(np.sum(D.W[:, None]*np.abs(f-np.einsum('k,knc->nc', low, D.BF))**2), 0)/np.sum(D.W[:, None]*np.abs(f)**2))
for nd in (0, 1, 2):
    m = 0
    for g in G:
        base = D.comps(np.einsum('nai,ij,njb->nab', ub, g, v))
        for ix in itertools.combinations_with_replacement(range(1, 4), nd):
            f = base*np.prod([K[:, i] for i in ix], axis=0)[:, None] if nd else base
            if np.abs(f).max() > 1e-9: m = max(m, share(f))
    print(f"   {nd} derivatives of one field relative to the other: {m:.0e}")
# 2.  helicity states, a direction in the x-z plane; tensors projected on J_z = M with the circular basis
x, wg = np.polynomial.legendre.leggauss(40); th = np.arccos(x)
U = np.array([[1, 0, 0, 0], [0, 2**-.5, 1j*2**-.5, 0], [0, 2**-.5, -1j*2**-.5, 0], [0, 0, 0, 1]]); wt = np.array([0, 1, -1, 0])
print("2. J >= 3 share, spin 1")
for m, hel in ((1., (1, 0, -1)), (0., (1, -1))):
    w = 1.7; k = np.sqrt(w*w-m*m); fields = []
    for a in th:
        nn = np.array([np.sin(a), 0, np.cos(a)]); e1 = np.array([np.cos(a), 0, -np.sin(a)]); e2 = np.array([0, 1., 0]); out = []
        for sg in (1, -1):
            kk = np.r_[w, sg*k*nn]; e = np.array([np.r_[0, (e1-1j*h*e2)/2**.5] if h else np.r_[k, sg*w*nn]/m for h in hel])
            F = np.einsum('a,hb->hab', kk, e); out.append((np.einsum('ia,ha->hi', U, e), np.einsum('ia,jb,hab->hij', U, U, F-F.transpose(0, 2, 1))))
        fields.append(out)
    Am = [np.array([f[s][0] for f in fields]) for s in (0, 1)]; Fm = [np.array([f[s][1] for f in fields]) for s in (0, 1)]
    for name, X, wts in (("A A", np.einsum('tgi,thj->ghijt', *Am), 2), ("F F", np.einsum('tgij,thkl->ghijklt', *Fm), 4)):
        if name == "A A" and not m: continue
        hi = tot = 0
        for ix in np.ndindex(X.shape[:-1]):
            f = X[ix]; M = sum(wt[i] for i in ix[2:]); L = hel[ix[0]]+hel[ix[1]]; rest = f.copy()
            for J in range(3): d = dJ(J, M, L, th); rest = rest-(2*J+1)/2*np.sum(wg*f*d)*d
            hi += np.sum(wg*np.abs(rest)**2); tot += np.sum(wg*np.abs(f)**2)
        print(f"   {'massive' if m else 'light  '} {name}: {np.sqrt(hi/tot):.0e}")
# 3
X = sp.symbols('x', positive=True); eta = sp.diag(1, -1, -1, -1); R4 = range(4)
l = [sp.Integer(1), 0, 0, 0]; pz = sp.sqrt(X+X**2/4); qv = [1+X/2, 0, 0, pz]      # inner line at rest, q = l + p, p^2 = -x, q^2 = 1
lo = lambda k: [eta[i, i]*k[i] for i in R4]; qd, ld = lo(qv), lo([-t for t in l])
f = lambda k, a, z, c: k[a]*eta[z, c]-k[z]*eta[a, c]
def T(a, b, c, d):
    t = sum(eta[z, z]*(f(qd, a, z, c)*f(ld, b, z, d)+f(qd, b, z, c)*f(ld, a, z, d)) for z in R4)
    FF = sum(eta[z, z]*eta[y, y]*f(qd, z, y, c)*f(ld, z, y, d) for z in R4 for y in R4)
    return sp.expand(t-eta[a, b]*FF/2+eta[a, c]*eta[b, d]+eta[a, d]*eta[b, c]-eta[a, b]*eta[c, d])
Tt = {i: T(*i) for i in itertools.product(R4, repeat=4)}; tr = {(c, d): sum(eta[a, a]*Tt[a, a, c, d] for a in R4) for c in R4 for d in R4}
S = [[-eta[a, b]+qv[a]*qv[b] for b in R4] for a in R4]
def C(d, e):
    c2 = sum(S[c][g]*eta[a, a]*eta[b, b]*Tt[a, b, c, d]*Tt[a, b, g, e] for a in R4 for b in R4 for c in R4 for g in R4 if S[c][g] != 0); c0 = sum(S[c][g]*tr[c, d]*tr[g, e] for c in R4 for g in R4)
    return sp.simplify(c2-c0/3), sp.simplify(-c0/6)
xx, zz, xz = C(1, 1), C(3, 3), C(1, 3); a = xx; b = [sp.factor(zz[i]-xx[i]) for i in (0, 1)]; h = X+X**2/4
print("3. a:", a, " b:", b, " off-diagonal:", xz)
print("   minus the formulas in PROOF.md:", [sp.simplify(t) for t in (a[0]-(X**2-2*X+sp.Rational(8, 3)), a[1]+sp.Rational(2, 3), b[0]+h*sp.Rational(10, 3), b[1]+h*sp.Rational(2, 3), a[0]*b[1]-a[1]*b[0]+sp.Rational(2, 3)*h*(X**2-2*X+6))])
# 4
s, m, F2 = sp.symbols('s m F2'); print("4. F2 R2 + F0 R0 in the tuned case:", sp.simplify(F2*(s-4*m**2)*(8*m**2+3*s)/6-F2*(8*m**2+3*s)/(4*m**2)*2*m**2*(s-4*m**2)/3))
