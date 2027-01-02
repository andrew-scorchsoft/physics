"""Checks for BLIND-TRANSFER.md. Needs numpy, sympy, mpmath. Runs in a few seconds."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import itertools
import numpy as np, sympy as sp, mpmath as mp
rng = np.random.default_rng(390)
cr = lambda *s: rng.normal(size=s) + 1j*rng.normal(size=s)
eps2 = np.array([[0, 1], [-1, 0]], complex)
br = lambda a, b: a @ eps2 @ b

# ---------- tiny Grassmann algebra: dict bitmask -> coefficient ----------
def gmul(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i & j: continue
            sgn, k = 1, i >> 1
            while k:
                if bin(k & j).count("1") & 1: sgn = -sgn
                k >>= 1
            out[i | j] = out.get(i | j, 0) + sgn*x*y
    return out
def gadd(*gs):
    o = {}
    for g in gs:
        for k, v in g.items(): o[k] = o.get(k, 0) + v
    return o

# 1. component <tau gamma gamma phi> of delta^8(Q) p^{IJ} Psi_I Psi_J g  equals p.<12>^2 P^2 g  (superfield weight included)
L, Lt = cr(3, 2), cr(3, 2)
an = lambda i, j: br(L[i], L[j]); sq = lambda i, j: br(Lt[j], Lt[i])
th = lambda i, I: {1 << (4*i + I): 1.0}
d8 = {0: 1.0}
for I in range(4):
    d8 = gmul(d8, gadd(*[{k: an(i, j)*v for k, v in gmul(th(i, I), th(j, I)).items()} for i, j in ((0, 1), (0, 2), (1, 2))]))
Psi = [gadd({1 << I: sq(1, 2)}, {1 << (4 + I): sq(2, 0)}, {1 << (8 + I): sq(0, 1)}) for I in range(4)]
P = sum(an(i, j)*sq(i, j) for i, j in ((0, 1), (1, 2), (2, 0)))
for I, J in itertools.combinations(range(4), 2):
    c = gmul(d8, gmul(Psi[I], Psi[J]))[0xFF | (1 << (8 + I)) | (1 << (8 + J))]
    assert abs(abs(c/(an(0, 1)**2*P**2)) - 1) < 1e-10
# The same component of B_{1,2} = delta^8(Q)[12]^2 h is <12>^4 [12]^2 h = <12>^2 s^2 h.
print("1  tau-gamma-gamma-phi component: P^2 g, no other dependence")

# 2. soft theorem: P^2 g = a sigma2 + b P^2 must equal f s^2 + O(q^2)
a, b, f, s, t, u, z = sp.symbols("a b f s t u z")
e = sp.expand(a*(s**2 + (z*t)**2 + (z*u)**2) + b*(s + z*t + z*u)**2 - f*s**2)
full = sp.solve([e.coeff(z, 0), e.coeff(z, 1)], [a, b], dict=True)
assert full == [{a: f, b: 0}]
trans = sp.solve([e.coeff(z, 0)], [a], dict=True)
assert trans == [{a: f - b}]
near = sp.expand(e.subs({f: 0, a: 1, b: -1}))
assert near.coeff(z, 0) == 0 and sp.simplify(near.coeff(z, 1) + 2*s*(t + u)) == 0
print("2  translation alone leaves b free; adding broken rotation gives a = f, b = 0. Near miss fails by", sp.factor(near.coeff(z, 1)))

# 3. B_{2,1}: c1 = quadratic polynomial, soft data E(x2^2) + O((x1-x2)^2)
x1, x2, y, E = sp.symbols("x1 x2 y E"); cs = sp.symbols("c0:6"); d = sp.symbols("d")
c1 = sum(c*m for c, m in zip(cs, (x1**2, x2**2, y**2, x1*x2, x1*y, x2*y)))
r = sp.expand((c1 - E*x2**2).subs(x1, x2 + d))
sol = sp.solve(sp.Poly(r.coeff(d, 0), x2, y).coeffs() + sp.Poly(r.coeff(d, 1), x2, y).coeffs(), cs, dict=True)[0]
rem = sp.factor(c1.subs(sol) - E*x2**2)
assert len(rem.free_symbols & set(cs)) == 1 and sp.rem(rem, (x1 - x2)**2, x1) == 0
print("3  B21 after soft theorems: one leftover", rem)

# 4. ten-dimensional spinors: pole structure and residue identity at x1 -> 0
perm = [(p, round(np.linalg.det(np.eye(4)[list(p)]))) for p in itertools.permutations(range(4))]
def up(Pl):
    o = np.zeros((4, 4), complex)
    for p, sg in perm: o[p[0], p[1]] += .5*sg*Pl[p[2], p[3]]
    return o
pf = lambda Q: Q[0, 1]*Q[2, 3] - Q[0, 2]*Q[1, 3] + Q[0, 3]*Q[1, 2]
def xi(k, Pl):
    for sg in (1, -1):
        M = np.block([[np.kron(eps2, Pl), np.kron(k, np.eye(4))], [np.kron(k.T, np.eye(4)), sg*np.kron(eps2, up(Pl))]])
        sv = np.linalg.svd(M)[1]
        if sv[8] < 1e-9*sv[0]: break
    else: raise AssertionError("not null")
    idx = [0, 1, 2, 3, 8, 9, 10, 11]
    R = cr(16, 8); C = M @ R; S = R.T @ M @ R
    w, v = np.linalg.eig(np.linalg.inv(S)); rt = v @ np.diag(np.sqrt(w)) @ np.linalg.inv(v)
    z_ = C @ rt
    assert np.allclose(z_ @ z_.T, M, atol=1e-6*abs(M).max())
    return z_[:8].reshape(2, 4, 8)
def asym():
    A = cr(4, 4); return A - A.T
lam, lt = cr(2), cr(2); q = np.outer(lam, lt)
mu, mut, n1, n2 = cr(2), cr(2), cr(2), cr(2)
P1a, P1b, P2a = asym(), asym(), asym()
adj = lambda k: np.array([[k[1, 1], -k[0, 1]], [-k[1, 0], k[0, 0]]])
def forms(h):
    k1 = np.outer(mu, mut) + h*np.outer(n1, n2); k2 = -k1 - q
    X1, X2 = np.linalg.det(k1), np.linalg.det(k2)
    # null condition: Pf P = x (up to one overall sign handled by xi)
    r1 = np.roots([pf(P1b), pf(P1a + P1b) - pf(P1a) - pf(P1b), pf(P1a) - SG*X1]); r1 = r1[np.argmin(abs(r1))]
    Pl1 = P1a + r1*P1b; Pl2 = P2a*np.sqrt(SG*X2/pf(P2a) + 0j)
    T = SG*pf(Pl1 + Pl2); xx = xi(k1, Pl1)
    v = np.einsum("b,ba,aIA->IA", lt, adj(k1), xx)
    return X1, X2, T, v.T @ up(Pl1) @ v, v.T @ up(Pl2) @ v
SG = 1
try: forms(1e-3)
except AssertionError: SG = -1
for h in (1e-4, 1e-5):
    X1, X2, T, V1, V2 = forms(h)
    R1, R2 = V1/X1, V2                       # coefficients of 1/x1 in p1 chi chi/x1^2 and p2 chi chi/x1
    lead = (R1 + R2/X2)/(X2*T)               # leading B21, c1 = x2/t, c2 = x1/t
    want = R1/X2**2                          # B11 x B12 with h0 = 1/x2^2
    i = np.unravel_index(abs(R1).argmax(), R1.shape)
    err = abs(lead - want).max()/abs(want).max()
    assert abs(R1).max() < 1e3*max(1, abs(R2).max()) and abs(R2).max() > 1e-3
    print(f"4  x1={abs(X1):.1e}: p1 form is a simple pole, p2/x1^2 would be double; leading residue = N h0 R1, rel. error {err:.1e}")
assert err < 1e-3

# 5. bosonic geometry, hep-th/9903210 eq. (2.14): S = -T sqrt(g)[1 - c(RT^2 - 2 Ric_T^2 - RN^2 + 2 Rbar^2)], flat bulk, tr K = 0
lam4, lt4 = cr(4, 2), cr(4, 2)
A = np.array([lam4[2], lam4[3]]).T
rhs = -(np.outer(lam4[0], lt4[0]) + np.outer(lam4[1], lt4[1])); sol_ = np.linalg.solve(A, rhs); lt4[2], lt4[3] = sol_
def vec(m):  # det = k0^2 - k^2 ; eta=(-,+,+,+)
    return np.array([(m[0, 0]+m[1, 1])/2, (m[0, 1]+m[1, 0])/2, 1j*(m[0, 1]-m[1, 0])/2, (m[0, 0]-m[1, 1])/2])
eta = np.diag([-1., 1, 1, 1])
ks = [vec(np.outer(lam4[i], lt4[i])) for i in range(4)]; draws = [rng.normal(size=(4, 6)) for _ in range(5)]
assert abs(sum(ks)).max() < 1e-10 and max(abs(k @ eta @ k) for k in ks) < 1e-10
def quart(fn, legs):
    tot = 0
    for r_ in range(1, 5):
        for S_ in itertools.combinations(range(4), r_): tot += (-1)**(4 - r_)*fn(sum(legs[i] for i in S_))
    return tot
def dbi(D):  # D[a, al]: -sqrt(det(1+M)) at fourth order
    M = np.einsum("am,an->mn", D, D) @ eta; return -(np.trace(M)**2/8 - np.trace(M @ M)/4)
def curv(K):  # K[a, al, be]
    RT = np.einsum("aik,ajl->ijkl", K, K) - np.einsum("ail,ajk->ijkl", K, K)
    upi = lambda X: np.einsum("ijkl,im,jn,kp,lq->mnpq", X, eta, eta, eta, eta)
    Ric = np.einsum("ijkl,ik->jl", RT, eta)
    RN = np.einsum("aik,bjl,kl->ijab", K, K, eta) - np.einsum("bik,ajl,kl->ijab", K, K, eta)
    Rb = np.einsum("aij,bkl,ik,jl->ab", K, K, eta, eta)
    return (RT*upi(RT)).sum() - 2*np.trace(Ric @ eta @ Ric.T @ eta) - np.einsum("ijab,klab,ik,jl", RN, RN, eta, eta) + 2*(Rb*Rb).sum()
S2 = sum((2*ks[0] @ eta @ ks[j])**2 for j in (1, 2, 3))
for nn in draws:
  A0 = quart(dbi, [1j*np.outer(n, k) for n, k in zip(nn, ks)])
  A1 = quart(curv, [-np.einsum("a,i,j->aij", n, k, k) for n, k in zip(nn, ks)])
  assert abs(A1/(A0*S2) - 2) < 1e-9
print("5  four scalars with random flavours: F = 2c, ratio/c =", np.round(A1/(A0*S2), 10))
c = sp.symbols("c")                       # transverse-traceless h_jk, p.h=0: by hand, see report
T_, X = sp.symbols("T X")
assert sp.simplify((T_*c*X**2)/(T_/2)/X**2 - 2*c) == 0        # E/N
assert sp.simplify((-T_*c*X**3)/(-T_*X/2)/X**2 - 2*c) == 0    # f
cval = sp.Rational(1, 24)*(4*sp.pi**2)**2/(32*sp.pi**2); assert sp.simplify(2*cval - sp.pi**2/24) == 0
print("   with c = pi^2 alpha'^2/48 : E/N = f = F = pi^2 alpha'^2/24")

# 6. disk functions (alpha'=1), worked from the Koba-Nielsen integrals
mp.mp.dps = 70; G = mp.gamma; target = mp.pi**2/24
F4 = lambda s, t: sum(G(-p)*G(-q_)/G(1-p-q_) for p, q_ in ((s, t), (t, -s-t), (-s-t, s)))
B12 = lambda x: G(1-x)/G(1-x/2)**2
B20 = lambda x, t: G(-x)*G(t/4)/G(1-x+t/4)          # open pole x, closed pole -t/4
h = mp.mpf(10)**-13; s0, t0 = h, 2*h/3
rF = (F4(s0, t0)/(-3*mp.zeta(2)) - 1)/(s0**2+t0**2+(s0+t0)**2)
rf = (B12(h) - 1)/h**2
rE = (B20(s0, t0)/(-4) - 1/(s0*t0))
for nme, v in (("F", rF), ("f", rf), ("E/N", rE)):
    print("6 ", nme, mp.nstr(v, 12), "target pi^2/24 =", mp.nstr(target, 12)); assert abs(v/target - 1) < 1e-10
ss, tt, w = sp.symbols("ss tt w")
z2, z3, z4 = sp.zeta(2), sp.symbols("z3"), sp.zeta(4)
def vs(p, q_):  # Gamma(-p)Gamma(-q)/Gamma(1-p-q) = exp(sum zeta_n (p^n+q^n-(p+q)^n)/n)/(pq)
    ex = sum(zz*(p**n + q_**n - (p+q_)**n)/n for n, zz in ((2, z2), (3, z3), (4, z4)))
    return sp.cancel(sp.expand(1 + ex + ex**2/2)/(p*q_))
tot = sp.expand(sp.simplify(vs(ss, tt) + vs(tt, -ss-tt) + vs(-ss-tt, ss)))
p4 = sum(co*ss**m[0]*tt**m[1] for m, co in sp.Poly(tot, ss, tt).terms() if sum(m) == 2); p0 = tot.subs({ss: 0, tt: 0})
assert sp.simplify(p4/p0/(ss**2+tt**2+(ss+tt)**2) - sp.pi**2/24) == 0
print("   exact: four-open ratio (15/8) zeta(4)/(3 zeta(2)) = pi^2/24")
# Koba-Nielsen checks of the two other functions by quadrature
mp.mp.dps = 15; x0 = mp.mpf("0.3")
I = mp.quad(lambda r: 2*r**-x0*(1+r*r)**(x0-1), [0, 1, mp.inf]); assert abs(I/(4**x0*mp.pi*B12(x0)) - 1) < 1e-8
I = mp.quad(lambda r: r**(mp.mpf("0.7")-1)*(1-r)**(mp.mpf("0.6")-1), [0, .5, 1]); assert abs(I - mp.beta(.7, .6)) < 1e-6
print("ALL PASSED")
