"""Checks for INDEX-EXACT.md. Everything here is arithmetic, geometry or algebra.
None of it tests the physical identification of an index with a local action."""
import itertools, math, random
from fractions import Fraction as Fr
import numpy as np, sympy as sp
from scipy.integrate import quad

sig = lambda k: sum(Fr(1, d) for d in range(1, k+1) if k % d == 0)
def prod_eta(c, N):                       # prod (1-q^n)^(-c), any integer c
    s = [Fr(1)] + [Fr(0)]*N
    for n in range(1, N+1):               # n s_n = c sum sigma_1 s
        s[n] = Fr(c, n)*sum(sum(d for d in range(1, j+1) if j % d == 0)*s[n-j] for j in range(1, n+1))
    return s
def exp_w(c, w, N):                       # exp(c sum w_k q^k)
    s = [Fr(1)] + [Fr(0)]*N
    for n in range(1, N+1): s[n] = Fr(c, n)*sum(j*w[j]*s[n-j] for j in range(1, n+1))
    return s

# 1. K3 normalisation from BBG (2.9)-(2.13), (3.1)-(3.4)
pi = sp.pi; y, x = sp.symbols('y x', positive=True)
trRR = 384*pi**2                          # (2.11): (1/48)(1/8pi^2) int tr R^R = 1
trRsR = -sp.Rational(1, 2)*32*pi**2*24    # (2.13), tr = -1/2 R_{abmn}^2
assert trRR == -trRsR                     # K3 is (anti)self-dual: consistent
even, odd = trRsR/(32*pi**2), trRR/(32*pi**2)     # coefficients of log|eta|^2, log(eta/etabar)
assert (even, odd) == (-12, 12)           # e^{i * (-i)(..)}: odd part enters with |12|, sign = orientation
# orientation with -: -12 log(eta etabar) -12 log(eta/etabar) = -24 log eta
T3 = y/(2*pi)**3                          # alpha'=1
assert sp.simplify(T3*(4*pi**2)**2/24*24 - 2*pi*y) == 0   # (2.14): disk shift = one D(-1) action = q^-1
assert exp_w(24, [0]+[sig(k) for k in range(1, 9)], 8) == prod_eta(24, 8)
assert prod_eta(24, 2)[1:] == [24, 324] and 288+24*Fr(3, 2) == 324
print('1 K3: even -12 log|eta|^2, odd -/+12 log(eta/etabar), disk q^-1, charged eta^-24: ok')

# 2. T^6 divisor: Hodge numbers, c-hat, decomposition SSY (2.12),(3.8)
D3 = 6; chi = D3; b1 = 6; b2 = chi-2+2*b1; chiO = Fr(D3+chi, 12); pg = chiO-1+b1//2; h11 = b2-2*pg
assert (b2, pg, h11, 4*chiO-chi, b2-15) == (16, 3, 10, -2, 1)
N = 40
def chat():
    # -theta1^2/eta^6 = (y-2+1/y) prod (1-yq^n)^2(1-q^n/y)^2/(1-q^n)^4
    M = 10; P = {(0, 1): 1, (0, 0): -2, (0, -1): 1}
    def mul(A, n, l):
        B = dict(A)
        for (a, b), v in A.items():
            if a+n <= M: B[a+n, b+l] = B.get((a+n, b+l), 0)-v
        return B
    for n in range(1, M+1):
        for l in (1, 1, -1, -1): P = mul(P, n, l)
        for _ in range(4):
            for a in range(n, M+1):
                for b in range(-2*M-3, 2*M+4):
                    if (a-n, b) in P: P[a, b] = P.get((a, b), 0)+P[a-n, b]
    c = {}
    for (a, b), v in P.items():
        if v: assert c.setdefault(4*a-b*b, v) == v
    return c
c = chat()
assert [c[i] for i in (-1, 0, 3, 4, 7, 8)] == [1, -2, 8, -12, 39, -56]
e6 = prod_eta(6, 9)
th = [sum(1 for m in range(-9, 10) if m*m+m == n) for n in range(10)]
for n in range(10): assert c[4*n] == -sum(e6[j]*th[n-j] for j in range(n+1))
assert exp_w(6, [0]+[sig(k) for k in range(1, 10)], 9) == e6
pred = {w: -2*(18+6*w+1) for w in (Fr(1), Fr(3, 2), Fr(2))}
assert pred == {1: -50, Fr(3, 2): -56, 2: -62} and c[8] == -56
print('2 T6: h20=3 h11=10 b2=16; -theta1^2/eta^6 = lattice x eta^-6; charge two needs w=3/2 (index -56; w=1,2 give -50,-62): ok')

# 3. BBG density (2.14) = const (c2(T)-c2(N)) pointwise, Ricci-flat Kahler ambient, curved S
rng = np.random.default_rng(1); eps = np.zeros((4,)*4)
for p in itertools.permutations(range(4)): eps[p] = np.linalg.det(np.eye(4)[list(p)])
def kR(n):
    a = rng.normal(size=(n,)*4)+1j*rng.normal(size=(n,)*4)
    a = a+a.transpose(2, 1, 0, 3); a = a+a.transpose(0, 3, 2, 1); a = a+a.transpose(1, 0, 3, 2).conj()
    d = np.eye(n); r = np.einsum('ijkk->ij', a); s = np.trace(r)
    t = lambda m: sum(np.einsum(q, m, d) for q in ('ij,kl->ijkl', 'kl,ij->ijkl', 'il,kj->ijkl', 'kj,il->ijkl'))
    a = a-t(r)/(n+2)+s/(n+2)/(2*n+2)*t(d)
    assert abs(np.einsum('ijkk->ij', a)).max() < 1e-11
    return a
def real(a):
    n = len(a); E = np.zeros((2*n, n), complex)
    for i in range(n): E[2*i, i] = 1; E[2*i+1, i] = 1j
    w = np.einsum('Ai,Bj->ABij', E, E.conj()); w = w-w.transpose(1, 0, 2, 3)
    return np.einsum('ABij,CDkl,ijkl->ABCD', w, w, a).real
def omega(hs):
    P = np.array([[1, 1j, 0, 0], [0, 0, 1, 1j]]); o = []
    for h in hs: Q = P.T@np.asarray(h, complex)@P; o += [Q.real, Q.imag]
    return np.array(o)
def dens(R, O):
    t, n = slice(0, 4), slice(4, None); es = np.einsum
    RT = R[t, t, t, t]+es('apr,aqs->pqrs', O, O)-es('aps,aqr->pqrs', O, O)
    RN = R[t, t, n, n]+es('apr,bqr->pqab', O, O)-es('bpr,aqr->pqab', O, O)
    Ric = es('pqpr->qr', RT); Rb = es('papb->ab', R[t, n, t, n])+es('apq,bpq->ab', O, O)
    C = (RT**2).sum()-2*(Ric**2).sum()-(RN**2).sum()+2*(Rb**2).sum()
    Eu = (RT**2).sum()-4*(Ric**2).sum()+np.trace(Ric)**2
    return C, es('pqrs,pqab,rsab->', eps, RT, RT)-es('pqrs,pqab,rsab->', eps, RN, RN), Eu
for n in (3, 4):
    for _ in range(4):
        R = real(kR(n)); m = rng.normal(size=(n-2, 2, 2))+1j*rng.normal(size=(n-2, 2, 2))
        O = omega(m+m.transpose(0, 2, 1))
        for RR, OO in ((R, 0*O), (0*R, O), (R, O)):
            C, d, Eu = dens(RR, OO)
            assert abs(C/d+.5) < 1e-8 and (n == 4 or abs(C/Eu-1) < 1e-8)
O = omega([[[1, 0], [0, 0]], [[0, 0], [0, 1.7]]]); C, d, Eu = dens(np.zeros((8,)*4), O)
assert abs(C) < 1e-12 and abs(d) < 1e-12 and Eu > 1
print('3 BBG density = topological density c2(T)-c2(N) with ambient curvature and Omega, n=3,4; product: C=0, Euler>0: ok')

# 4. Pure-Omega and mixed integrals are separately metric dependent: quadric z^2=1, Kahler potential |z|^2 + e |z|^-4
I3 = np.eye(3)
def R1(z):
    u = np.vdot(z, z).real; zb = z.conj(); es = np.einsum
    s = es('ij,kl->ijkl', I3, I3)+es('il,kj->ijkl', I3, I3)
    t = es('i,j,kl->ijkl', zb, z, I3)+es('k,j,il->ijkl', zb, z, I3)+es('i,l,kj->ijkl', zb, z, I3)+es('k,l,ij->ijkl', zb, z, I3)
    return 6*u**-4*s-24*u**-5*t+120*u**-6*es('i,j,k,l->ijkl', zb, z, zb, z)
def parts(r):
    ch, s = math.cosh(r), math.sinh(r); z = np.array([ch, 1j*s, 0]); nz = math.sqrt(math.cosh(2*r))
    T = np.array([[s/nz, 1j*ch/nz, 0], [0, 0, 1]]); U = np.vstack([T, z.conj()/nz])
    R = real(np.einsum('ia,jb,kc,ld,abcd->ijkl', U, U.conj(), U, U.conj(), R1(z))); O = omega([-(T@T.T)/nz])
    j = math.cosh(2*r)*ch*s/4; a, b, f = dens(R, 0*O)[0], dens(0*R, O)[0], dens(R, O)[0]
    return a*j, b*j, (f-a-b)*j            # j includes 8 pi^2 / (32 pi^2)
A, B, M = (quad(lambda r: parts(r)[i], 0, 10, epsabs=1e-9, limit=200)[0] for i in range(3))
def Bdir(r, e):                           # |second fundamental form|^4 part recomputed directly in the deformed metric
    ch, s = math.cosh(r), math.sinh(r); z = np.array([ch, 1j*s, 0]); zb = z.conj(); u = np.vdot(z, z).real
    g = I3+e*(-2*u**-3*I3+6*u**-4*np.outer(zb, z))
    dg = e*(6*u**-4*(np.einsum('k,ij->kij', zb, I3)+np.einsum('i,kj->kij', zb, I3))-24*u**-5*np.einsum('k,i,j->kij', zb, zb, z))
    gi = np.linalg.inv(g); G = np.einsum('kil,lm->mki', dg, gi); T = np.array([[s, 1j*ch, 0], [0, 0, 1]])
    h = 2*T@T.T-np.einsum('m,mki,ak,bi->ab', 2*z, G, T, T)
    nf = np.einsum('i,j,ji->', 2*z, 2*zb, gi).real; dt = np.linalg.det(np.einsum('ai,bj,ij->ab', T, T.conj(), g)).real
    return abs(np.linalg.det(h))**2/nf**2/dt*ch*s
J = lambda e: quad(Bdir, 0, 10, args=(e,), epsabs=1e-12, limit=200)[0]
dB = 2/J(0)*(J(1e-4)-J(-1e-4))/2e-4
assert abs(B-2) < 1e-6 and abs(M-384/35) < 1e-5 and abs(dB+M/2) < 1e-5 and abs(A) > .1   # factor 1/2: normalisation of real()
print('4 quadric: int B=2, first-order int M=%.6f (384/35 in script units), direct dB=%.6f=-M/2, int A=%.4f: only equal weights are invariant: ok' % (M, dB, A))

# 5. On-shell quartic scalar amplitudes: Omega^4 contractions are fixed up to the Euler density only
def onshell():
    def null(v):                          # complex null 4-vector
        v = np.array(v, complex); return np.append(v, 1j*np.sqrt((v**2).sum()))
    while True:
        k1, k2 = null(rng.normal(size=3)), null(rng.normal(size=3)); Pm = k1+k2
        q = null(rng.normal(size=3)); k3 = -q*(Pm@Pm)/(2*(Pm@q)); k4 = -Pm-k3
        if abs(k4@k4) < 1e-9: return [k1, k2, k3, k4]
rows = []
for _ in range(12):
    ks = onshell(); ph = rng.normal(size=(4, 3)); H = [np.outer(k, k) for k in ks]; r = np.zeros(4, complex)
    for p in itertools.permutations(range(4)):
        h1, h2, h3, h4 = (H[i] for i in p); f = [ph[i] for i in p]; tr = np.trace
        r += [(f[0]@f[2])*(f[1]@f[3])*tr(h1@h2)*tr(h3@h4), (f[0]@f[1])*(f[2]@f[3])*tr(h1@h2)*tr(h3@h4),
              (f[0]@f[1])*(f[2]@f[3])*tr(h1@h2@h3@h4), (f[0]@f[2])*(f[1]@f[3])*tr(h1@h2@h3@h4)]
    rows.append(r)
rows = np.array(rows); sv = np.linalg.svd(rows)[1]
assert sv[3] < 1e-9*sv[0] and sv[2] > 1e-4*sv[0]
assert abs(rows@np.array([2, 1, -4, -2])).max() < 1e-8*abs(rows).max()     # G, (trS)^2, T, H
print('5 scalar amplitude map on G,(trS)^2,T,H has rank 3, kernel = Euler density: ok')

# 6. Charge one: e(V)^2 = c4(T x N) = (c2T-c2N)^2; Carlsson-Okounkov Cor. 1 by toric localisation
a1, a2, b1_ = sp.symbols('a1 a2 b1'); b2_ = -a1-a2-b1_
assert sp.expand((a1+b1_)*(a1+b2_)*(a2+b1_)*(a2+b2_)-(a1*a2-b1_*b2_)**2) == 0
def parts_(n, m=None):
    m = m or n
    if n == 0: yield (); return
    for i in range(min(n, m), 0, -1):
        for p in parts_(n-i, i): yield (i,)+p
def ratio(lam, t1, t2, w):                # e(E_L)/e(T Hilb) at a fixed point
    lt = [sum(1 for v in lam if v > j) for j in range(lam[0])] if lam else []; r = Fr(1)
    for i, v in enumerate(lam):
        for j in range(v):
            a, l = v-j-1, lt[j]-i-1
            for u in (-l*t1+(a+1)*t2, (l+1)*t1-a*t2): r *= (u+w)/u
    return r
def series(charts, N=3):
    tot = [Fr(1)]+[Fr(0)]*N
    for t1, t2, w in charts:
        f = [sum((ratio(l, t1, t2, w) for l in parts_(n)), Fr(0)) for n in range(N+1)]
        tot = [sum(tot[i]*f[n-i] for i in range(n+1)) for n in range(N+1)]
    return tot
s1, s2 = Fr(7919), Fr(104729, 13)
for a in range(-3, 3):
    for b in range(-3, 3):                # P1xP1, L=O(a,b), linearised on tangent weights
        ch = [(e1*s1, e2*s2, Fr(a, 2)*e1*s1+Fr(b, 2)*e2*s2) for e1 in (1, -1) for e2 in (1, -1)]
        c2TN = 4-(a*(-2-b)+b*(-2-a))
        assert series(ch) == prod_eta(c2TN, 3)
        if (a, b) == (0, -2): assert c2TN == 0 and series(ch) == [1, 0, 0, 0]
print('6 k=1 density c2(T)-c2(N); all-k count prod(1-q^n)^-(c2T-c2N) by localisation to n=3, equals 1 for N=K1+K2 on a product: ok')

# 7. Orders of vanishing at y=1: BPS + m free D0 in 4d, versus helicity insertions
for order, half, need in ((14, 8, 14), (4, 4, 4)): assert all(order+m*(half-2) > need for m in range(1, 9))
# COM momentum: (M_n/M_0)^(3/2)-1 ~ (3/2) n (2 pi)^4 alpha'^2/Vol
print('7 D4 + free D0 continuum vanishes in B14 (T6) and B4 (K3xT2): ok\nALL OK')
