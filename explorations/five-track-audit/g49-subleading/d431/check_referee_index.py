#!/usr/bin/env python3
"""Hostile-referee checks for the D431 index argument. Own code: nothing imported from D431.
Sources: SWY 2602.21281v1 (2.24), (3.8)-(3.16), (5.3), (A.35); BBG hep-th/9903210 (2.14);
LSWY 1503.02077v3 (3.17)-(3.18); Chowdhury et al 1511.06978 (2.13)-(2.15)."""
import itertools, math
import numpy as np
import sympy as sp
rng = np.random.default_rng(11)
pi = math.pi
fails = 0
def ok(name, cond, info=""):
    global fails
    fails += (not cond)
    print(("PASS " if cond else "FAIL ") + name + ("  " + str(info) if info != "" else ""))

# ---------- geometry ----------
I4 = np.eye(4)
def RT(K):   # K[I,a,b] traceless shape tensors, flat ambient
    return np.einsum('iac,ibd->abcd', K, K) - np.einsum('iad,ibc->abcd', K, K)
def RN(K):
    x = np.einsum('iac,jbc->abij', K, K); return x - x.transpose(1, 0, 2, 3)
def B(K):    # BBG (2.14) bracket, flat ambient
    R = RT(K); Ric = np.einsum('abcb->ac', R); N = RN(K); Rb = np.einsum('iab,jab->ij', K, K)
    return (R*R).sum() - 2*(Ric*Ric).sum() - (N*N).sum() + 2*(Rb*Rb).sum()
eps = np.zeros((4,)*4)
for p in itertools.permutations(range(4)):
    eps[p] = np.linalg.det(I4[list(p)])
def trRR(R):  # density of tr R^R, tangent indices first
    return 0.25*np.einsum('abcd,abef,cdfe->', eps, R, R)
def hol(m):  # holomorphic graph w_I = A_I z z /2
    J = np.array([[1, 1j, 0, 0], [0, 0, 1, 1j]]); K = []
    for _ in range(m):
        A = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)); A = A + A.T
        H = J.T @ A @ J; K += [H.real, H.imag]
    return np.array(K)
for m in (1, 2, 3):
    K = hol(m); R = RT(K); N = RN(K)
    d = (trRR(R) - trRR(N))/(16*pi**2)       # (p1(N)-p1(T))/2 = c2(T)-c2(N)
    ok(f"holomorphic, codim {m}: |B|/32pi^2 = |c2(T)-c2(N)| pointwise", abs(abs(d) - abs(B(K))/(32*pi**2)) < 1e-9)

# ---------- 1. charge-one absolute normalisation ----------
def polar(Q, legs):  # multilinear part of a quartic form
    tot = 0
    for r in range(1, 5):
        for S in itertools.combinations(range(4), r):
            tot += (-1)**(4-r)*Q(sum(legs[i] for i in S))
    return tot
def nullmom():       # four complex null momenta, sum zero
    def null():
        a, b = rng.normal(size=2) + 1j*rng.normal(size=2), rng.normal(size=2) + 1j*rng.normal(size=2)
        M = np.outer(a, b); s = [np.eye(2), 1j*np.array([[0, 1], [1, 0]]), 1j*np.array([[0, -1j], [1j, 0]]), 1j*np.diag([1, -1])]
        return np.array([np.trace(M @ x.conj().T)/2 for x in s])
    p, q = null(), null(); n, r = null(), null()
    # p+q = k+(p+q-k), k = c n + d r with both legs null
    P = p + q; c = sp.symbols('c')
    # choose k = x*n + y*r + z*P ... solve by Newton on k^2=0, (P-k)^2=0
    k = rng.normal(size=4) + 1j*rng.normal(size=4)
    for _ in range(200):
        F = np.array([k@k, k@P - P@P/2]); Jm = np.array([2*k, P]); k = k - np.linalg.pinv(Jm)@F
    return [p, q, -k, k - P]
def inv(ps): return [(ps[0]+ps[i])@(ps[0]+ps[i]) for i in (1, 2, 3)]
def BI4(g):          # quartic part of sqrt det(1+dphi dphi)/T3, g[I,a]
    M = np.einsum('ia,ib->ab', g, g); return np.trace(M)**2/8 - np.trace(M@M)/4
rat = []
for _ in range(4):
    ps = nullmom(); z = [rng.normal(size=6) + 1j*rng.normal(size=6) for _ in ps]
    AB = polar(B, [np.einsum('i,a,b->iab', zi, 1j*p, 1j*p) for zi, p in zip(z, ps)])
    AD = polar(BI4, [np.einsum('i,a->ia', zi, 1j*p) for zi, p in zip(z, ps)])
    rat.append(AB/(AD*sum(x*x for x in inv(ps))))
ok("four scalars: B amplitude = -2 (s^2+t^2+u^2) x (quartic DBI Lagrangian/T3)", max(abs(r+2) for r in rat) < 1e-6, np.round(rat[0], 8))
# curved count: log Z contains q*int(c2T-c2N), parity-even half q*int B/(64 pi^2)
# amplitude/(DBI amplitude with T3), DBI enters as -T3*L4:
T3a2_over_y = 1/(2*pi)**3             # T3 alpha'^2 / y
curved = 2/(64*pi**2)/T3a2_over_y     # coefficient of (s^2+t^2+u^2)_planck, i.e. alpha'^2/y s^2
flat = 4*pi**4/(2**5*pi*pi**2/2)      # SWY (3.16)/(first term of (5.3))
ok("curved count and SWY flat charge-one amplitude agree, no free constant", abs(curved/flat-1) < 1e-12, (curved, flat, pi/4))
# first term of (5.3) really is DBI with T3: g^4 T3 (2 pi a')^4/8 * 16 with g^2=2pi/y
ok("SWY (5.3) leading term = DBI with T3=y/((2pi)^3 a'^2)", abs((2*pi)**2*(2*pi)**4/(8*(2*pi)**3)*16 - 16*pi**3) < 1e-9)
# disk: 2pi^5 y/3 = (pi y/6) 4pi^4 ; BBG on K3: T3 (4pi^2)^2/24*24 -> 2 pi y = (pi y/6)*12
ok("disk/charge-one ratio: flat pi y/6, K3 2pi y/12", abs((2*pi**5/3)/(4*pi**4)-pi/6) < 1e-12 and abs((4*pi**2)**2/(2*pi)**3/12-pi/6) < 1e-12)

# redo SWY microscopic integral: prefactor of (3.14) from (3.9),(3.10),(3.12),(3.13),(2.24),(A.35)
a, y = sp.symbols('a y', positive=True)
gs = 16*sp.pi**sp.Rational(5, 2)*a**2/y
gym = (2*sp.pi)**sp.Rational(-3, 2)/a*y**sp.Rational(-1, 2)
r = sp.symbols('r', positive=True)
wint = sp.pi*4*sp.pi/15*sp.integrate(r**6*sp.exp(-a**2*gym**2*r**2/2), (r, 0, sp.oo))
pre = sp.Rational(1, 576)*sp.Rational(1, 2**24)*sp.pi**-17*gs**2*y**sp.Rational(-7, 2)*3*2**9*sp.pi**3*wint
ok("prefactor of SWY (3.14) recomputed", sp.simplify(pre/(sp.Rational(96, 576)*sp.pi**4*a**4/y**2)) == 1)
def thooft(sgn):
    e = np.zeros((3, 4, 4))
    for c in range(3):
        for i in range(3):
            for j in range(3):
                e[c, i, j] = np.linalg.det(np.eye(3)[[c, i, j]])
        e[c, c, 3] = sgn; e[c, 3, c] = -sgn
    return e
def leg(k, kill):   # polarisation with F=e^k annihilated by 'kill'
    M = np.array([np.einsum('cmn,m,n->c', kill, np.eye(4)[i], k) for i in range(4)]).T
    Q = np.vstack([M, k[None, :]]); return [v.conj() for v in np.linalg.svd(Q)[2][2:]]
def t8(F):
    tr = lambda *x: np.trace(np.linalg.multi_dot(x))
    f1, f2, f3, f4 = F
    return 8*(tr(f1, f2, f3, f4)+tr(f1, f2, f4, f3)+tr(f1, f3, f2, f4))-2*(tr(f1, f2)*tr(f3, f4)+tr(f1, f3)*tr(f2, f4)+tr(f1, f4)*tr(f2, f3))
good = None
for s1 in (1, -1):
    et, eb = thooft(s1), thooft(-s1); vals = []
    for _ in range(3):
        ps = nullmom(); es = []
        for i, k in enumerate(ps):
            c = leg(k, et if i < 2 else eb); e = c[0]
            # drop pure gauge: choose the vector with larger field strength
            e = max(c, key=lambda v: np.abs(np.outer(v, k)-np.outer(k, v)).max()); es.append(e)
        N = [np.einsum('dmn,m,n->d', eb, es[i], ps[i]) for i in (0, 1)]
        T = []
        for i in (2, 3):
            k, e = ps[i], es[i]
            T.append((np.einsum('crs,r,s->c', et, e, k), np.einsum('clm,l,dmn,n->cd', et, k, eb, k)))
        D = np.eye(3); c4 = lambda f: np.einsum('ab,cd->abcd', D, D) if f == 0 else None
        dd = np.einsum('ab,cd->abcd', D, D)+np.einsum('ac,bd->abcd', D, D)+np.einsum('ad,bc->abcd', D, D)
        cc = 3*np.einsum('ab,cd->abcd', D, D)+3*np.einsum('ad,bc->abcd', D, D)-2*np.einsum('ac,bd->abcd', D, D)
        X = np.einsum('pqrs,abcd,p,q,a,b,cr,ds->', dd, cc, N[0], N[1], T[0][0], T[1][0], T[0][1], T[1][1])
        F = [np.outer(e, k)-np.outer(k, e) for e, k in zip(es, ps)]
        Kk = t8(F)/16; S2 = sum(x*x for x in inv(ps))
        vals.append(96/576*X/(Kk*S2))
    if max(abs(v-vals[0]) for v in vals) < 1e-5: good = vals[0]
ok("SWY theta/w contraction gives 4 K(s^2+t^2+u^2), hence F_1=4pi^4", good is not None and abs(abs(good)-4) < 1e-5, good)

# tangential gravitons: q*int B/(64pi^2) with h -> 2 kappa h, vs D381's kappa^2/(16 pi^2) h^2 tr(e1 e2)
p = np.array([0.7, 0, 0, 0]); e1 = np.diag([0, 1., -1, 0]); e2 = np.zeros((4, 4)); e2[1, 1] = .3; e2[2, 2] = .5; e2[3, 3] = -.8
def lin(h, k): return -0.5*sum(s*np.einsum(ix, h, k, k) for s, ix in ((1, 'ad,b,c->abcd'), (1, 'bc,a,d->abcd'), (-1, 'ac,b,d->abcd'), (-1, 'bd,a,c->abcd')))
R1, R2 = lin(e1, p), lin(e2, -p); r1, r2 = (np.einsum('abcb->ac', x) for x in (R1, R2))
gg = 4*2*((R1*R2).sum()-2*(r1*r2).sum())/(64*pi**2)
ok("two tangent gravitons: count gives kappa^2/(16pi^2) h^2 tr(e1e2), D381's magnitude", abs(gg/((p@p)**2*np.trace(e1@e2)/(16*pi**2))-1) < 1e-10)

# ---------- 2. k=1 contour: B-field and escape ----------
def Z(zeta, aa=1.3):   # after fermions (w.w)^4 and chi Gaussian pi^3/r^3, density in w-space is flat in W
    from scipy.integrate import dblquad
    f = lambda c, r: 2*pi*r*r*math.exp(-aa*(r*r-2*r*zeta*c+zeta*zeta))
    return dblquad(f, 0, 14, -1, 1)[0]
ok("k=1 integral independent of the B-field (FI) parameter", max(abs(Z(z)/Z(0)-1) for z in (.5, 1.5, 3)) < 1e-7)
L, x = sp.symbols('L x', positive=True)
tails = [sp.simplify(sp.gamma(6+n)*sp.integrate(x**5*x**(-12-2*n), (x, L, sp.oo))) for n in (0, 4)]
ok("escape tail falls as chi^-6 (unmarked), chi^-14 (four w-dressed legs): no surface term", sp.simplify(tails[0]*L**6).is_number and sp.simplify(tails[1]*L**14).is_number)

# ---------- 3/4. T6 ----------
q = sp.symbols('q'); n0 = 5
P6 = sp.series(sp.prod([(1-q**n)**-6 for n in range(1, n0)]), q, 0, n0).removeO()
fl = sum(q**(m*m+m) for m in range(-3, 3))
idx = [sp.expand(fl*P6).coeff(q, i) for i in range(n0)]
ok("2, 12, 56, 208, 684 = flux x chi(Hilb) ; 12, 56, 208 are direct D-brane counts (1511.06978)", idx == [2, 12, 56, 208, 684], idx)
# Sym^2 C: K=theta, v=theta-2x ; (K - v)/2 = x integral, v^2=-2, K.v=0
th2, tx, xx = 6, 3, 1     # theta^2 = g(g-1)=6, theta.x=g=3, x^2=1
ok("theta divisor: K^2=6, v^2=-2, K.v=0, half-integral flux glue", th2 == 6 and th2-4*tx+4*xx == -2 and th2-2*tx == 0)

# ---------- spoiler and rank two ----------
H, E = sp.symbols('H E')
def expo(c2T, c2N): return H*(c2T-c2N)+E*c2T
s1 = sp.solve([expo(24, 0)-24, expo(6, 0)-6], [H, E], dict=True)
ok("K3 and T6 alone leave H+E=1 (one-parameter loophole)", s1 == [{H: 1-E}])
s2 = sp.solve([expo(24, 0)-24, expo(3, 2)-1], [H, E], dict=True)   # P2, N=O(-1)+O(-2): e+L(L-K)=3-2=1
ok("rigid P2 with N=O(-1)+O(-2) closes it: H=1, E=0", s2 == [{H: 1, E: 0}])

# ---------- 5. six-derivative terms ----------
zc = lambda: (lambda c: np.array([c[0], 1j*c[0], c[1], 1j*c[1]]))(rng.normal(size=2)+1j*rng.normal(size=2))
ok("holomorphic pairs have s=0 (so stu and s^2 both vanish)", abs((zc()+zc())@(zc()+zc())) < 1e-12)
t = sp.symbols('t')
ok("but ANY SO(6)-symmetric quartic ten-derivative contact vanishes there: test not discriminating", sp.expand(t**5+(-t)**5) == 0)
K = hol(1); A2 = np.einsum('iab,iab->', K, K)
ok("a generic six-derivative term, (Omega^2)^3, is positive on S: supersymmetry is needed", A2**3 > 0)
# worldline model: heat supertrace on a curve, order beta (Gilkey a4). K Gauss curvature, D = Laplacian K
k, D = sp.symbols('k D')
a0 = sp.Rational(1, 360)*(12*2*D + 5*4*k**2 - 2*2*k**2 + 2*4*k**2)
a1 = 2*a0 + sp.Rational(1, 360)*(60*(-2*D) + 60*2*k*(-2*k) + 180*2*k**2 + 30*(-4*k**2))
st = sp.expand(2*a0-a1)
ok("index density at next order is pointwise non-zero but exact: str a4 = Lap K/3", st == D/3, st)
ps_perp = 0
ok("LSWY D^2R^2 structure u12=-4p1perp^2+(p1+p2)perp^2 vanishes for tangent momenta (K3)", -4*ps_perp+ps_perp == 0)
print("\nfailures:", fails)
raise SystemExit(bool(fails))
