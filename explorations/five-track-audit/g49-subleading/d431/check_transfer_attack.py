#!/usr/bin/env python3
"""Checks for TRANSFER-ATTACK.md (D431 lane A).  Runs in a few seconds.
Units alpha'=1 where stated.  Amplitudes carry no overall i or momentum delta."""
import itertools, math
import numpy as np, sympy as sp, mpmath as mp
from fractions import Fraction as Fr
rng = np.random.default_rng(431)
R = sp.Rational
OK = []
def ok(name, cond):
    assert cond, name
    OK.append(name); print("ok  ", name)

# ---------------------------------------------------------------- 1. exact tilt
# Covariant quadratic photon action on X^i=b^i_a x^a + bulk phi, B_2, graviton h plane waves.
eta = np.diag([-1., 1, 1, 1]); ETA = np.diag([-1.] + [1.]*9)
def invsqrt(M):                     # principal inverse square root of 1+small (eta-selfadjoint)
    w, V = np.linalg.eig(M); return np.real(V @ np.diag(w**-.5) @ np.linalg.inv(V))
def tilt_test(size):
    b = size*rng.normal(size=(6, 4))                       # dX^i = b^i_a dx^a
    g = eta + b.T @ b; gi = np.linalg.inv(g)
    E = np.vstack([np.eye(4), b])                          # E^M_a = d_a Y^M
    S = invsqrt(eta @ g)                                   # orthonormal frame  e = S
    assert np.allclose(S.T @ g @ S, eta)
    T = E @ S                                              # unit tangent frame of the tilted brane
    # unit normals, reached continuously from the flat ones
    N0 = np.vstack([-eta @ b.T, np.eye(6)])                # columns orthogonal to E
    Nn = N0 @ np.linalg.inv(np.linalg.cholesky(N0.T @ ETA @ N0)).T
    L = np.hstack([T, Nn]); assert np.allclose(L.T @ ETA @ L, ETA)     # a Lorentz matrix
    # hard data: covectors on the brane (photons) and in the bulk
    A = rng.normal(size=(2, 4)) + 1j*rng.normal(size=(2, 4)); e = []
    def null(seed, metric_inv):
        v = seed.copy(); q = metric_inv
        c = np.roots([v[0]**2*0 + q[0, 0], 2*(q[0, 1:] @ v[1:]), v[1:] @ q[1:, 1:] @ v[1:]])
        v[0] = c[0]; return v
    p = [null(a, gi) for a in A]
    for q in p:
        z = rng.normal(size=4) + 0j; u = gi @ q; z -= (z @ u)*np.ones(4)/(u.sum()); e.append(z)
    Pperp = rng.normal(size=6)+0j
    Ppar = -(p[0]+p[1]) - b.T @ Pperp                      # conservation on tilted brane
    P = np.concatenate([Ppar, Pperp])
    B2 = rng.normal(size=(10, 10)); B2 = B2-B2.T; h = rng.normal(size=(10, 10)); h = h+h.T
    def amp(gi, E, p, e, B2, h, n):
        F = [np.outer(q, z)-np.outer(z, q) for q, z in zip(p, e)]
        up = [gi @ f @ gi for f in F]
        s = (p[0] @ gi @ p[1])
        t0 = np.sum(up[0]*F[1])*s**n                       # phi (D^n F)^2
        b2 = E.T @ B2 @ E; t1 = np.sum(up[0]*b2)           # B_2 conversion
        hh = E.T @ h @ E
        t2 = np.trace(gi @ hh @ gi @ F[0] @ gi @ F[1])*s**n + .25*np.trace(gi @ hh)*t0
        return np.array([t0, t1, t2])
    lhs = amp(gi, E, p, e, B2, h, 2)
    # same thing computed on the flat brane with every hard datum rotated
    E0 = np.vstack([np.eye(4), np.zeros((6, 4))])
    pr = [S.T @ q for q in p]; er = [S.T @ z for z in e]
    Pr = L.T @ P; rhs = amp(np.linalg.inv(eta), E0, pr, er, L.T @ B2 @ L, L.T @ h @ L, 2)
    return (np.max(abs(lhs-rhs)/abs(lhs)), np.max(abs(pr[0]+pr[1]+Pr[:4])),
            np.max(abs(np.array(pr)-np.array(p))), np.max(abs(np.array(er)-np.array(e))), abs(Pr@ETA@Pr-P@ETA@P))
r = tilt_test(.2)
ok("finite tilt = Lorentz rotation of all hard data (phi, B2, graviton; photon transport)", max(r[0], r[1], r[4]) < 1e-9)
r1, r2 = tilt_test(1e-3), tilt_test(1e-4)
ok("photon momentum and polarisation transport start at slope^2", r1[2] < 1e-4 and r1[3] < 1e-3 and r2[2] < 1e-6 and r2[3] < 1e-5)

# quadratic DBI fluctuation operator in the background X=b x: no O(b) term, no X-A mixing, at O(b)
def dbi(M): return sp.sqrt(-M.det())
ep, z = sp.symbols('ep z')
import random; random.seed(5)
b0 = sp.Matrix(1, 4, [random.randint(-3, 3) for _ in range(4)])
dx = sp.Matrix(1, 4, [random.randint(-3, 3) for _ in range(4)])
f = sp.zeros(4)
for i in range(4):
    for j in range(i): f[i, j] = random.randint(-3, 3); f[j, i] = -f[i, j]
et = sp.diag(-1, 1, 1, 1)
bx, ff = sp.symbols('bx ff')
Y = ep*b0 + z*(bx*dx)
M = et + Y.T*Y + z*ff*f
D = sp.expand(-M.det())            # polynomial; sqrt expanded below to z^2, ep^1
u = D-1
ser = sp.expand(u/2 - u**2/8 + u**3/16)
co = sp.expand(ser).coeff(z, 2).coeff(ep, 1)
ok("no O(slope) change of the quadratic action: LSZ residue, photon mass shell, no X-A mixing", sp.simplify(co) == 0)

# ---------------------------------------------------------------- 2. jets on one bulk + three open
s, t, u_, a, bb, f1, F, x, d = sp.symbols('s t u a b f1 F x delta')
Ps = s+t+u_; sig = s**2+t**2+u_**2
H = a*sig+bb*Ps**2
Hd = sp.expand(H.subs({t: d*t, u_: d*u_}))
sol = sp.solve([Hd.coeff(d, 0)-f1*s**2, sp.diff(Hd.coeff(d, 1), t)], [a, bb], dict=True)[0]
ok("jets give a=f1, b=0, so the conversion residue F=f1", sol[a] == f1 and sol[bb] == 0)
rem = Hd.subs({a: F, bb: -F})
ok("isolated F (f1=0): constant jet removable, linear jet is -2F s(t+u)", rem.coeff(d, 0) == 0 and sp.expand(rem.coeff(d, 1)+2*F*s*(t+u_)) == 0)

# ---------------------------------------------------------------- 3. SWY D-terms by exterior algebra
def skew(v):
    N = np.zeros((4, 4)); k = 0
    for i in range(4):
        for j in range(i+1, 4): N[i, j] = v[k]; N[j, i] = -v[k]; k += 1
    return N
def dual(N):
    D = np.zeros((4, 4))
    for p in itertools.permutations(range(4)):
        sg = np.linalg.det(np.eye(4)[list(p)]); D[p[0], p[1]] += .5*sg*N[p[2], p[3]]
    return D
def pc(x): return np.bitwise_count(x)
def combine(k, v):
    uq, inv = np.unique(k, return_inverse=True); w = np.bincount(inv, weights=v, minlength=len(uq))
    m = abs(w) > 1e-300; return uq[m], w[m]
def act(st, row, raising, keep=None):
    K, V = [], []; k, v = st
    for bit, c in row:
        if c == 0: continue
        has = (k >> bit) & 1; m = (has == 0) if raising else (has == 1)
        kk, vv = k[m], v[m]; sg = 1-2*(pc(kk & ((1 << bit)-1)) & 1).astype(float)
        kk = kk ^ (1 << bit)
        if keep is not None: q = (kk & ~keep) == 0; kk, vv, sg = kk[q], vv[q], sg[q]
        K.append(kk); V.append(c*sg*vv)
    return combine(np.concatenate(K), np.concatenate(V))
th = lambda i, A: 4*i+A            # theta_i^A bits 0..15 ; psi 16..19 ; xi 20..23 (bulk leg 5)
def epsP():
    """sum over pairings of (theta_i^2 theta_j^2)(theta_k^2 theta_l^2) singlets times eta_5^8"""
    out = {}
    def mono(bits):
        sg = 1; bl = list(bits)
        for i in range(len(bl)):
            for j in range(i+1, len(bl)):
                if bl[i] == bl[j]: return 0, 0
                if bl[i] > bl[j]: sg = -sg
        return sum(1 << q for q in bl), sg
    perms = [(p, round(np.linalg.det(np.eye(4)[list(p)]))) for p in itertools.permutations(range(4))]
    for (i, j), (k, l) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        for p, sp_ in perms:
            for q, sq in perms:
                m, sg = mono([th(i, p[0]), th(i, p[1]), th(j, p[2]), th(j, p[3]), th(k, q[0]), th(k, q[1]), th(l, q[2]), th(l, q[3])])
                out[m] = out.get(m, 0)+sg*sp_*sq
    k = np.array([m | (0xFF << 16) for m in out], dtype=np.int64); v = np.array([float(w) for w in out.values()])
    return combine(k, v)
P0 = epsP()
def dterm(lam, lat, P5, n5dir):
    """delta^8(Q) Qbar^8 (eta_5^8 P) as a function returning open components at eta_5^8 eta_6^0."""
    N = skew(n5dir); kap = (N @ dual(N).T)[0, 0]
    sc = np.sqrt(abs(np.linalg.det(P5)/kap)); N = N*sc; kap = (N @ dual(N).T)[0, 0]; Nd = dual(N)
    assert np.allclose(N @ Nd.T, kap*np.eye(4))
    mu = rng.normal(size=(2, 2)); mt = np.linalg.inv(mu) @ P5; mt[1] /= kap        # P5 = mu1 mt1 + kap mu2 mt2
    P5_ = np.outer(mu[:, 0], mt[0])+kap*np.outer(mu[:, 1], mt[1]); assert np.allclose(P5_, P5)
    Q, Qb = [], []
    for al in range(2):
        for A in range(4):
            Q.append([(th(i, A), lam[i, al]) for i in range(4)] + [(16+A, mu[al, 0])] + [(20+B, mu[al, 1]*N[A, B]) for B in range(4)])
            Qb.append([(th(i, A), lat[i, al]) for i in range(4)] + [(16+A, mt[0, al])] + [(20+B, mt[1, al]*Nd[A, B]) for B in range(4)])
    st = P0
    for r in Qb: st = act(st, r, False)
    def comp(mask):
        full = mask | (0xFF << 16); k, v = st; m = (k & ~full) == 0; c = (k[m], v[m])
        for r in Q:
            c = act(c, r, True, full)
            if len(c[0]) == 0: return 0.
        i = np.where(c[0] == full)[0]; return float(c[1][i[0]]) if len(i) else 0.
    return comp
pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
def legmask(i, fl): return sum(1 << th(i, A) for A in fl)
def sq(l, i, j): return l[i, 0]*l[j, 1]-l[i, 1]*l[j, 0]
lam0, lat0 = rng.normal(size=(4, 2)), rng.normal(size=(4, 2))
def openset(ep):
    l, lt = lam0.copy(), lat0.copy(); r = math.sqrt(ep); l[3] *= r; lt[3] *= r; return l, lt
# 3a. one bulk leg: top component equals Qbar_open^8(theta^16) G4(lambda), softness 2
def G4(lt): return (sq(lt, 0, 1)*sq(lt, 2, 3))**2+(sq(lt, 0, 2)*sq(lt, 1, 3))**2+(sq(lt, 0, 3)*sq(lt, 1, 2))**2
val = {}
for ep_ in (1., 1e-2, 1e-3):
    l, lt = openset(ep_); P5 = -sum(np.outer(l[i], lt[i]) for i in range(4))
    n = rng.normal(size=6); C = dterm(l, lt, P5, n)
    m = legmask(3, (0, 1)) | legmask(2, (2, 3)) | legmask(1, (0, 1, 2, 3))       # X X' gamma- gamma+
    val[ep_] = C(m)
    if ep_ == 1.:
        m2 = legmask(3, (0, 1, 2, 3)) | legmask(2, (0, 1, 2, 3))
        m3 = legmask(1, (0, 1, 2, 3)) | legmask(2, (0, 1, 2, 3))
        rat = [C(m2)/(sq(lt, 0, 1)**4*G4(l)), C(m3)/(sq(lt, 0, 3)**4*G4(l))]
        print("      ratios", rat)
        ok("B_{1,4} D-term: top component = const * Qbar_open^8(theta^16) * Sum <12>^2<34>^2", abs(rat[0]/rat[1]-1) < 1e-6 and abs(rat[0]) > 1)
slope = math.log10(abs(val[1e-2]/val[1e-3]))
ok(f"B_{{1,4}} D-term has scalar softness 2 (measured {slope:.3f}): it PASSES translation and tilt", abs(slope-2) < .02)
# 3b. two bulk legs phi phibar D^4F^4 (the SWY vertex): soft scalar constant
def soft_matrix(ep_, n, P5):
    l, lt = openset(ep_); C = dterm(l, lt, P5, n); V = np.zeros((6, 6))
    for i, q in enumerate(pairs):
        for j, r in enumerate(pairs):
            V[i, j] = C(legmask(3, q) | legmask(2, r) | legmask(1, (0, 1, 2, 3)))
    return V
for trial in range(3):
    P5 = rng.normal(size=(2, 2)); n5 = rng.normal(size=6); V = soft_matrix(1e-5, n5, P5); inv_ = np.zeros((6, 6))
    for i in range(6): inv_[i, 5-i] = [1, -1, 1, 1, -1, 1][i]                        # epsilon^{ABCD} = delta_ij
    vv = np.sum(V*inv_)/6; assert abs(vv) > 1e-3 and np.max(abs(V-vv*inv_)) < 1e-2*abs(vv), (vv, V)
ok("B_{2,4} (SWY) D-term: soft matrix is exactly v*delta_ij with v != 0 (three draws)", True)
V1, V2 = soft_matrix(1e-4, n5, P5), soft_matrix(1e-5, n5, P5)
sv = np.linalg.svd(V2)[1]
ok("B_{2,4} (SWY) D-term: scalar soft limit is a nonzero constant", np.max(abs(V1-V2)) < 1e-2*np.max(abs(V2)) and np.max(abs(V2)) > 1e-3)
print("      singular values of soft matrix / largest:", np.round(sv/sv[0], 6))
ok("its soft matrix has rank > 1, so it is not (n5+n6)_i times any B_{2,3}", sv[1]/sv[0] > 1e-3)
# 3c. six-photon MHV local contact: delta^8(Q) * S6-sum of [12]^2[34]^2[56]^2
def pf6(lt):
    tot = 0.
    def rec(rest):
        if not rest: return 1.
        i = rest[0]; return sum(sq(lt, i, j)**2*rec([k for k in rest if k not in (i, j)]) for j in rest[1:])
    return rec(list(range(6)))
def six(ep_):                       # X^{12} X^{34} on legs 5,6 soft leg 6; gamma- on leg 1; gamma+ on 2,3,4
    l = rng2.normal(size=(6, 2)); lt = rng2.normal(size=(6, 2)); l[5] *= ep_**.5; lt[5] *= ep_**.5
    M = np.array([[l[0, 0], l[1, 0]], [l[0, 1], l[1, 1]]]); rhs = -sum(np.outer(l[i], lt[i]) for i in range(2, 6))
    lt[:2] = np.linalg.solve(M, rhs)
    return (sq(l, 0, 5)*sq(l, 0, 4))**2*pf6(lt)
v6 = []
for e_ in (1e-3, 1e-4): rng2 = np.random.default_rng(7); v6.append(six(e_))
ok("local six-open MHV contact at degree 10 also has softness 2: a free open coefficient beyond F", abs(math.log10(v6[0]/v6[1])-2) < .05)

# ---------------------------------------------------------------- 4. heavy states
# 4a. one long multiplet, photon-pair coupling g, bulk coupling h, mass^2 m: exact finite-mass family
g, h, m = sp.symbols('g h m', positive=True); K = sp.symbols('K')
Rf = lambda P: g*h+(g**2-g*h)*(1-P/m)**2           # bulk+X -> heavy transition; R(0)=g^2, R(m)=gh, R'(m)=0
ex = lambda s, t, u: sum(Rf(s+t+u)/(m-q) for q in (s, t, u))
val0 = sp.together(sp.diff(ex(s, t, u_), t).subs({t: 0, u_: 0}))
pol = sp.cancel(val0); ok("heavy exchange: tilt defect is polynomial once R'(m)=0", sp.denom(pol).free_symbols <= {m})
c1, c2a, c2b, c3 = sp.symbols('c1 c2a c2b c3')
Ct = lambda s, t, u: c1*(s+t+u)+c2a*(s**2+t**2+u**2)+c2b*(s+t+u)**2+c3*(s+t+u)**3
eqs = sp.Poly(sp.expand(pol+sp.diff(Ct(s, t, u_), t).subs({t: 0, u_: 0})), s).coeffs()
so = sp.solve(eqs, [c1, c2b, c3], dict=True)[0]
full = ex(s, t, u_)+Ct(s, t, u_).subs(so)
ok("heavy exchange: exact tilt identity at finite mass for ANY h/g", sp.simplify(sp.diff(full, t).subs({t: 0, u_: 0})) == 0)
def taylor(e, v, n): e = sp.together(e); return sp.simplify(sp.diff(e, v, n).subs(v, 0)/sp.factorial(n))
line = full.subs({t: 0, u_: 0}); res4 = full.subs({s: x*s, t: x*t, u_: x*(-s-t)}, simultaneous=True)
f0_, fval = taylor(line, s, 1), taylor(line, s, 2)
Fval = sp.simplify(taylor(res4, x, 2)/(s**2+t**2+(s+t)**2)); print("      F=f1 =", sp.factor(fval))
ct = {k_: sp.factor(v_) for k_, v_ in so.items()}; print("      forced contacts", ct)
ok("heavy exchange: f0=0 and F=f1 after the forced contacts, although exchange alone gives g^2 : gh", f0_ == 0 and sp.simplify(Fval-fval) == 0)
# 4b. string level one
mp.mp.dps = 30
F1, f11, E1 = 4/mp.pi**2, 1/mp.pi, mp.mpf(1)/4
e_ = mp.mpf('1e-12'); xx = 1-e_; t0 = mp.mpf('0.37')
fd = lambda x: mp.gamma(1-x)/mp.gamma(1-x/2)**2
Ed = lambda x, t: -mp.gamma(-x)*mp.gamma(t/4)/mp.gamma(1-x+t/4)/4      # = 1/(xt)+E/N+...
A = lambda s, t: mp.gamma(-s)*mp.gamma(-t)/mp.gamma(1-s-t)
Fd = lambda s, t: (A(s, t)+A(t, -s-t)+A(s, -s-t))/(-mp.pi**2/2)
ok("string level one couples as g^2 : gh : h^2 = 4/pi^2 : 1/pi : 1/4 (perfect square, unequal)",
   abs(e_*fd(xx)-f11) < 1e-9 and abs(e_*Ed(xx, t0)-E1) < 1e-9 and abs(e_*Fd(xx, t0)-F1) < 1e-9 and abs(F1*E1-f11**2) < 1e-25)
k_ = mp.pi**2/24; q = mp.mpf('1e-6')
ok("whole disk: F=f1=pi^2/24", abs((fd(q)-1)/q**2-k_) < 1e-5 and abs((Fd(q, 2*q)-1)/(q**2*14)-k_) < 1e-5)
ok("two-graviton disk contact also pi^2/24", abs(Ed(q, 3*q)-1/(3*q*q)-k_) < 1e-4)
# 4c. one BPS multiplet loop, in units of the disk: unitarity (F,f1) against the Weyl anomaly (E_R)
y = sp.symbols('y', positive=True); ap = sp.symbols('ap', positive=True)
T3 = y/((2*sp.pi)**3*ap**2); c = 1/(2*T3)         # A4 = c <12>^2[34]^2 for DBI with tension T3
disk = sp.pi**2*ap**2/24
loop = c/(32*sp.pi**2)                            # coefficient of log(Lambda^2/M^2) Sum s^2 (half for identical pair)
ok("open loop: F and f1 per multiplet = disk * [1/2 log]/[pi y/6]", sp.simplify(loop/disk-R(1, 2)/(sp.pi*y/6)) == 0)
# unitarity: 2 Im A = (1/2)(1/8pi) c s^2 A0  <->  Im of c s^2 A0 log(1/(-s))/(32 pi^2)
ok("loop coefficient agrees with the optical theorem", sp.simplify(R(1, 2)*R(1, 2)/(8*sp.pi)-sp.pi/(32*sp.pi**2)) == 0)
cW = (R(1)*1/10+4*R(1, 40)+6*R(1, 120))           # Weyl c: vector 1/10, Weyl fermion 1/40, real scalar 1/120
ok("N=4 vector multiplet has c=1/4", cW == R(1, 4))
# Gamma = -(c/32pi^2) W log W ; W^2 -> (1/2)(box h)^2 for TT shear ; cross term P^4 e1.e2 ; dg = 2 kappa h
ok("curvature log from c=1/4 = (E_R/64pi^2) with E_R = -(1/2) log M^2: same multiplet weight", sp.simplify(cW/(32*sp.pi**2)-R(1, 2)/(64*sp.pi**2)) == 0)
# lattice sum: -1/2 log(y|eta|^4) charge k from sum over KK masses
def mode(k, yv, n=400):            # charge-k part of -1/2 Sum' log|m+n tau|^2 ; Sum_m done as log|2 sin(pi n tau)|^2
    tot = 0
    for j_ in range(n):
        xv = j_/n; lg = -sum(math.log(abs(2*np.sin(np.pi*N_*(xv+1j*yv)))**2) for N_ in range(1, 7))
        tot += lg*np.exp(-2j*np.pi*k*xv)/n
    return (tot*math.exp(2*np.pi*k*yv)).real
ok("KK tower of such multiplets gives sigma_{-1}(k) Q_k: 1, 3/2, 4/3", all(abs(mode(k, .5)-v_) < 1e-8 for k, v_ in ((1, 1), (2, 1.5), (3, 4/3))))

# 4d. D4 / M5: winding part of the KK loop on a circle reproduces the D4 DISK
gs, tt = sp.symbols('gs tt', positive=True); T4 = 1/((2*sp.pi)**4*ap**R(5, 2)*gs); Rc = gs*sp.sqrt(ap)
wind = Rc*sp.sqrt(sp.pi)*(4*sp.pi)**R(-5, 2)/(sp.pi**2*Rc**2)*2*sp.zeta(2)
ok("D4: M5 winding loop = D4 disk D^4F^4, pi^2/24 exactly", sp.simplify(wind/(4*T4)-disk) == 0)
num = mp.quad(lambda w: w**-2*mp.exp(-1/w), [0, 1, mp.inf]); ok("proper-time integral used there", abs(num-1) < 1e-15)

# ---------------------------------------------------------------- 5. where it stops
aa, b3, dd, f2 = sp.symbols('aa b3 dd f2')
H3 = aa*sig*Ps+b3*Ps**3+dd*s*t*u_; H3d = sp.expand(H3.subs({t: d*t, u_: d*u_}))
so3 = sp.solve([sp.expand(H3d.coeff(d, 0)/s**3)-f2, sp.diff(H3d.coeff(d, 1), t)], [aa, b3], dict=True)[0]
ok("next order: jets fix (3/2,-1/2) f2 and leave stu free", so3 == {aa: R(3, 2)*f2, b3: -f2/2})
res = H3.subs(so3).subs(u_, -s-t); ok("only the free stu term reaches four opens", sp.expand(res-dd*s*t*(-s-t)) == 0)
z2, z3, z5 = sp.symbols('z2 z3 z5')
def Aser(s, t):
    L = sum(zz*(s**n+t**n-(s+t)**n)/n for n, zz in ((2, z2), (3, z3), (4, R(2, 5)*z2**2), (5, z5)))
    L = sp.expand(L); e5 = sp.expand(1+L+L**2/2)
    return sp.cancel((e5-1)/(s*t))+1/(s*t)
tot = sp.expand(Aser(s*x, t*x) + Aser(t*x, (-s-t)*x) + Aser(s*x, (-s-t)*x))
r3 = sp.simplify(sp.expand(tot).coeff(x, 3)/(s*t*(-s-t))); l0 = sp.simplify(sp.expand(tot).coeff(x, 0))
f2D = sp.series(sp.exp(z3*x**3/3*(1-R(1, 4))), x, 0, 4).removeO().coeff(x, 3)       # from Gamma(1-x)/Gamma(1-x/2)^2
ok(f"disk: stu coefficient {sp.simplify(r3/l0)} = 4 f2 (f2={f2D}); the jets do not force this 4", sp.simplify(r3/l0-4*f2D) == 0)
# logs made by unitarity obey the same jets; a fake branch such as (stu)^(2/3) also would, so analyticity is an input
Hlog = sum(w**2*sp.log(w) for w in (s, t, u_)); S0 = sp.symbols('S0', positive=True)
ok("two-particle logs Sum s^2 log s satisfy the tilt jet", sp.limit(sp.diff(Hlog, t).subs(s, S0), t, 0) == 0)
print("all", len(OK), "checks passed")
