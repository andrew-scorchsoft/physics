"""Hostile checks for REFEREE-HOLOMORPHY.md (D431). Written without importing or
copying check_uniqueness.py: graviton states are built with ten-dimensional
spinor-helicity variables zeta_{alpha A}, and amplitudes by explicit Grassmann
multiplication in eta (and theta).  Run: python -B check_referee_holomorphy.py
Successful checks test algebra, not the physical hypotheses."""
import itertools, math
from fractions import Fraction as Fr
import numpy as np, sympy as sp
rng = np.random.default_rng(20270102)
cr = lambda *s: rng.normal(size=s)+1j*rng.normal(size=s)

# ------------------------------------------------------------ Grassmann vectors
def signs(n, b):
    """(-1)^(number of set bits below b) for every n-bit word"""
    x = np.arange(1 << n) & ((1 << b)-1); s = np.zeros(1 << n, int)
    while x.any(): s ^= x & 1; x >>= 1
    return 1-2*s
class Gr:
    def __init__(g, n):
        g.n = n; g.w = np.arange(1 << n); g.sg = [signs(n, b) for b in range(n)]
    def mul(g, coef, v):                       # (sum c_b eta_b) v
        r = np.zeros_like(v)
        for b, c in enumerate(coef):
            if c == 0: continue
            m = np.nonzero((g.w >> b) & 1 == 0)[0]
            r[m | (1 << b)] += c*g.sg[b][m]*v[m]
        return r
    def der(g, coef, v):                       # (sum c_b d/d eta_b) v
        r = np.zeros_like(v)
        for b, c in enumerate(coef):
            if c == 0: continue
            m = np.nonzero((g.w >> b) & 1)[0]
            r[m ^ (1 << b)] += c*g.sg[b][m]*v[m]
        return r
    def one(g): v = np.zeros(1 << g.n, complex); v[0] = 1; return v
    def quad(g, M, off, v):                    # (1/2 eta M eta) v
        r = np.zeros_like(v); k = len(M)
        for i in range(k):
            c = np.zeros(g.n, complex); c[off:off+k] = M[i]
            if abs(c).max() == 0: continue
            e = np.zeros(g.n, complex); e[off+i] = .5
            r += g.mul(e, g.mul(c, v))
        return r
def top(g, a, b):
    """Berezin top coefficient of a*b"""
    full = (1 << g.n)-1; t = 0
    for x in np.nonzero(abs(a) > 0)[0]:
        y = full ^ x
        if b[y] == 0: continue
        s = 1
        for bit in range(g.n):
            if (y >> bit) & 1 and bin(x >> (bit+1)).count('1') & 1: s = -s
        t += s*a[x]*b[y]
    return t

# ------------------------------------------------------------ SO(10) spinors
I2 = np.eye(2); X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1]).astype(complex)
def kr(*a):
    r = np.eye(1)
    for m in a: r = np.kron(r, m)
    return r
Gam = []
for j in range(5):
    for s in (X, Y): Gam.append(kr(*([Z]*j+[s]+[I2]*(4-j))))
G11 = np.real(np.diag(kr(Z, Z, Z, Z, Z))); G5 = np.real(np.diag(kr(Z, Z, I2, I2, I2)))
C = np.eye(32, dtype=complex)
for a in range(1, 10, 2): C = C@Gam[a]
up = np.where(G11 > 0)[0]; dn = np.where(G11 < 0)[0]
CG = [(C@g) for g in Gam]
ok = all(np.allclose(m, m.T) for m in CG)
if not ok:
    C = np.eye(32, dtype=complex)
    for a in range(0, 10, 2): C = C@Gam[a]
    CG = [C@g for g in Gam]
assert all(np.allclose(m, m.T) for m in CG)
IC = np.linalg.inv(C)
CGinv = [Gam[m]@IC for m in range(10)]          # index-raised partner, also symmetric
assert all(np.allclose(m, m.T) for m in CGinv)
blk = up if abs(CGinv[0][np.ix_(up, up)]).max() > .5 else dn
SigU = [m[np.ix_(blk, blk)] for m in CGinv]     # p_m SigU^m = zeta zeta^T
plus = [i for i, j in enumerate(blk) if G5[j] > 0]; minus = [i for i, j in enumerate(blk) if G5[j] < 0]
def takagi(P, r=8):
    """zeta (16 x r) with zeta zeta^T = P for a complex symmetric rank-r P (complex Gram-Schmidt)"""
    P = P.copy(); cols = []
    for _ in range(r):
        v = cr(16); w = P@v; c = v@w; z = w/np.sqrt(c+0j); cols.append(z); P = P-np.outer(z, z)
    assert abs(P).max() < 1e-6, abs(P).max()
    return np.array(cols).T
def null(par=None, perp=None):
    p = cr(10)
    if par is not None: p[:4] = par
    if perp is not None: p[4:] = perp
    p[9] = np.sqrt(-(p[:9]@p[:9])+0j); return p
ORI = []
def graviton(p):
    """null polarisation e with e.p=e.r=0, state psi(eta)=sum_N B_N^2, zeta, curvature"""
    zt = takagi(sum(p[m]*SigU[m] for m in range(10)))
    r = null(); r = r/(r@p)
    def proj(v): return v-(v@r)*p-(v@p)*r
    a, b = proj(cr(10)), proj(cr(10)); A, B, D = b@b, 2*(a@b), a@a
    e = a+b*(-B+np.sqrt(B*B-4*A*D+0j))/(2*A)
    assert abs(e@e)+abs(e@p)+abs(e@r) < 1e-7
    full = np.zeros((32, 8), complex); full[blk] = zt
    rs = sum(r[m]*CG[m] for m in range(10)); es = sum(e[m]*Gam[m] for m in range(10))
    dual = rs@full                                # (r-slash zeta): dual^T zeta ~ 1
    assert np.allclose(dual.T@full, (dual.T@full)[0, 0]*np.eye(8), atol=1e-7)
    def gens(e, es):
        Ms = []
        for N in range(10):
            m = dual.T@(es@Gam[N]-e[N]*np.eye(32))@full
            assert abs(m+m.T).max() < 1e-5; Ms.append(m)
        return Ms
    Ms = gens(e, es)
    # zeta is fixed only up to O(8); its orientation sign is removed with <psi_e|psi_f>/(e.f)^2
    f = a-e*(a@a)/(2*(a@e)) if abs(a@e) > 1e-6 else None
    f = f-e*(f@f)/(2*(f@e)); Mf = gens(f, sum(f[m]*Gam[m] for m in range(10)))
    g8 = Gr(8); sq_ = lambda L: sum(g8.quad(m, 0, g8.quad(m, 0, g8.one())) for m in L)
    nrm = top(g8, sq_(Ms), sq_(Mf))/(e@f)**2; ORI.append(nrm)
    Ms[:] = [m/np.sqrt(nrm+0j) for m in Ms]
    F = np.outer(p, e)-np.outer(e, p)
    return zt, Ms, np.einsum('mn,pq->mnpq', F, F)
g16 = Gr(16)
def hh(p1, p2):
    z1, M1, R1 = graviton(p1); z2, M2, R2 = graviton(p2)
    v = g16.one(); s1 = sum(g16.quad(m, 0, g16.quad(m, 0, v)) for m in M1)
    s12 = sum(g16.quad(m, 8, g16.quad(m, 8, s1)) for m in M2)
    out = []
    for rows in (plus, minus):
        d = g16.one()
        for a in rows: d = g16.mul(np.concatenate([z1[a], z2[a]]), d)
        out.append(top(g16, d, s12))
    return out[0], out[1], R1, R2
eps = np.zeros((4,)*4)
for q in itertools.permutations(range(4)): eps[q] = round(np.linalg.det(np.eye(4)[list(q)]))
t, n = slice(0, 4), slice(4, 10)
def odds(A, B):
    w = lambda a, b: np.einsum('abcd,abxy,cdxy', eps, a, b)
    return [w(A[t, t, t, t], B[t, t, t, t]), w(A[t, t, n, n], B[t, t, n, n]), w(A[t, t, t, n], B[t, t, t, n])]
def evens(A, B):
    d = lambda a, b: np.sum(a*b); rt = lambda R: np.einsum('acbc->ab', R[t, t, t, t]); S = lambda R: np.einsum('aiaj->ij', R[t, n, t, n])
    a, b = rt(A), rt(B)
    return [d(A[t, t, t, t], B[t, t, t, t]), d(A[t, t, n, n], B[t, t, n, n]), d(a, b), np.trace(a)*np.trace(b), d(S(A), S(B)),
            d(A[t, t, t, n], B[t, t, t, n]), d(A[t, n, n, n], B[t, n, n, n]), d(A[t, n, t, n], B[t, n, t, n]), d(A[n, n, n, n], B[n, n, n, n])]
def fit(rows, y):
    A = np.array(rows); y = np.array(y); x, _, rk, _ = np.linalg.lstsq(A/abs(A).max(0), y, rcond=1e-10)
    return x/abs(A).max(0), abs(A/abs(A).max(0)@x-y).max()/abs(y).max(), rk

print('1. tau h h and taubar h h at degree four')
# zero tau brane momentum: the two structures must coincide
rat = []
for _ in range(4):
    a = cr(4); vm, vp, _, _ = hh(null(a), null(-a)); rat.append(vm/vp)
rat = np.array(rat); assert np.allclose(rat, rat[0], atol=1e-5) and np.allclose(abs(rat[0]), 1, atol=1e-5)
sg = np.round(rat[0]); print('   soft tau: V^-/V^+ =', sg, '(constant, so both equal the R^2 vertex)')
Ro, Re, yo, ye = [], [], [], []
for _ in range(24):
    vm, vp, R1, R2 = hh(null(), null()); vp = vp*sg
    Ro.append(odds(R1, R2)); Re.append(evens(R1, R2)); yo.append(vm-vp); ye.append(vm+vp)
assert np.allclose(np.abs(ORI), abs(ORI[0]), rtol=1e-4)      # the orientation factor is a pure sign
xo, eo, ro = fit(Ro, yo); xe, ee, re_ = fit(Re, ye); print('   residuals %.0e %.0e, ranks %d %d' % (eo, ee, ro, re_))
assert eo < 1e-6 and ro == 3 and ee < 1e-6 and re_ == 9
print('   V^- - V^+ on (p1T, p1N, mixed):', np.round(xo/xo[0], 6))
print('   V^- + V^+ on (Rt^2,RN^2,Ric^2,R^2,S_IJ^2,RabcI^2,RaIJK^2,RaIbJ^2,RIJKL^2):', np.round((xe/xe[0]).real, 6))
assert np.allclose(xo/xo[0], [1, -1, 0], atol=1e-5)
print('   |odd/even| coefficient ratio of Riem^2 halves:', np.round(abs(xo[0]/xe[0]), 6), '(1/2 = pure chirality)')

print('2. gauge-invariant exactness: degree four no, degree six yes')
# under h_ab -> d_(a xi_b), K = tr(w dw) is not invariant although dK is
def Gamma(p, h): return np.einsum('m,ab->mab', np.zeros(4), np.zeros((4, 4)))+1j*.5*np.array([[[p[b]*h[m, a]-p[a]*h[m, b] for b in range(4)] for a in range(4)] for m in range(4)])
def Kcs(p1, h1, p2, h2):   # CS current bilinear of the linearised tangent spin connection
    w1, w2 = Gamma(p1, h1), Gamma(p2, h2)
    return np.einsum('mabc,axy,b,cxy->m', eps, w1, 1j*p2, w2)+np.einsum('mabc,axy,b,cxy->m', eps, w2, 1j*p1, w1)
p1, p2 = cr(4), cr(4); e1, e2 = cr(4), cr(4); h1, h2 = np.outer(e1, e1), np.outer(e2, e2); xi = cr(4); h0 = np.outer(p1, xi)+np.outer(xi, p1)
dk = lambda *a: (a[0]+a[2])@Kcs(*a)
print('   pure-gauge h1: |d.K| = %.1e, |K| = %.2f' % (abs(dk(p1, h0, p2, h2)), abs(Kcs(p1, h0, p2, h2)).max()))
assert abs(dk(p1, h0, p2, h2)) < 1e-9 and abs(Kcs(p1, h0, p2, h2)).max() > 1e-2 and abs(dk(p1, h1, p2, h2)) > 1e-2
# decisive test: tangential gravitons with zero transverse momentum. h_ab alone has no gauge-invariant
# object of degree one, so every degree-three invariant current vanishes, while p1T - p1N does not.
def tang():
    l, m = cr(2), cr(2); g_ = [X, Y, Z, 1j*np.eye(2)]; r_ = cr(2)
    v = lambda a, b: np.array([a@g@np.array([b[1], -b[0]]) for g in g_]+[0]*6)
    k_, e_ = v(l, m), v(l, r_); F = np.outer(k_, e_)-np.outer(e_, k_)
    assert abs(k_@k_)+abs(e_@e_)+abs(k_@e_) < 1e-9; return k_, np.einsum('mn,pq->mnpq', F, F)
(k1, A), (k2, B) = tang(), tang(); od = odds(A, B)
print('   tangential pair: p1T = %.3g, p1N = %.1g, |q| = %.2f -> no primitive' % (abs(od[0]), abs(od[1]), abs((k1+k2)[:4]).max()))
assert abs(od[0]) > 1e-2 and abs(od[1]) < 1e-9
# degree six: (pair contraction) * p1 density = q.K6, K6 built only from curvatures
for name, M in (('ten-dimensional k1.k2', range(10)), ('brane k1.k2', range(4))):
    for lab, s in (('T', t), ('N', n)):
        k1, k2 = null(), null(); _, _, A = graviton(k1); _, _, B = graviton(k2)
        lhs = sum(k1[m]*k2[m] for m in M)*np.einsum('abcd,abxy,cdxy', eps, A[t, t, s, s], B[t, t, s, s])
        # Bianchi: k_m R_ab = -(k_a R_bm + k_b R_ma) -> K^a = 2 eps^{abcd} R_mb (k_m R_cd)
        K6 = sum(np.einsum('abcd,bxy,cdxy->a', eps, A[m, t, s, s], B[t, t, s, s])*k2[m]+np.einsum('abcd,bxy,cdxy->a', eps, B[m, t, s, s], A[t, t, s, s])*k1[m] for m in M)
        r = lhs/((k1+k2)[:4]@K6); print('   %-22s bundle %s: density/(q.K6) = %s' % (name, lab, np.round(r, 8)))
        assert abs(r-1) < 1e-7
print('   so at degree six V^- - V^+ has a gauge-invariant primitive: E_{3/2} is allowed; at degree four it has not')

print('3. tau phi^4 at degree eight')
br = lambda a, b: a[0]*b[1]-a[1]*b[0]
e4 = np.zeros((4,)*4)
for q in itertools.permutations(range(4)): e4[q] = round(np.linalg.det(np.eye(4)[list(q)]))
def pol():
    m = cr(4, 4); return m-m.T
dual = lambda v: .5*np.einsum('ijkl,kl->ij', e4, v)
def d8(l, v):   # coefficient of prod (1/2 theta_i v~_i theta_i) in delta^8(sum lambda theta)
    d = g16.one()
    for al in range(2):
        for I in range(4):
            c = np.zeros(16, complex)
            for i in range(4): c[4*i+I] = l[i][al]
            d = g16.mul(c, d)
    s = g16.one()
    for i in range(4): s = g16.quad(v[i], 4*i, s)
    return top(g16, d, s)
def sq(m): return sum((br(m[a], m[b])*br(m[c], m[d]))**2 for a, b, c, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)))
gs = [X, Y, Z, 1j*np.eye(2)]
def mom(l, m): return np.array([l@g@np.array([m[1], -m[0]]) for g in gs])
rows, y = [], []; rowsE, yE = [], []
for _ in range(14):
    l, m = [cr(2) for _ in range(4)], [cr(2) for _ in range(4)]; v = [pol() for _ in range(4)]
    vm = d8(l, v)*sq(m); vp = d8(m, [dual(x) for x in v])*sq(l)
    P = [mom(l[i], m[i]) for i in range(4)]; assert max(abs(p@p) for p in P) < 1e-9
    O = [np.outer(p, p) for p in P]; dd = lambda i, j: .25*np.einsum('ijkl,ij,kl', e4, v[i], v[j])
    od = gg = tt = hhh = uu = 0
    for q in itertools.permutations(range(4)):
        a, b, c, d = (O[i] for i in q); w = dd(q[0], q[1])*dd(q[2], q[3])      # index pairs (I,I,J,J)
        od += w*np.einsum('abcd,ae,bf,ce,df', eps, a, b, c, d)
        gg += w*np.trace(a@c)*np.trace(b@d); tt += w*np.trace(a@b@c@d); hhh += w*np.trace(a@c@b@d); uu += w*np.trace(a@b)*np.trace(c@d)
    rows.append([od]); y.append(vm-vp); rowsE.append([gg, tt, hhh, uu]); yE.append(vm+vp)
x3, e3, _ = fit(rows, y); xE, eE, rE = fit(rowsE, yE); assert e3 < 1e-8 and eE < 1e-8
print('   V^- - V^+ = const * tr(Omega^4) p1 density, residual %.0e' % e3)
print('   V^- + V^+ on (G,T,H,U):', np.round(xE/xE[0], 6), ' rank', rE)
print('   each leg carries lambda_i^2 lambdatilde_i^2, so a primitive K has seven derivatives on four phi: no shift-invariant K')
s1, s2, s3 = sp.symbols('a b c'); assert sp.expand((s1*s2+s2*s3+s3*s1).subs(s3, -s1-s2)+(s1**2+s2**2+s3**2).subs(s3, -s1-s2)/2) == 0
print('   Schouten: one Bose-symmetric quartic in square brackets')

print('4. D-term int d^16theta G(tau,taubar)(W.W)^2')
# single tau: Qbar^8 acts on theta^8 only
def Wsq(g, off, k):      # state of theta-degree 2k: sum over pairings, SU(4) singlet (k=4)
    r = np.zeros(1 << g.n, complex)
    for (a, b), (c, d) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        v = {}
        for i, I in itertools.product(itertools.permutations(range(4)), itertools.permutations(range(4))):
            bits = [4*a+i[0], 4*a+i[1], 4*b+i[2], 4*b+i[3], 4*c+I[0], 4*c+I[1], 4*d+I[2], 4*d+I[3]]
            s = e4[i]*e4[I]; u = g.one()
            inv = sum(bits[x] > bits[y] for x in range(8) for y in range(x+1, 8)); w = sum(1 << b_ for b_ in bits)
            r[w] += s*(-1)**inv
    return r
rr = []
for _ in range(4):
    l, m = [cr(2) for _ in range(4)], [cr(2) for _ in range(4)]; v = [pol() for _ in range(4)]
    st = Wsq(g16, 0, 4)
    for al in range(2):
        for I in range(4):
            c = np.zeros(16, complex)
            for i in range(4): c[4*i+I] = m[i][al]
            st = g16.der(c, st)
    assert abs(st[1:]).max() < 1e-9*abs(st[0]); rr.append(st[0]/sq(m))
assert np.allclose(rr, rr[0]); print('   tau phi^4 from the D-term = const * V^- (ratio %s); taubar by conjugation' % np.round(rr[0], 6))
# tau, taubar and three phi left after phi_1 goes soft, with total transverse momentum zero
g20 = Gr(20)
def soft6(holo=False):
    l, m = [cr(2) for _ in range(3)], [cr(2) for _ in range(3)]; v1 = pol()
    P = sum(mom(l[i], m[i]) for i in range(3))
    perp = cr(6); perp5 = perp                     # tau: (p5par, perp), taubar: (p6par,-perp)
    # p5+p6=-P on the brane and p5par^2=p6par^2=-perp^2
    d = cr(4); d = d-(d@P)/(P@P)*P; M2 = -(perp@perp); d = d*np.sqrt((M2-(P@P)/4)/(d@d)+0j)
    p5, p6 = np.concatenate([-P/2+d, perp]), np.concatenate([-P/2-d, -perp]); assert abs(p5@p5)+abs(p6@p6) < 1e-7
    # identify the brane supercharge frame: zeta rows of chirality +/- with 2 x 4 labels via zeta zeta^T = p
    return l, m, v1, p5, p6
# frame map: lambda_alpha lambdatilde_beta delta^I_J must equal p_m SigU^m between the (2,4) and (2',4bar) blocks
l, m = cr(2), cr(2); p = np.concatenate([mom(l, m), np.zeros(6)])
Bl = lambda p: sum(p[a]*SigU[a] for a in range(10))[np.ix_(plus, minus)]
def split(rows, rep):                              # rows -> (alpha, I) by simultaneous weights of the Cartan rotations
    J = [(.25*(Gam[2*a]@Gam[2*a+1]-Gam[2*a+1]@Gam[2*a])*-1j) for a in range(5)]
    return [tuple(np.round(np.real(j[blk[r], blk[r]]), 2) for j in J) for r in rows]
wp, wm = split(plus, 0), split(minus, 0)
alp = sorted({w[:2] for w in wp}); Is = sorted({w[2:] for w in wp}); alm = sorted({w[:2] for w in wm})
Ip = {w: i for i, w in enumerate(Is)}; Im = {tuple(-x for x in w): i for i, w in enumerate(Is)}
def frame(p):
    """B[alpha,I;alphadot,J] with lower-dimensional part  s_I delta_IJ * p_{alpha alphadot}"""
    b = Bl(p); T = np.zeros((2, 4, 2, 4), complex)
    for i, w in enumerate(wp):
        for j, u in enumerate(wm): T[alp.index(w[:2]), Ip[w[2:]], alm.index(u[:2]), Im[u[2:]]] = b[i, j]
    return T
def open_leg(par):
    """lambda, lambdatilde (with frame signs) from a null brane momentum, read off zeta zeta^T = p"""
    T = frame(np.concatenate([par, np.zeros(6)])); sI = np.array([T[0, I, 0, I]/T[0, 0, 0, 0] for I in range(4)])
    for I, J in itertools.product(range(4), repeat=2):
        assert np.allclose(T[:, I, :, J], (I == J)*sI[I]*T[:, 0, :, 0], atol=1e-7)
    N = T[:, 0, :, 0]; lam = N[:, 0]/np.sqrt(N[0, 0]+0j); lt = N[0]/np.sqrt(N[0, 0]+0j)
    assert np.allclose(np.outer(lam, lt), N, atol=1e-7); return lam, lt, sI
def Dterm(soft_state, with_taubar=True):
    l, m, v1, p5, p6 = soft6(); z6 = takagi(Bl_full(p6)); ol = [open_leg(mom(l[i], m[i])) for i in range(3)]
    st = soft_state(v1)
    if not with_taubar: st = np.where(g20.w >> 12 == 0, st, 0)
    else:
        s2 = np.zeros_like(st); lo = g20.w < 4096; s2[(g20.w[lo]) | (255 << 12)] = st[lo]; st = s2
    norm = abs(st).max()
    for j, u in enumerate(wm):
        c = np.zeros(20, complex); ad, I = alm.index(u[:2]), Im[u[2:]]
        for i in range(3): c[4*i+I] = ol[i][1][ad]*ol[i][2][I]
        c[12:] = z6[minus[j]]; st = g20.der(c, st)
    for j, w in enumerate(wp):
        c = np.zeros(20, complex); a, I = alp.index(w[:2]), Ip[w[2:]]
        for i in range(3): c[4*i+I] = ol[i][0][a]
        c[12:] = z6[plus[j]]; st = g20.mul(c, st)
    return st, (l, m, v1, p5, p6), norm
def Bl_full(p): return sum(p[a]*SigU[a] for a in range(10))
def W3(v1):                                        # d/dW_1 of (W.W)^2: sum (v1.phi_i)(phi_j.phi_k)
    r = np.zeros(1 << 20, complex); dv = dual(v1)
    for a, b, c in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
        for (i, j) in itertools.combinations(range(4), 2):
            for q in itertools.permutations(range(4)):
                bits = [4*a+i, 4*a+j, 4*b+q[0], 4*b+q[1], 4*c+q[2], 4*c+q[3]]
                inv = sum(bits[x] > bits[y] for x in range(6) for y in range(x+1, 6))
                r[sum(1 << x for x in bits)] += dv[i, j]*e4[q]*(-1)**inv
    return r
st, kin, _ = Dterm(W3); sel = (g20.w >> 12 == 255)
cnt = np.array([[bin((w >> (4*i)) & 15).count('1') for i in range(3)] for w in range(4096)])
sca = np.zeros(1 << 20, bool); sca[(255 << 12)+np.nonzero((cnt == 2).all(1))[0]] = True
print('   tau taubar phi^3 remnant after phi_1 -> 0 at P_perp = 0: max %.3g (broken translations demand 0)' % abs(st[sca]).max())
assert abs(st[sca]).max() > 1e-3
st0, _, _ = Dterm(W3, False); print('   same with no taubar: %.1e' % abs(st0).max()); assert abs(st0).max() == 0
print('   conclusion: linear supersymmetry alone allows any G; broken translations impose d dbar G = 0')

print('5. neutral logarithm = U(1)_Y frame anomaly of the free D3 multiplet')
qs, qv = Fr(1, 2), Fr(1)                         # supercharge 1/2, phi 0, gaugino 1/2, photon 1
pT = qs*Fr(-4, 24)-qv*Fr(1, 2)*Fr(1, 3); pN = qs*Fr(1, 2)
print('   anomaly coefficient of F_Q/2pi: (p1T, p1N) =', pT, pN); assert pT == -pN
anom = pN*Fr(1, 2)                               # Q = dtau1/(2y)
wz = Fr(1, 48)*24*Fr(1, 4)                       # WZ tau1/48 -> -(1/2) log eta ; modular partner -(1/2)(1/4) log y
print('   beta = *d(A): needed |coeff| of dtau1/y from -(1/8)log y =', wz, '; anomaly gives', anom); assert anom == wz == Fr(1, 8)
y, t1, k, s = sp.symbols('y tau1 k s', positive=True)
Lap = lambda f: y**2*(sp.diff(f, y, 2)+sp.diff(f, t1, 2))
print('   4y^2 d dbar log y =', sp.simplify(Lap(sp.log(y))), ' (constant: a curvature, not a charged function)')

print('6. charged solutions')
h = sp.Function('h'); ek = sp.exp(2*sp.pi*sp.I*k*t1)
ode = sp.simplify(Lap(h(y)*ek)/ek/y**2); print('   harmonic, charge k:', sp.dsolve(ode, h(y)))
for name, f in (('y^-1/2', y**sp.Rational(-1, 2)), ('log y', sp.log(y)), ('1+c/y', 1+1/y)):
    print('   Laplacian of %s e^{2 pi i k tau}:' % name, sp.factor(sp.simplify(Lap(f*ek*sp.exp(-2*sp.pi*k*y))/(ek*sp.exp(-2*sp.pi*k*y)))))
u = lambda Y_: math.sqrt(Y_)*float(sp.besselk(1, 2*sp.pi*Y_))  # s=3/2, a=3/4
H = 1e-3; Y0 = .7; lhs = Y0**2*((u(Y0+H)-2*u(Y0)+u(Y0-H))/H**2-(2*math.pi)**2*u(Y0)); print('   LSWY (3.16) with a=3/4: u=sqrt(y)K_1 gives Laplacian/u = %.4f, so (3.16) alone does not force f_R harmonic' % (lhs/u(Y0)))
assert abs(lhs/u(Y0)-.75) < 1e-3

print('7. grade count with the tadpole B1 kept (grade 4)')
print('   charged 8 + cubic 12 + B1 4 - 2 x 8 =', 8+12+4-16, ': this graph does reach grade 8, but its free normal integral costs four powers')
print('ALL CHECKS PASSED')
