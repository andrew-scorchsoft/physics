"""D390 MAP-CALIBRATION: is m - b - t + (3/2)(s_b+s_t) zero between the string-field variables and the exact cylinder?
Units: exponent -h r0 - a r0^2 + J.W0, h=chi^2, a~g.  Powers of g at the D4F4 saddle: h,J ~ 1/2, r0 ~ -1/2, mu ~ -1/8, lambda ~ 3/8."""
import itertools
import mpmath as mp
import numpy as np
import sympy as sp
H, G = sp.Rational, sp.gamma

# ------------------------------------------------------------------ 1. vertices and maps, by genus and saddle power
# disc: (1/g) * prod(legs), mixed legs carry sqrt g each; annulus: g^0 * same.  w,chi: +-1/4.
W = dict(w=-H(1, 4), c=H(1, 4), m=-H(1, 8), l=H(3, 8), J=H(1, 2))
def ok(nw, nc, nm, nl, nJ):
    """leg numbers allowed by: changers in pairs, dotted spin, SU(4) centre"""
    return (nw+nm) % 2 == 0 and (nw+nl) % 2 == 0 and (nm-nl+2*nc) % 4 == 0
vis, inv = [], []
for X, nw, nc, nm, nl, nJ in itertools.product((1, 0), range(7), range(7), range(7), range(5), range(4)):
    if not ok(nw, nc, nm, nl, nJ):
        continue
    mix = (nw+nm)//2                                     # number of pairs of changers = power of g from leg norms
    p = -X+mix+nw*W['w']+nc*W['c']+nm*W['m']+nl*W['l']+nJ*W['J']
    if p != H(1, 2) or (mix == 0 and (X == 1 or nJ)):    # no changers: a disc is pure D(-1) (flat) or pure D3; F alone is a lone triplet
        continue
    if nJ % 2 and nw+nl == 0:
        continue
    (vis if mix-X == 0 else inv).append((X, nw, nc, nm, nl, nJ, mix-X))
assert vis and all(v[1]+v[3] == 2 or (v[0] == 0 and v[1]+v[3] == 0) for v in vis)
assert all(v[-1] >= 1 for v in inv)
print("1 visible at fixed chi (g^0), (X,w,chi,mu,lam,F):", [v[:6] for v in vis])
print("  invisible (g^1, g^2):", [v[:6]+('g^%d' % v[6],) for v in inv])
# maps  delta phi = phi-leg disc with its antifield: same counting, one leg traded for the antifield (no 1/g, no norm left over)
maps = {}
for f, (wt, tag) in dict(chi=(W['c'], 'c'), w=(W['w'], 'w'), mu=(W['m'], 'm'), lam=(W['l'], 'l')).items():
    base = dict(w=0, m=0)
    for nw, nc, nm, nl, nJ in itertools.product(range(6), range(6), range(5), range(5), range(3)):
        add = dict(w=nw, c=nc, m=nm, l=nl)
        add[tag] += 1                                    # include the antifield as a leg for the symmetry test
        if f in ('chi', 'w') and not ok(add['w'], add['c'], add['m'], add['l'], nJ):
            continue
        # antifield carries the conjugate SU(4) charge: for mu, lam use the field's own opposite charge
        ch = nm-nl+2*nc - dict(chi=2, w=0, mu=1, lam=-1)[f]
        if ch % 4 or (nw+nm+(f in ('w', 'mu'))) % 2 or (nw+nl+(f in ('w', 'lam'))) % 2:
            continue
        mixed = nw+nm+(f in ('w', 'mu'))
        if nJ and mixed == 0:
            continue                                     # a photon needs a D3 edge next to the D(-1)
        gp = H(nw+nm, 2)-(H(1, 2) if f in ('w', 'mu') else 0)
        rel = gp+nw*W['w']+nc*W['c']+nm*W['m']+nl*W['l']+nJ*W['J']-wt
        if 0 < rel <= 1:
            maps.setdefault(f, []).append((rel, gp, (nw, nc, nm, nl, nJ)))
chi_half = [m for m in maps['chi'] if m[0] == H(1, 2)]
assert all(m[2][4] == 0 for m in chi_half)                                     # no photon
assert min(m[0] for m in maps['chi'] if m[2][4]) == 1                          # first photon-dependent shift of chi: a whole power of g
assert sorted(m[2] for m in chi_half) == [(0, 0, 0, 2, 0), (0, 0, 2, 0, 0), (0, 3, 0, 0, 0), (2, 1, 0, 0, 0)]
# lam Sigma^a lam: dotted singlet (antisymmetric) x Sigma^a (antisymmetric) between anticommuting lambda: vanishes
lamlam = np.kron(np.array([[0, 1], [-1, 0]]), np.array([[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]]))
assert np.allclose(lamlam-lamlam.T, 0)                                         # symmetric matrix, so no Grassmann bilinear
assert [m[2] for m in chi_half if m[1] == 0] == [(0, 0, 0, 2, 0), (0, 3, 0, 0, 0)]   # at g^0 only chi^2 chi survives
print("  maps at half order, (w,chi,mu,lam,F):", {f: [m[2] for m in v if m[0] == H(1, 2)] for f, v in maps.items()})

# ------------------------------------------------------------------ 2. slopes, rows and the combination C
n = sp.symbols('n')
def sl(p, k, z=0, J2=0):                                  # insertion r0^p h^(p+1-J2) z^z (J^2)^J2, relative to T_k
    if J2:
        return H(2*k*(2*k+1))*G(2*k+4+p)/G(2*k+6) if k else sp.Integer(0)
    return sp.simplify(G(2*k+6+p)/G(2*k+6))*(2*k if z else 1)
Lf = lambda S: 3*(5*S[0]-7*S[1]+3*S[2])
def Cf(S, S1s, S2s):
    return 15*S[0]-H(21, 2)*(S[1]+S1s)+9*S2s
m, b, t, sb, st, a = sp.symbols('m b t s_b s_t a')
rows = [m-4*a+sb+st, m+2*b-8*a+st, m+4*b-12*a]
assert sp.expand(Cf(rows, m+2*t-8*a+sb, m+2*b+2*t-12*a)-3*(m-b-t)-H(9, 2)*(sb+st)) == 0
# a common vector field chi -> chi(1+a h), density d^6chi: insertion 8h - 2h^2 r0
S = [sp.expand(8*sl(0, k)-2*sl(1, k)) for k in range(3)]
assert S == [-4, -8, -12] and Lf(S) == 0
# photon-dependent vector field chi -> chi(1+kappa J^2 r0): zero integral at every n, but C is NOT blind to it
S = [sp.expand(6*sl(1, k, J2=1)-2*sl(2, k, J2=1)) for k in range(3)]
gauss = 6-2*3                                            # <h r0> = 3 in the chi Gaussian: the integrated amplitude does not move
assert gauss == 0 and S[0] == 0 and Lf(S) == -96, (S, Lf(S))
print("2 C -> C + 3(m-b-t) + (9/2)(s_b+s_t); common field: 0.  A field chi J^2 r0 would leave c_half alone and shift C by", Lf(S))

# ------------------------------------------------------------------ 3. eight lambda: every visible vertex, reduced exactly at fixed w
rng = np.random.default_rng(5)
sg = [np.array(q, complex) for q in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
e2 = np.array([[0, 1], [-1, 0]], complex)
def S6(v):
    p, q, r = v[0]+1j*v[1], v[2]+1j*v[3], v[4]+1j*v[5]; c = np.conj
    return np.array([[0, p, q, r], [-p, 0, c(r), -c(q)], [-q, -c(r), 0, c(p)], [-r, c(q), -c(p), 0]])
Sb = lambda v: -S6(v).conj()                              # S6 Sb = h
v = rng.normal(size=6); assert np.allclose(S6(v)@Sb(v), (v@v)*np.eye(4)), S6(v)@Sb(v)
def quad(chi, w, wb, k4=0, mix=None):
    """order mub(4) mu(4) lam(1,A) lam(2,A):  mub S mu + mub^A w_a lam_aA + mu^A wb_a lam_aA"""
    M = np.zeros((16, 16), complex)
    M[:4, 4:8] = S6(chi)*(1+k4)
    for al in range(2):
        M[:4, 8+4*al:12+4*al] = w[al]*np.eye(4); M[4:8, 8+4*al:12+4*al] = wb[al]*np.eye(4)
    return M-M.T
def data():
    w = rng.normal(size=2)+1j*rng.normal(size=2); chi = rng.normal(size=6); J = rng.normal(size=3)
    wl = w; wbl = e2@w.conj()                             # lower both dotted indices
    return wl, wbl, chi, J
coef = {}
for trial in range(3):
    w, wb, chi, J = data(); h = chi@chi; r0 = (w.conj()@w).real
    Wv = np.array([w.conj()@s@w for s in sg]).real; Js = sum(x*s for x, s in zip(J, sg))
    jW = J@Wv
    M0 = quad(chi, w, wb); inv0 = np.linalg.inv(M0)
    dlog = lambda d: .5*np.trace(inv0@d)
    lin = lambda w1, wb1: quad(0*chi, w1, wb1)
    res = {'h mu chi mu': dlog(quad(chi, w, wb)-lin(w, wb))*h/h,
           'h mu w lam': dlog(lin(w, wb)),                                   # times h
           'mu (F w) lam': dlog(lin(Js@w, e2@(Js@w).conj()))*r0/jW}
    lam = np.zeros((16, 16), complex)                                        # lam chi lam . W: symmetric in dotted indices
    Wsym = np.outer(w, wb)+np.outer(wb, w)
    for al, be in itertools.product(range(2), repeat=2):
        lam[8+4*al:12+4*al, 8+4*be:12+4*be] = Wsym[al, be]*Sb(chi)
    lam = (lam-lam.T)/2
    res['W lam chi lam'] = dlog(lam)/h
    g = -inv0                                                                 # <psi psi> up to an overall sign that squares away
    q4 = 0
    for A, B, al, be in itertools.product(range(4), range(4), range(2), range(2)):
        if al != be:
            i, j, k_, l_ = A, 4+B, 8+4*al+A, 8+4*be+B
            q4 += e2[al, be]*(g[i, j]*g[k_, l_]-g[i, k_]*g[j, l_]+g[i, l_]*g[j, k_])
    res['mu mu lam lam'] = q4*r0
    for k_, x in res.items():
        coef.setdefault(k_, []).append(x)
for k_, x in coef.items():
    assert np.allclose(x, x[0]), (k_, x)
coef = {k_: complex(x[0]) for k_, x in coef.items()}
assert abs(coef['h mu chi mu']) < 1e-9 and np.isclose(coef['h mu w lam'], 8) and np.isclose(coef['mu (F w) lam'], 8), coef
print("3 reduced fermion vertices (units h, h, F.W/r0, h, 1/r0):", {k_: round(float(x.real), 6) for k_, x in coef.items()})
# each visible vertex -> (p, q, z, J2): all obey L = 3(5S0-7S1+3S2) with the chi Gaussian
chiG = lambda q: G(3+q)/G(3)
table = {'h^2 r0': (1, 0, 0), 'h (const)': (0, 0, 0), '1/r0': (-1, 0, 0), 'h F.W': (0, 1, 0), 'F.W/r0': (-1, 1, 0), 'F^2 r0': (1, 0, 1)}
DEF = {}
for nm, (p, z, j2) in table.items():
    Sn = [sp.simplify(sl(p, k, z, j2)) for k in range(3)]
    q = 0 if j2 else p+1
    c = chiG(q); D, E, F = (c if z else 0), (c if j2 else 0), (c if not z and not j2 else 0)
    DEF[nm] = (D, E, F)
    assert Lf(Sn) == F-2*D+2*E, nm
    print("   %-10s S_n = %-22s (D,E,F) = (%s,%s,%s)  L = %s" % (nm, Sn, D, E, F, F-2*D+2*E))
# zero slopes fix (D,E,F) exactly up to two frames: (1,0,2) from w->(1+z h)w and (1,1,0) from w->(1+beta F)w
Smat = sp.Matrix([[sl(p, k, z, j2) for (p, z, j2) in table.values()] for k in range(3)])
img = sp.Matrix([list(sp.Matrix([DEF[nm] for nm in table]).T*vv) for vv in Smat.nullspace()])
assert Smat.rank() == 3 and img.rank() == 2 and sp.Matrix.vstack(img, sp.Matrix([[1, 0, 2], [1, 1, 0]])).rank() == 2
print("  S_0=S_1=S_2=0 leaves (D,E,F) in span{(1,0,2),(1,1,0)}: pure choices of w, each with L=0")
# frames (with their Berezinians) never move S_n
def total(d):
    return [sp.nsimplify(sum(c*sl(*(table[k_][0], k, table[k_][1], table[k_][2])) for k_, c in d.items())) for k in range(3)]
z_, be = sp.symbols('z beta')
frames = {'w->(1+z h)w': {'h^2 r0': -2, 'h F.W': 2, 'h (const)': 8+4},
          'w->(1+beta F)w': {'h F.W': -2, 'F^2 r0': 2, 'F.W/r0': 8},
          'lam->(1+l h)lam': {'h (const)': 8-8}, 'mu->(1+u h)mu': {'h (const)': 8-8}}
for nm, d in frames.items():
    assert total(d) == [0, 0, 0], (nm, total(d))
# mu -> mu + chi w lam: moves  h mu w lam  against  W lam chi lam, no Jacobian
w, wb, chi, J = data(); M0 = quad(chi, w, wb)
T = np.eye(16, dtype=complex); ep = 1e-6
B = Sb(chi)
N = np.zeros((16, 16), complex)
for al in range(2):
    N[4:8, 8+4*al:12+4*al] = B*w[al]; N[:4, 8+4*al:12+4*al] = B*wb[al]
T1 = T+ep*N; h = chi@chi
lam = np.zeros((16, 16), complex); Wsym = np.outer(w, wb)+np.outer(wb, w)
for al, bt in itertools.product(range(2), repeat=2):
    lam[8+4*al:12+4*al, 8+4*bt:12+4*bt] = Wsym[al, bt]*B
lam = (lam-lam.T)/2
dM = (T1.T@M0@T1-M0)/ep
assert np.allclose(dM, h*quad(0*chi, w, wb)-2*lam, atol=1e-4) and abs(np.linalg.det(T1)-1) < 1e-12
assert np.isclose(coef['h mu w lam']-2*coef['W lam chi lam'], 0)
print("  frames w(1+zh), w(1+beta F), lam(1+lh), mu(1+uh), mu+chi w lam: S_n unmoved at fixed chi, n=0,1,2")

# ------------------------------------------------------------------ 4. closing the loop inside the reduced integral
mp.mp.dps = 30
cA, cB, cC, cD, cE, cF = [mp.mpf(x) for x in ('0.7', '-1.3', '0.4', '0.9', '-0.6', '1.1')]
mom = lambda p, X: mp.quad(lambda r: r**p*mp.e**(-X*r-r*r), [0, 2/X, 10/X, 40/X, 120/X])
def t1_over_t0(k, X):
    base = mom(5+2*k, X); M = lambda p: mom(5+2*k+p, X)/base
    low = (mom(3+2*k+1, X)/base)*2*k*(2*k+1) if k else 0
    return cA*M(1)+cB*M(3)+2*k*cC*M(1)+2*k*cD*X/3+cE*low+cF*X/3
Sl = []
for k in range(3):
    f = lambda X: t1_over_t0(k, X)/X
    x1, x2 = mp.mpf(200), mp.mpf(400)
    Sl.append((4*f(x2)-f(x1))/3)                         # next power is X^-2 (A, C and the quartic)
yrow = lambda k: cA+(k+2)*cB+2*k*cC+(2*k*cD+2*k*(2*k+1)*cE+cF)/(k+1)
L_ = Lf(Sl)
assert abs(L_-(cF-2*cD+2*cE)) < 1e-6
assert abs((L_+6*yrow(1)-3*yrow(0))/3-yrow(2)) < 1e-6
print("4 large-chi slopes of the reduced integral see D,E,F only; with rho0,rho1 they return y_2 =", mp.nstr(yrow(2), 8))
print("  invisible terms alone: c_half/m2 = A + 4B + 4C, but linear in n, so removed by the two protected rows")
nn = sp.symbols('A B C'); yy = lambda k: nn[0]+(k+2)*nn[1]+2*k*nn[2]
assert sp.expand(yy(2)-2*yy(1)+yy(0)) == 0

# ------------------------------------------------------------------ 5. the disc {F, w, w+, chi, chi}: direct
# (a) closed form: w at coincidence, D(-1) moved to chi for a strip of length l, flux eps on.  DD and ND directions factorise.
#     G(l) = e^{-l(h-eps)} (1-e^{-l})^{2h};  K = 1/int G = Gamma(1+3h-eps)/(Gamma(h-eps) Gamma(1+2h))
h_, ee, x = sp.symbols('h epsilon x')
K = (h_-ee)*G(1+3*h_-ee)/(G(1+h_-ee)*G(1+2*h_))
ser = sp.expand(sp.series((K/(h_-ee)).subs({h_: x*h_, ee: x*ee}), x, 0, 3).removeO())
assert sp.simplify(ser.coeff(x, 0)) == 1 and sp.simplify(ser.coeff(x, 1)) == 0
assert sp.simplify(ser.coeff(x, 2)-sp.pi**2/3*h_*(h_-ee)) == 0
for hh, e_ in ((.3, .1), (.2, .05)):
    num = mp.quad(lambda l: mp.e**(-l*(hh-e_))*(1-mp.e**(-l))**(2*hh), [0, 1, 5, 20, 100, 400])
    assert abs(1/num-K.subs({h_: hh, ee: e_}).evalf()) < 1e-8
print("5a K(h,eps) = (h-eps)[1 + 0 + (pi^2/3) h(h-eps) + ...]: no chi^2 F.W and no chi^4 r0 in this section")
# (b) with a cut: marks chi chi on the D(-1) edge (strip correlator 1/(4 sinh^2(u/2)) = sum k e^{-k|u|}), F on the D3 edge, cut at level N
def Keff(h, e_, N):
    f = lambda l: mp.e**(-l*(h-e_)-2*h*mp.fsum((1-mp.e**(-k*l))/k for k in range(1, N+1)))
    return 1/mp.quad(f, [0, .1, 1, 5, 20, 100, 300, 1500, 6000])
mp.mp.dps = 20
for N in (1, 4):
    HN = mp.fsum(mp.mpf(1)/k for k in range(1, N+1)); res = []
    for s in (mp.mpf('.006'), mp.mpf('.003')):
        A_, B_ = Keff(s*2, s, N)/(s*s), Keff(s*3, s, N)/(s*s)   # K = h-eps + k1 h^2 + k2 h eps + k3 eps^2, k3 from h=3: three rays
        C_ = Keff(s*4, s, N)/(s*s)
        rhs = mp.matrix([A_-1/s, B_-2/s, C_-3/s]); mat = mp.matrix([[4, 2, 1], [9, 3, 1], [16, 4, 1]])
        res.append(mp.lu_solve(mat, rhs))
    k1, k2, k3 = [2*res[1][i]-res[0][i] for i in range(3)]
    assert abs(k1-2*HN) < .05*HN and abs(k2+2*HN) < .05*HN and abs(k3) < .05*HN, (N, k1, k2, k3)
    print("  b cut at level %d: chi^4 r0: %s, chi^2 F.W: %s, F^2 r0: %s; expected +-2H_N = %s" % (N, mp.nstr(k1, 4), mp.nstr(k2, 4), mp.nstr(k3, 2), mp.nstr(2*HN, 4)))
# (c) a second method: matrices.  One DD oscillator with a displacement, one ND complex oscillator with a first-order flux term that also makes pairs
def matK(h, e_, nd=9):
    a1 = np.diag(np.sqrt(np.arange(1, nd)), 1); n1 = a1.T@a1; I = np.eye(nd); c = np.sqrt(2*h)
    Hc = h*I+(a1.T+c*I)@(a1+c*I)                           # exact displaced oscillator: ground weight h, occupation 2h
    ba = np.diag(np.sqrt(np.arange(1, 5)), 1); I5 = np.eye(5); u, d = np.kron(ba, I5), np.kron(I5, ba)
    Hf = .5*(u.T@u+d.T@d)-e_*np.eye(25)+e_*(u.T@u-d.T@d)+.7*e_*(u@d+u.T@d.T)
    full = np.kron(Hc, np.eye(25))+np.kron(I, Hf)
    e0 = np.zeros(full.shape[0]); e0[0] = 1
    Ke = 1/np.linalg.solve(full, e0)[0]
    Q = full[1:, 1:]
    s1, l1 = np.linalg.slogdet(full); s2, l2 = np.linalg.slogdet(Q)
    assert abs(Ke-s1*s2*np.exp(l1-l2)) < 1e-7*abs(Ke)+1e-12 # light factor times heavy factor = the full determinant (Schur)
    return Ke
out = []
for s in (.004, .002):
    rhs = [matK(s*p, s)/s**2-(p-1)/s for p in (2, 3, 4)]
    out.append(np.linalg.solve([[4, 2, 1], [9, 3, 1], [16, 4, 1]], rhs))
k1, k2, k3 = 2*out[1]-out[0]
assert abs(k1-2) < .05 and abs(k2+2) < .05, (k1, k2, k3)
print("  c matrices, one DD mode: chi^4 r0 %.3f, chi^2 F.W %.3f (sum %.1e)" % (k1, k2, k1+k2))
# (d) what b and the light part of m are, in any cut: K=(h-F)(1+zh) is the frame w->(1+zh/2)w; slopes vanish once its Jacobian is restored
zf = {'h^2 r0': -1, 'h F.W': 1}
bare = total(zf)
assert [sp.simplify(x-(-2-4)) for x in bare] == [0, 0, 0]  # -2 from two complex w, -4 from r0^4 (w in mu w lam): common to all rows
print("  d bare light integral with that kinetic term: slopes", bare, "- the same in every row, so it is pure m and b=0")

# ------------------------------------------------------------------ 6. gauge volume
# delta w = i eps (1 + c1 h + c2 a r0 - c3 J.s) w. The identity operator is topological on a physical w, i.e. at h = eps_w (h=J, h=0).
c1, c3, hh, JJ = sp.symbols('c1 c3 hh JJ')
sol = sp.solve(sp.Poly((c1*hh-c3*JJ).subs(JJ, hh), hh).coeffs(), c3, dict=True)[0]
assert sp.simplify((c1*hh-c3*JJ).subs(sol)-c1*(hh-JJ)) == 0
print("6 the correction to the gauge parameter is c1 (h-J.s) w = c1 dS/dwbar: a trivial symmetry, so no h in the gauge volume")
print("all passed")
