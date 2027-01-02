"""Checks for SEALED-TAU.md. Self-contained: numpy, scipy, sympy, mpmath. Runs in seconds.
Each block states what it does and does not show; the assumptions are listed in the note."""
import itertools, numpy as np, sympy as sp, mpmath as mp
from scipy.linalg import sqrtm
rng = np.random.default_rng(11)
crand = lambda *n: rng.normal(size=n) + 1j*rng.normal(size=n)
EPS = np.array([[0, 1], [-1, 0]], complex)

# ---------- Grassmann helpers (dict: sorted tuple of generators -> coefficient) ----------
def gmul(a, b):
    out = {}
    for m, x in a.items():
        for n, y in b.items():
            if set(m) & set(n): continue
            w = list(m+n); sgn = (-1)**sum(w[i] > w[j] for i in range(len(w)) for j in range(i+1, len(w)))
            k = tuple(sorted(w)); out[k] = out.get(k, 0) + sgn*x*y
    return out
def gdiff(a, form):                 # form: {generator: coeff}; left derivative
    out = {}
    for m, x in a.items():
        for g, c in form.items():
            if g in m:
                i = m.index(g); k = m[:i]+m[i+1:]; out[k] = out.get(k, 0) + (-1)**i*c*x
    return out
def gadd(*xs):
    out = {}
    for x in xs:
        for k, v in x.items(): out[k] = out.get(k, 0)+v
    return out

# ---------- 1. Four-photon D-term: linear supersymmetry alone leaves f_4 free ----------
# theta_{iI} is generator 4*i+I.  S4 = the unique Bose-symmetric singlet in (theta_i^2)^4.
def lc(p): return (-1)**sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4))
def pair(i, j):
    return gadd(*[{tuple(sorted((4*i+p[0], 4*i+p[1])))+tuple(sorted((4*j+p[2], 4*j+p[3]))):
                   lc(p)*(1 if p[0] < p[1] else -1)*(1 if p[2] < p[3] else -1)/4} if i < j else {}
                  for p in itertools.permutations(range(4))])
S4 = gadd(gmul(pair(0, 1), pair(2, 3)), gmul(pair(0, 2), pair(1, 3)), gmul(pair(0, 3), pair(1, 2)))
ratios = []
for _ in range(4):
    lt = crand(4, 2); F = S4
    for I in range(4):
        for a in range(2): F = gdiff(F, {4*i+I: lt[i, a] for i in range(4)})
    br = lambda i, j: lt[i, 0]*lt[j, 1]-lt[i, 1]*lt[j, 0]
    inv = (br(0, 1)*br(2, 3))**2+(br(0, 2)*br(1, 3))**2+(br(0, 3)*br(1, 2))**2
    ratios.append(F[()]/inv)
assert abs(ratios[0]) > 1e-3 and np.allclose(ratios, ratios[0])
print("1. Qbar^8 (theta^2)^4 = %.3f ([12]^2[34]^2+perms): nonzero, so tau, taubar-tau dressings of D4F4 are D-terms" % ratios[0].real)

# ---------- 2. One bulk, three open: f_4 = f_1 ----------
# amplitude = DBI amplitude x G(s,t,u); G = a(s2+t2+u2)+b(s+t+u)^2.  Leg 1 soft; exact covariant answer t^2 to O(p1).
s, t, u, a, b, g, c, f1, f2, e = sp.symbols('s t u a b g c f1 f2 e')
def soft1(G): return sp.series(sp.expand(G.subs({s: e*s, u: e*u})), e, 0, 2).removeO()
G4 = a*(s**2+t**2+u**2)+b*(s+t+u)**2
sol = sp.solve(sp.Poly(sp.expand(soft1(G4)-f1*t**2), s, t, u, e).coeffs(), [a, b], dict=True)
assert sol == [{a: f1, b: 0}]
# after eliminating eta with Q, the only Qbar-closed odd form is chi_I=[23]th1+[31]th2+[12]th3, whose square is LSWY (2.42)
lt3 = crand(3, 2); bb = lambda i, j: lt3[i, 0]*lt3[j, 1]-lt3[i, 1]*lt3[j, 0]
assert np.linalg.matrix_rank(lt3.T) == 2 and np.allclose(bb(1, 2)*lt3[0]+bb(2, 0)*lt3[1]+bb(0, 1)*lt3[2], 0)
# next order (D4RF2, non-harmonic): the stu term is invisible to the soft theorem
G6 = a*s*t*u+b*(s+t+u)*(s**2+t**2+u**2)+c*(s+t+u)**3
sol6 = sp.solve(sp.Poly(sp.expand(soft1(G6)-f2*t**3), s, t, u, e).coeffs(), [a, b, c], dict=True)[0]
assert a not in sol6 and sol6 == {b: sp.Rational(3, 2)*f2, c: -f2/2}
print("2. soft rule forces f_4=f_1 at first order; at the next order the D6F4 coefficient stays free")

# ---------- 3. Two bulk, one open: f_1 = f_R ----------
def tilde(q):
    Q = np.zeros((4, 4), complex)
    for p in itertools.permutations(range(4)): Q[p[0], p[1]] += lc(p)*q[p[2], p[3]]/2
    return Q
def pf(q): return q[0, 1]*q[2, 3]-q[0, 2]*q[1, 3]+q[0, 3]*q[1, 2]
def asym(): m = crand(4, 4); return m-m.T
def zeta(k, q):
    S = np.block([[np.kron(EPS, q), np.kron(k, np.eye(4))], [np.kron(k.T, np.eye(4)), np.kron(EPS, tilde(q))]])
    assert np.allclose(S, S.T)
    w = np.linalg.svd(S, compute_uv=False); assert w[8] < 1e-8*w[0]
    R = rng.normal(size=(16, 8)); z = S@R@sqrtm(np.linalg.inv(R.T@S@R))
    assert np.allclose(z@z.T, S, atol=1e-6*abs(S).max()); return z[:8], z[8:]
def sgn_null():      # sign in det k = sg * Pf q that makes the bulk leg null
    k, q = crand(2, 2), asym()
    for sg in (1, -1):
        q1 = q*np.sqrt(sg*np.linalg.det(k)/pf(q)+0j)
        S = np.block([[np.kron(EPS, q1), np.kron(k, np.eye(4))], [np.kron(k.T, np.eye(4)), np.kron(EPS, tilde(q1))]])
        w = np.linalg.svd(S, compute_uv=False)
        if w[8] < 1e-9*w[0]: return sg
SG = sgn_null()
def kin21(t2=None):
    l, lt_ = crand(2), crand(2); L = np.outer(l, lt_); k1 = crand(2, 2)
    if t2 is not None:            # tune det(k2) = SG*t2 by rescaling l
        d0 = np.linalg.det(k1); d1 = np.linalg.det(k1+L)-d0
        r = (SG*t2-d0)/d1; lt_ = lt_*r; L = L*r
    k2 = -k1-L; q = []
    for i, k in enumerate((k1, k2)):
        m = asym(); tt = SG*np.linalg.det(k)
        if abs(tt) > 1e-2: q.append(m*np.sqrt(tt/pf(m)+0j))
        else:                     # stay regular as t -> 0: shift one entry
            m[2, 3] += (tt-pf(m))/m[0, 1]; m[3, 2] = -m[2, 3]; q.append(m)
    return l, lt_, k1, k2, q[0], q[1]
def chi(z2, lt_):                 # Qbar-closed form  theta + C eta_2
    return (-np.linalg.solve(z2[1], np.kron(lt_[:, None], np.eye(4)))).T
for _ in range(3):
    l, lt_, k1, k2, q1, q2 = kin21(); z1, z2 = zeta(k1, q1), zeta(k2, q2); t1, t2 = pf(q1), pf(q2)
    C = chi(z2, lt_); Lam = np.kron(l[:, None], np.eye(4))
    N = np.eye(4)-C@np.linalg.solve(z2[0], Lam)      # theta part after trading eta_2 for eta_1
    assert np.allclose(N, (t1/t2)*np.eye(4))
    assert np.isclose(np.linalg.det(z1[0])**2, t1**4)  # eta_1^8 component of delta^8(Q) is +-t1^2
print("3a. Two-bulk-one-open amplitude is fixed by one vector beta = A(taubar,tau,phi_i), symmetric under 1<->2")
# beta = q1 P(t1,t2,S)+q2 P(t2,t1,S).  Soft rule for the covariant operator with two-point value fR t^2: q1 t2^2+q2 t1^2+O(l^2)
T, d, Sg, fR = sp.symbols('T d S fR'); co = sp.symbols('c1:7')
P = lambda x, y: co[0]*x**2+co[1]*x*y+co[2]*y**2+co[3]*Sg*x+co[4]*Sg*y+co[5]*Sg**2
cond = sp.series((P(T+e*d, T-e*d)-fR*(T-e*d)**2), e, 0, 2).removeO()
sl = sp.solve(sp.Poly(sp.expand(cond), T, d, Sg, e).coeffs(), co, dict=True)[0]
t1s, t2s = sp.symbols('t1 t2')
Pgen = sp.expand(P(t1s, t2s).subs(sl)); free = list(Pgen.free_symbols-{t1s, t2s, fR})
assert len(free) == 1
rest = sp.factor(Pgen-fR*t2s**2)
assert sp.simplify(rest/(t1s-t2s)**2).free_symbols <= set(free) | {fR}   # leftover is x (t1-t2)^2, x constant
# pole test in taubar(1) - eta_2^2 - photon component: coefficient matrix C^T beta~ C
def comp(beta, C): return C.T@tilde(beta)@C
vals = []
for tt in (1e-2, 1e-3, 1e-4):
    l, lt_, k1, k2, q1, q2 = kin21(tt); z2 = zeta(k2, q2); t1, t2 = pf(q1), pf(q2); C = chi(z2, lt_)
    S_ = pf(q1+q2)
    good = comp(q1*t2**2+q2*t1**2, C); bad = comp((q1+q2)*(t1-t2)**2, C); dbi = comp((q1*t2+q2*t1)/S_, C)
    vals.append((abs(good).max()*abs(t2)/abs(t1)**2, abs(bad).max()*abs(t2)**2, np.linalg.norm(good-t1**2*dbi)/np.linalg.norm(good)))
# same kinematics, two values of t2, to read off the pole orders
def order(which):
    st = rng.bit_generator.state; r = []
    for tt in (1e-3, 1e-4):
        rng.bit_generator.state = st
        l, lt_, k1, k2, q1, q2 = kin21(tt); z2 = zeta(k2, q2); t1, t2 = pf(q1), pf(q2); C = chi(z2, lt_)
        M = comp({'good': q1*t2**2+q2*t1**2, 'bad': (q1+q2)*(t1-t2)**2}[which], C)
        r.append(np.sqrt(abs(np.trace(M@M.conj().T))))
    return np.log10(r[1]/r[0])
og, ob = order('good'), order('bad')
print("3b. pole order at t2=0: allowed structure %.2f, leftover structure %.2f; residue/DBI-t1^2 mismatch %s" % (og, ob, ["%.1e" % v[2] for v in vals]))
assert ob > og+0.9 and vals[-1][2] < 1e-2 and vals[-1][2] < vals[0][2]

# ---------- 4. Disc amplitudes (input used only as a test): all three equal zeta(2)/4 ----------
z2_, z3_, z4_, z5_ = sp.symbols('z2 z3 z4 z5'); X, Y = sp.symbols('X Y')
lg = lambda p, q: sum(z*(p**n+q**n-(p+q)**n)/n for n, z in ((2, z2_), (3, z3_), (4, z4_), (5, z5_)))
def ser(expr, n):
    return sp.series(sp.exp(expr.subs({X: e*X, Y: e*Y, s: e*s, t: e*t}, simultaneous=True)), e, 0, n+1).removeO()
B12 = sp.expand(ser(sum(z*((2*X)**n-2*X**n)/n for n, z in ((2, z2_), (3, z3_), (4, z4_)))  .subs(X, X/2), 3))
fd1, fd2 = B12.coeff(e, 2)/X**2, B12.coeff(e, 3)/X**3                # Gamma(1-T)/Gamma(1-T/2)^2
Br = sp.expand(ser(lg(X, -Y/4), 2)).coeff(e, 2)                       # closed channel in open-string units: -S/4
fdR = sp.simplify(Br/(X*Y))
uu = -s-t
def order_n(n):
    ex = sp.expand(ser(lg(s, t), n)).coeff(e, n); tot = 0
    for p, q in ((s, t), (t, uu), (uu, s)):
        tot += sp.cancel(ex.subs({s: p, t: q}, simultaneous=True)/(p*q))
    return sp.factor(sp.simplify(tot))
F4 = order_n(2); D4F4 = sp.simplify(order_n(4)/F4/(s**2+t**2+uu**2)); D6F4 = sp.simplify(order_n(5)/F4/(s*t*uu))
ev = lambda x: float(x.subs({z2_: sp.zeta(2), z3_: sp.zeta(3), z4_: sp.zeta(4), z5_: sp.zeta(5)}))
assert np.allclose([ev(fd1), ev(fdR), ev(D4F4)], float(sp.zeta(2)/4))
assert order_n(3) == 0 and np.isclose(ev(D6F4), float(sp.zeta(3))) and np.isclose(ev(fd2), float(sp.zeta(3)/4))
assert not np.isclose(ev(D6F4), 3*ev(fd2))      # power-sum relation fails at the next order, as block 2 allows
print("4. disc: f_R=f_1=f_4=zeta(2)/4; next order D6F4 is zeta(3), not 3 f_2")

# ---------- 5. No local tau-taubar R^2 supervertex at p^4 ----------
# Kinematics in a (2+1)-plane: zeta_i=(x_i,y_i) x 1_8; 4 copies Q=x.eta, Qbar=x.d/deta (x.x=0), 4 more with y.
def nullity(deg_x, ncopy, deg_eta):    # dimension of polynomial Ward solutions mod x.x, sampled on the cone
    gens = [(A, i) for A in range(ncopy) for i in range(4)]
    forms = list(itertools.combinations(range(len(gens)), deg_eta)); idx = {f: n for n, f in enumerate(forms)}
    mons = list(itertools.combinations_with_replacement(range(4), deg_x)); rows = []; ev_ = []
    npts = 30 if deg_x < 4 else 45
    for _ in range(npts):
        x = crand(4); x[3] = np.sqrt(-(x[:3]**2).sum()+0j); m = np.array([np.prod(x[list(k)]) for k in mons]); ev_.append(m)
        for A in range(ncopy):
            up, dn = {}, {}
            for f, n in idx.items():
                for i in range(4):
                    G = 4*A+i
                    if G in f: j = f.index(G); dn.setdefault(f[:j]+f[j+1:], []).append((n, (-1)**j*x[i]))
                    else:
                        k = tuple(sorted(f+(G,))); up.setdefault(k, []).append((n, (-1)**k.index(G)*x[i]))
            for eqs in (up, dn):
                for lst in eqs.values():
                    r = np.zeros((len(forms), len(mons)), complex)
                    for n, v in lst: r[n] += v*m
                    rows.append(r.ravel())
        if len(rows) > 6000: R = np.linalg.qr(np.array(rows), mode='r'); rows = list(R)
    R = np.array(rows); w = np.linalg.svd(R, compute_uv=False)
    null = R.shape[1]-(w > 1e-9*w[0]).sum()
    r_ring = np.linalg.matrix_rank(np.array(ev_), tol=1e-9)
    return null-(len(mons)-r_ring)*len(forms)
assert nullity(1, 1, 1) == 1 and nullity(1, 1, 3) == 1 and nullity(1, 1, 2) == 0
assert nullity(2, 1, 2) == 6                    # two-forms cost x^2 alone: (2,0)x(0,2)
assert nullity(2, 2, 4) == 4                    # but only balanced +- pairs at x^2 for two copies: (1,3),(3,1),(+,-),(-,+)
# soft leg 1: state must be all-copies-without eta_1 (c0) or all-with (c8); |u>=(+ + -), |v>=(+ - -)
def soft_solutions(deg):                        # degree in x (and y) per sector: p^4 <-> 4, p^6 <-> 6, p^8 <-> 8
    uv = [np.array([1.]), np.array([1.])]
    for _ in range(8): uv = [np.kron(uv[0], [1, 1]), np.kron(uv[1], [1, -1])]
    bad = []
    for n, w in enumerate(itertools.product((1, -1), repeat=8)):
        for sec in (w[:4], w[4:]):
            if max(2*sec.count(1), 2*sec.count(-1)) > deg: bad.append(n); break
    M = np.array([uv[0][bad], uv[1][bad]]).T if bad else np.zeros((1, 2))
    return 2-np.linalg.matrix_rank(M)
assert [soft_solutions(k) for k in (4, 6, 8)] == [0, 0, 2]
print("5. tau-taubar dressing has no local supervertex at p^4 or p^6; obstruction disappears at p^8 (D-term order)")

# ---------- 6. Fourier modes ----------
y, kk = sp.symbols('y k', positive=True)
assert sp.simplify(y**2*(sp.diff(sp.exp(-2*sp.pi*kk*y), y, 2)-(2*sp.pi*kk)**2*sp.exp(-2*sp.pi*kk*y))) == 0
mode = lambda s_, Y: mp.sqrt(Y)*mp.besselk(s_-mp.mpf(1)/2, 2*mp.pi*Y)*mp.exp(2*mp.pi*Y)*2
assert abs(mode(1, 1)-1) < 1e-12 and abs(mode(1, 3)-1) < 1e-12
w = mode(mp.mpf(3)/2, 5); assert abs((w-1)*5-3/(16*mp.pi)) < 1e-3 and abs(w-1) > 1e-3   # bulk R^4, a=3/4
assert sp.simplify(y**2*sp.diff(sp.log(y), y, 2)) == -1
print("6. a=0: pure exp(-2 pi|k|y); a=3/4 control has 1+3/(16 pi|k|y)+...\nALL CHECKS PASS")
