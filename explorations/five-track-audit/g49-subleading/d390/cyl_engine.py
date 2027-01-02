"""Chiral (doubled) D(-1)/D3 cylinder correlators for check_cylinder.py and long_cylinder.py.
Flat coordinate u ~ u+1 ~ u+tau, tau = i X/(2 pi), strip length X.  D3 edge Re u = 0, D(-1) edge Re u = 1/2.
Charges (H1..H5; phi; sigma[c=+1]; chi[xi=+1]), cocycles and vertices as on the disc (check_review_theta_dress.py).
One sum over characteristics (a,b) for H3..H5 and phi; H1,H2 (the DN planes) have a shifted by 1/2.  xi,eta,phi: Verlinde-Verlinde formula.
The four spin-structure signs SG are NOT assumed: check_cylinder.py derives them from periodicity of the theta and lambda currents."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(_v, '1')
import itertools, numpy as np
np.seterr(all='ignore')
AL = 2.0
G8 = np.array([1, 1, 1, 1, 1, -1, 1, 1.])
dot = lambda a, b: float(np.sum(G8*a*b))


def cocycle():
    gen = []; F = []
    for i in range(5):
        e = np.zeros(8); e[i] = 1; e[5] = -1; gen.append(e); F.append(0)
    e = np.zeros(8); e[0] = 1; e[5] = 1; gen.append(e); F.append(0)
    for j in (6, 7):
        e = np.zeros(8); e[j] = 1; gen.append(e); F.append(1)
    for s in itertools.product((.5, -.5), repeat=5):
        if np.prod(np.sign(s)) > 0: gen.append(np.array(list(s)+[-.5, 0, 0])); F.append(1)
    Q = np.array(gen); F = np.array(F); D = (Q*G8)@Q.T
    low = [(i, j) for i in range(6) for j in range(i)]
    for sg in itertools.product((-1, 1), repeat=15):
        M = np.zeros((8, 8))
        for (i, j), s in zip(low, sg): M[i, j] = s
        for r in (6, 7): M[r, :5] = 1; M[r, 5] = -1
        M[7, 6] = 1
        A = Q@M@Q.T
        if np.allclose(np.exp(1j*np.pi*(A-A.T+D-np.outer(F, F))), 1): return M


M = cocycle(); assert M is not None
eps = lambda q, p: np.exp(1j*np.pi*(q@M@p))
PX = -.5j*np.sqrt(2/AL); GX = -.25
ET = np.array([0, 0, 0, 0, 0, 2., -1, -1]); GE = GX*eps(np.array([0, 0, 0, 0, 0, 2., 0, -1]), np.array([0, 0, 0, 0, 0, 0, -1., 0]))   # -1/4 eta e^2phi b, eta left of b


def E8(**k):
    e = np.zeros(8)
    for a, b in k.items(): e[dict(phi=5, c=6, x=7)[a]] = b
    return e


def psi(i, s, phi=0, c=0):
    e = np.zeros(8); e[i] = s; e[5] = phi; e[6] = c; return e


def V(*a):
    v = np.zeros((5, 2), complex)
    for i, s, x in a: v[i, 0 if s > 0 else 1] += x
    return v


vd = lambda a, b: np.sum(a[:, 0]*b[:, 1]+a[:, 1]*b[:, 0])
U = lambda i, s: V((i, -s, 1.))
PS = [(i, s) for i in range(5) for s in (1, -1)]
S6 = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]


# ---- terms: (coefficient, charge vector, [dX polarisations], tag);  tag 'C' = c d(xi), 'E' = -1/4[e^2phi d(eta) b + d(e^2phi eta b)]
def ph1(pol, c=0): return [(pol[i, 0 if s > 0 else 1], psi(i, s, -1, c), [], '') for i, s in PS if abs(pol[i, 0 if s > 0 else 1]) > 1e-13]
def spin(a, b, A, sg): return [(1., np.array([.5*a, .5*b]+[.5*sg*x for x in S6[A]]+[-.5, 0, 0]), [], '')]
theta = lambda A, al: spin(al, al, A, 1)            # undotted, broken by D(-1) only
lam = lambda A, al: spin(al, -al, A, -1)            # dotted, broken by both
XM = [(PX, psi(i, s, 1), [U(i, s)], '') for i, s in PS]
XGH = [(1., E8(c=1, x=1), [], 'C'), (GE, ET, [], 'E')]   # ordering eta b as in (A.28)
XF = XM+XGH                                         # the complete changer, SWY (A.28)
XI = [(1., E8(x=1), [], 'x')]                       # bare xi, for the primitives
DXI = [(1., E8(x=1), [], 'dx')]
B = [(1., E8(c=-1), [], 'b')]                       # b for the strip length, averaged round the spatial circle at Im u = op position
ONE = [(1., np.zeros(8), [], '')]


def raiseR(terms):
    """changer on a picture -1/2 current: e^phi G and the eta term (total derivatives dropped)"""
    out = []
    for c, q, ins, _ in terms:
        for i, s in PS:
            p = psi(i, s, 1)
            if abs(dot(p, q)) < 1e-9: out.append((c*PX*eps(p, q), p+q, ins+[U(i, s)], ''))
        out.append((c*GE*eps(ET, q), q+ET, [], ''))
    return out


def ph0(pol, k, c=0):
    q = psi(0, -1, -1, c); p = psi(0, 1, 1); out = [(PX*eps(p, q), E8(c=c), [pol], '')]
    for (i, s), (j, t) in itertools.product(PS, PS):
        x = k[i, 0 if s > 0 else 1]*pol[j, 0 if t > 0 else 1]
        if abs(x) < 1e-13 or (i, s) == (j, t): continue
        p, q = psi(i, s, 1), psi(j, t, -1, c); out.append((PX*(-1j*AL)*x*eps(p, q), p+q, [], ''))
    if c:
        for cc, q, *_ in ph1(pol, 1): out.append((cc*GE*eps(ET, q), q+ET, [], ''))
    return out


# ---- theta functions
def th(a, b, z, tau):
    """sum_n exp(i pi tau (n+a)^2 + 2 pi i (n+a)(z+b)); modular transform when Im tau is small"""
    z = np.asarray(z, complex); t = tau.imag
    if t < .5: return np.exp(-1j*np.pi*z*z/tau-2j*np.pi*a*b)/np.sqrt(-1j*tau)*_th(b, -a, z/tau, -1/tau)
    return _th(a, b, z, tau)


def _th(a, b, z, tau):
    t = tau.imag; y = z.imag; N = int(np.ceil(np.sqrt(38/(np.pi*t))))+1
    c = np.round(-y/t-a); r = 0
    for n in range(-N, N+1):
        m = n+c+a; r = r+np.exp(1j*np.pi*tau*m*m+2j*np.pi*m*(z+b))
    return r


CH = [(0., 0.), (0., .5), (.5, 0.), (.5, .5)]
SG = [1., 1., -1., 1.]                              # derived in check_cylinder.sign_test from periodicity


class Cyl:
    def __init__(s, X, h, mom=(), sg=None, chi=None):
        s.X = X; s.tau = 1j*X/(2*np.pi); t = s.tau; s.h = h; s.sg = SG if sg is None else sg
        q = np.exp(-X)
        if t.imag < .5:
            qq = np.exp(-4*np.pi**2/X); s.eta = np.exp(-np.pi**2/(6*X))*np.prod([1-qq**n for n in range(1, 40)])/np.sqrt(t.imag)
        else: s.eta = np.exp(-X/24)*np.prod([1-q**n for n in range(1, 80)])
        s.d1 = -2*np.pi*s.eta**3                     # theta[1/2,1/2]'(0)
        s.t4 = complex(th(0, .5, 0., t)); s.t2 = complex(th(.5, 0, 0., t)); s.t3 = complex(th(0, 0, 0., t))
        n = np.arange(-60, 61); e = 1e-2; r = np.exp(2j*np.pi*np.arange(8)/8)*e
        s.c6 = -complex(np.mean(np.log(th(0, .5, r, t)/s.t4)/r**2)*2)     # -(ln theta4)''(0)
        s.Z = np.exp(-X*h)*s.eta**-6*(s.eta/s.t4)**2*s.eta**-5*s.eta/s.eta
        s.mom = list(mom); s.chi = chi
        s.ce = {}; s.ct = {}
    def E(s, u): return th(.5, .5, u, s.tau)/s.d1
    def S(s, u): return s.d1*th(0, .5, u, s.tau)/(s.t4*th(.5, .5, u, s.tau))
    def Zt(s, u, e=1e-3):                            # theta1'/theta1, six-point log derivative
        f = lambda x: th(.5, .5, x, s.tau); r = e*np.exp(2j*np.pi*(np.arange(6)+.5)/6); return sum(f(u+x)/x for x in r)/6/f(u)
    def Dn(s, u): return s.d1**2*th(.5, 0, u, s.tau)*th(0, 0, u, s.tau)/(s.t2*s.t3*th(.5, .5, u, s.tau)**2)
    def Dd(s, u): return s.S(u)**2+s.c6
    def eG(s, u): return -th(.5, .5, u/2, s.tau/2)/th(.5, 0, u/2, s.tau/2)
    def one(s, v, u):
        r = 0
        if s.chi is not None:
            c6 = np.sum(v[2:, 0]*s.chi[:, 1]+v[2:, 1]*s.chi[:, 0])
            if abs(c6) > 1e-14: r = r-1j*np.sqrt(AL)*c6*2j*np.pi
        for k, x in s.mom:
            kk = vd(v, k)
            if abs(kk) > 1e-14: r = r-1j*AL*kk*s.cf('S', u, x)
        return r
    def two(s, v, u, w, x):
        a = v[:2, 0]@w[:2, 1]+v[:2, 1]@w[:2, 0]; b = v[2:, 0]@w[2:, 1]+v[2:, 1]@w[2:, 0]; r = 0
        if abs(a) > 1e-14: r = r-(AL/2)*a*s.cf('Dn', u, x)
        if abs(b) > 1e-14: r = r-(AL/2)*b*s.cf('Dd', u, x)
        return r
    def cf(s, f, u, x):
        k = (f, id(u), id(x))
        if k not in s.ce: s.ce[k] = (getattr(s, f)(u-x), u, x)
        return s.ce[k][0]
    def wick(s, ins):
        if not ins: return 1.
        (v, z), rest = ins[0], ins[1:]; r = 0; o = s.one(v, z)
        if not (np.isscalar(o) and o == 0): r = o*s.wick(rest)
        for m in range(len(rest)):
            t = s.two(v, z, *rest[m])
            if not (np.isscalar(t) and t == 0): r = r+t*s.wick(rest[:m]+rest[m+1:])
        return r


def channels(lists, target):
    reach = [{tuple(np.zeros(8))}]
    for L in reversed(lists):
        reach.append({tuple(np.round(np.array(r)+t[1], 3)+0.) for r in reach[-1] for t in L})
    reach = reach[::-1]
    def rec(i, acc, pick):
        if i == len(lists): yield pick; return
        for t in lists[i]:
            n = acc+t[1]
            if tuple(np.round(target-n, 3)+0.) in reach[i+1]: yield from rec(i+1, n, pick+[t])
    yield from rec(0, np.zeros(8), [])


TGT = np.zeros(8); TGT[7] = 1


def corr(cy, ops, x0, weight=None, per=False, stats=None, geo=None):
    """ops = [(terms, position array)], ordered; positions broadcast.  xi(x0) is put leftmost.  b insertion must be one of the ops.
    Returns sum over spin structures (times weight, summed) or the four structures separately."""
    L = [XI]+[o[0] for o in ops]; P = [np.asarray(x0, complex)]+[np.asarray(o[1], complex) for o in ops]; n = len(L)
    t = cy.tau; tot = [0, 0, 0, 0]; cW = {}
    cT, cE, cF = geo if geo is not None else ({}, {}, {})   # geo: caches shared between runs at the same positions and strip length
    def Hth(i, qs, sh):
        k = (i >= 2, tuple(qs))
        if k not in cT:
            z = sum(q*p for q, p in zip(qs, P) if q); z = np.asarray(z, complex)
            cT[k] = [th((a+(.5 if i < 2 else 0)) % 1, b, z, t) for a, b in CH]
        return cT[k]
    def Epow(k, l, r, pk=None, pl=None, tag=None):
        key = (k, l, tag)
        if key not in cE: cE[key] = cy.E((P[k] if pk is None else pk)-(P[l] if pl is None else pl))
        return cE[key]**r
    count = 0
    for ch in channels(L, TGT):
        count += 1
        f = 1.; acc = ch[-1][1].copy()
        for c in ch: f = f*c[0]
        for c in ch[-2::-1]: f = f*eps(c[1], acc); acc = acc+c[1]
        Q = np.array([c[1] for c in ch])
        H = [1., 1., 1., 1.]
        for i in range(5):
            h = Hth(i, tuple(np.round(Q[:, i], 3)+0.), 0); H = [a*b for a, b in zip(H, h)]
        A = f
        # E factors without xi-eta and without the phi/bc factors of split operators
        split = [m for m in range(n) if ch[m][3] in ('C', 'E', 'dx')]
        for k in range(n):
            for l in range(k+1, n):
                r = np.sum(Q[k, :5]*Q[l, :5])
                if not (k in split or l in split): r += -Q[k, 5]*Q[l, 5]+Q[k, 7]*Q[l, 7]
                r = round(r, 6)
                if abs(r) > 1e-9:
                    assert abs(r-round(r)) < 1e-9, (k, l, r)
                    A = A*Epow(k, l, int(round(r)))
        key = tuple(map(tuple, np.round(Q[:, 5:], 3)))+tuple(c[3] for c in ch)
        if key not in cF: cF[key] = ghost(cy, Q, P, [c[3] for c in ch], split)
        FG = cF[key]
        ins = [(v, P[m]) for m in range(n) for v in ch[m][2]]
        wk = tuple((id(z), v.tobytes()) for v, z in ins)
        if wk not in cW: cW[wk] = cy.wick(ins)
        A = A*cW[wk]
        for j in range(4): tot[j] = tot[j]+A*H[j]*FG[j]
    if stats is not None: stats['channels'] = count
    for (ka, za), (kb, zb) in itertools.combinations(cy.mom, 2):
        kk = vd(ka, kb)
        if abs(kk) > 1e-14: g = np.exp(AL*kk*np.log(np.abs(cy.eG(za-zb))**2)); tot = [x*g for x in tot]   # both photons on the D3 edge
    tot = [x*cy.Z for x in tot]
    if per: return tot
    r = sum(a*b for a, b in zip(cy.sg, tot))
    return r if weight is None else np.sum(r*weight)


def ghost(cy, Q, P, tags, split, N=6, rho=.01):
    """phi, bc, xi-eta factor for the four characteristics.  Split operators: 'C' = c(p) d_xi(p), 'E' = (2 d_eta + d_rest), 'dx' = d_xi.
    If there is no split operator the E factors are already in corr(); otherwise those involving split operators are done here."""
    n = len(P); t = cy.tau
    def F(px, pe):
        # px[m]: position of the xi/eta of op m, pe[m]: position of its phi, b, c
        xs = [(m, 1) for m in range(n) if Q[m, 7] > 0]; ys = [m for m in range(n) if Q[m, 7] < 0]
        for m in range(n): assert abs(Q[m, 7]) <= 1
        W = sum(px[m] for m, _ in xs)-sum((px[m] for m in ys), 0)+sum((Q[m, 5]*pe[m] for m in range(n) if Q[m, 5]), 0)
        out = []
        for a, b in CH:
            r = 1.
            for m in ys: r = r*th(a, b, W-px[m], t)
            for m, _ in xs: r = r/th(a, b, W-px[m], t)
            out.append(r)
        r = bc(pe)
        if split:
            for k in range(n):
                for l in range(k+1, n):
                    if not (k in split or l in split): continue
                    e1 = int(round(Q[k, 7]*Q[l, 7])); e2 = -Q[k, 5]*Q[l, 5]; assert abs(e2-round(e2)) < 1e-9; e2 = int(round(e2))
                    if e1: r = r*cy.E(px[k]-px[l])**e1
                    if e2: r = r*cy.E(pe[k]-pe[l])**e2
        return [x*r for x in out]
    gh = [m for m in range(n) if Q[m, 6]]
    def bc(pe):
        bm = [m for m in gh if tags[m] == 'b']
        if not gh: return 0.
        def g(zb, drop=None):
            z = {m: (pe[m] if m not in bm else zb) for m in gh}
            f = th(.5, .5, sum(Q[m, 6]*z[m] for m in gh), t)
            for i, k in enumerate(gh):
                for l in gh[i+1:]:
                    if drop is not None and {k, l} == {bm[0], drop}: f = f*(1 if k == bm[0] else -1); continue
                    f = f*cy.E(z[k]-z[l])**int(round(Q[k, 6]*Q[l, 6]))
            return f
        if not bm: return g(None)
        # average of b round the spatial circle: single-valued on the torus with simple poles at the c's
        zb = P[bm[0]]; r = g(zb)
        for l in gh:
            if Q[l, 6] > 0:
                w = zb-pe[l]; r = r+g(pe[l], l)*(-1j*np.pi*np.sign(np.imag(w))-cy.Zt(w))
        return r
    if not split: return F(P, P)
    ang = rho*np.exp(2j*np.pi*(np.arange(N)+.5)/N); res = [0, 0, 0, 0]
    for es in itertools.product(ang, repeat=len(split)):
        px = list(P); pe = list(P); w = 1.
        for e, m in zip(es, split):
            w = w/(e*N)
            if tags[m] in ('C', 'dx'): px[m] = P[m]+e
            else: px[m] = P[m]+2*e; pe[m] = P[m]+e
        res = [a+w*b for a, b in zip(res, F(px, pe))]
    return res


# ---- photons and two-photon kinematics: k1.k2 = S/alpha', transverse null triplets (as on the disc)
KB = .9
B1, T1, B2, T2 = V((1, 1, 1.)), V((1, -1, 1.)), V((1, -1, 1.)), V((1, 1, 1.))
k2 = V((0, 1, KB))
k1of = lambda S: V((0, -1, S/(AL*KB)))
chi_of = lambda h: np.array([[h/2, 1.], [0, 0], [0, 0]])


def circ(c, r, n, ph=.5):                           # small circle, weight du/(2 pi i)
    a = np.exp(2j*np.pi*(np.arange(n)+ph)/n); return c+r*a, r*a/n
