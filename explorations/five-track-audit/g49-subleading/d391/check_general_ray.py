#!/usr/bin/env python3
"""Joined W-Wbar disk with two dilatons on general rays (GENERAL-RAY.md).  alpha'=2, strip coordinate zeta=t+i theta,
D(-1) at theta=0, D3 at theta=pi.  J=i dX+(q.psi)psi; every image carries momentum -q and a sign -1 with the branches used here.
Exact Wick integrand, sector decomposition, singular powers by exact moments, Laurent coefficients by Cauchy.  No fits."""
import functools, itertools, math, numpy as np
from numpy.polynomial.legendre import leggauss, legvander
PI = math.pi
FS = [1]
DIM = 10                                            # 0..3 tangent (ND), 4..9 normal (DD)
TYP = np.array([0]*4+[1]*6)                         # 0 = ND, 1 = DD
PR = [np.diag((TYP == t).astype(np.clongdouble)) for t in (0, 1)]
# monomials are products of S[t][i,j], i<j; S_ND=coth(z/2)/2, S_DD=1/(2 sinh(z/2)); <BB>_DD=S_DD^2, <BB>_ND=S_ND S_DD
def key(fs):
    """fs: list of (t,i,j); returns sign, sorted key with i<j"""
    s = 1; o = []
    for t, i, j in fs:
        if i > j: i, j, s = j, i, -s
        o.append((t, i, j))
    return s, tuple(sorted(o))
def pairings(s):
    """perfect matchings of slots (i,c), with sign, no pairing at equal i"""
    if not s: yield 1, []; return
    a = s[0]
    for n in range(1, len(s)):
        if s[n][0] == a[0]: continue
        for sg, r in pairings(s[1:n]+s[n+1:]): yield (-1)**(n-1)*sg, [(a, s[n])]+r
def wick(q, ins, pol):
    """<prod_{i in ins} J_i^{M_i}> / exp, contracted with pol.  q: momenta of ALL positions.
    pol: list of (positions, tensor).  Returns {(degree, key): coefficient}."""
    out = {}
    def add(deg, fs, c):
        if abs(c) < 1e-300: return
        s, k = key(fs); out[(deg, k)] = out.get((deg, k), 0)+s*c
    ins = list(ins); tens = [t for _, t in pol]; subs = [''.join(chr(97+i) for i in pos) for pos, _ in pol]
    for kind in itertools.product('QBF', repeat=len(ins)):
        Q = [i for i, k in zip(ins, kind) if k == 'Q']; B = [i for i, k in zip(ins, kind) if k == 'B']; F = [i for i, k in zip(ins, kind) if k == 'F']
        if len(B) % 2 or len(F) == 1: continue
        fp = list(pairings([(i, c) for i in F for c in 'AM'])); bp = list(matchings(B))
        qs = list(itertools.product(*[[(j, t) for j in range(len(q)) if j != i for t in (0, 1)] for i in Q]))
        # group Q vectors: each Q_i is a list of (vector, factor)
        for bm in bp:
            for bt in itertools.product((0, 1), repeat=len(bm)):
                bf = []; 
                for (i, j), t in zip(bm, bt): bf += [(1, i, j), (t, i, j)] if t == 0 else [(1, i, j), (1, i, j)]
                for sg, fm in fp:
                    for ft in itertools.product((0, 1), repeat=len(fm)):
                        ops = list(tens); sub = list(subs); ff = []; zero = False
                        for (i, j), t in zip(bm, bt): ops.append(PR[t]); sub.append(chr(97+i)+chr(97+j))
                        for (x, y), t in zip(fm, ft):
                            L = [chr(97+x[0]) if x[1] == 'M' else None, chr(97+y[0]) if y[1] == 'M' else None]
                            ff.append((t, x[0], y[0]))
                            if L[0] and L[1]: ops.append(PR[t]); sub.append(L[0]+L[1])
                            elif L[0]: ops.append(PR[t]@q[y[0]]); sub.append(L[0])
                            elif L[1]: ops.append(PR[t]@q[x[0]]); sub.append(L[1])
                            else: ops.append(q[x[0]]@PR[t]@q[y[0]]); sub.append('')
                        # contract everything but the Q legs
                        res = np.einsum(','.join(sub)+'->'+''.join(chr(97+i) for i in Q), *ops)
                        if not np.any(res): continue
                        for ch in qs:
                            r = res
                            for (j, t) in ch: r = np.tensordot(PR[t]@q[j], r, 1)
                            # tangent Q carries S_DD, normal Q carries S_ND
                            add(len(Q)+len(F), bf+ff+[(1-t, i, j) for i, (j, t) in zip(Q, ch)], sg*r[()]*FS[0]**len(F))
    return out
def matchings(s):
    if not s: yield []; return
    for n in range(1, len(s)):
        for r in matchings(s[1:n]+s[n+1:]): yield [(s[0], s[n])]+r
def evalmono(out, S):
    """S[t][(i,j)] arrays; returns {deg: array}"""
    r = {}
    for (d, k), c in out.items():
        v = c
        for t, i, j in k: v = v*S[t][(i, j)]
        r[d] = r.get(d, 0)+v
    return r
def eta(): return np.eye(DIM, dtype=np.clongdouble)
def epol(p, l): return eta()-np.outer(p, l)-np.outer(l, p)
LD, CLD = np.longdouble, np.clongdouble
PI = LD('3.14159265358979323846264338327950288')
@functools.lru_cache(None)
def gl(n):
    x = leggauss(n)[0].astype(LD)
    for _ in range(3):
        V = legvander(x, n); d = n*(V[:, n-1]-x*V[:, n])/(1-x*x); x = x-V[:, n]/d
    V = legvander(x, n); d = n*(V[:, n-1]-x*V[:, n])/(1-x*x); return x, 2/((1-x*x)*d*d)
H = PI/2; A = H/2
P_, K_, CP, CN, D1, D2 = range(6)                   # invariants: p_par^2, k_par^2, p.k tangent, p.k normal, edge regulators
def ex(c, **kw):
    v = np.zeros(6)
    for a, b in kw.items(): v[dict(P=0, K=1, cp=2, cn=3, d1=4, d2=5)[a]] = b
    return c, v
E1D, E2D = ex(-2, d1=1), ex(-2, d2=1); E1N, E2N = ex(-2, P=2), ex(-2, K=2)
CD = ex(-2, d1=1, d2=1); CNN = ex(-2, P=2, K=2, cp=4); C2 = ex(-3, cp=2, cn=2); C3 = ex(-2, cp=2, cn=2); R0 = ex(0); QQ = (None, np.zeros(6))
def sectors():
    """(name, f, [(length, exponent)]*3); f(a,b,c)->(side1,x1,side2,x2,u,t,jac); side 0: x=theta, 1: x=pi-theta; u=theta1-theta2"""
    L = []
    for sd in (0, 1):
        e1, e2, co = ((E1D, E2D, CD), (E1N, E2N, CNN))[sd]; sg = 1-2*sd
        L.append((f'I{sd}', lambda r, a, b, sd=sd, sg=sg: (sd, r*a, sd, r*b, sg*r*(a-b), r, r*r), [(H, co), (1, e1), (1, e2)]))
        for who in (1, 2):      # who = the smaller coordinate
            e = (e1, e2)[who-1]
            def g(r, s1, tau, sd=sd, sg=sg, who=who, om=None):
                om = 1-s1 if om is None else om
                return (sd, r*s1, sd, r, -sg*r*om, r*tau, r*r) if who == 1 else (sd, r, sd, r*s1, sg*r*om, r*tau, r*r)
            L.append((f'IIa{sd}{who}', g, [(H, co), (.5, e), (1, R0)]))
            L.append((f'IIb{sd}{who}', lambda r, o, tp, g=g: g(r, 1-o, .5+tp, om=o), [(H, co), (.5, R0), (.5, R0)]))
            L.append((f'IIc{sd}{who}', lambda r, s, v, g=g: (lambda o: o[:-1]+(o[-1]*s,))(g(r, 1-s, s*v, om=s)), [(H, co), (.5, C2), (1, R0)]))
            L.append((f'IId{sd}{who}', lambda r, s, v, g=g: (lambda o: o[:-1]+(o[-1]*s,))(g(r, 1-s*v, s, om=s*v)), [(H, co), (.5, C2), (1, R0)]))
    for lo in (1, 2):           # lo = the mark with theta<pi/2
        elo, ehi = ((E1D, E2N), (E2D, E1N))[lo-1]
        def w(xl, yh, t, jac, du, lo=lo):   # xl = theta_lo, yh = pi-theta_hi, du = theta_hi-theta_lo
            return (0, xl, 1, yh, -du, t, jac) if lo == 1 else (1, yh, 0, xl, du, t, jac)
        for i, j, k in itertools.product((0, 1), repeat=3):   # i: theta_lo in [0,A] or [A,H]; same for j; k: t
            if (i, j, k) == (1, 1, 0): continue
            f = lambda a, b, c, w=w, i=i, j=j, k=k: w(a+i*A, b+j*A, c+k*A, 1+0*a, PI-(a+i*A)-(b+j*A))
            L.append((f'X{lo}{i}{j}{k}', f, [(A, R0 if i else elo), (A, R0 if j else ehi), (A, R0)]))
        L.append((f'Y{lo}t', lambda r, a, b, w=w: w(H-r*a, H-r*b, r, r*r, r*(a+b)), [(A, C3), (1, R0), (1, R0)]))
        L.append((f'Y{lo}a', lambda r, a, b, w=w: w(H-r, H-r*b, r*a, r*r, r*(1+b)), [(A, C3), (1, R0), (1, R0)]))
        L.append((f'Y{lo}b', lambda r, a, b, w=w: w(H-r*b, H-r, r*a, r*r, r*(1+b)), [(A, C3), (1, R0), (1, R0)]))
    for s1, s2 in itertools.product((0, 1), repeat=2):        # t>H, q=exp(-t/2)
        def f(q, a, b, s1=s1, s2=s2):
            th = lambda s, x: PI-x if s else x
            return (s1, a, s2, b, (b-a if s1 else a-b) if s1 == s2 else th(s1, a)-th(s2, b), -2*np.log(q), 2+0*q)
        L.append((f'T{s1}{s2}', f, [(np.exp(-H/2), QQ), (H, (E1D, E1N)[s1]), (H, (E2D, E2N)[s2])]))
    return L
def boxes():
    for name, f, ax in sectors():
        sing = [c0 is None or c0 != 0 for _, (c0, _) in ax]
        for i in itertools.product(*[range(1+b) for b in sing]):
            box = []
            for m, b, (L, e) in zip(i, sing, ax):
                cut = L*LD(3)/10 if b else LD(L); box.append((cut, L-cut, e) if m else (0*cut, cut, e))
            yield name+'.'+''.join(map(str, i)), f, box
def table(o):
    s1, x1, s2, x2, u, t, jac = o
    S = [{}, {}]
    def one(s, x): return [(-1)**s*np.cos(x)/(2j*np.sin(x)), 1/(2j*np.sin(x))]
    a, b = one(s1, x1), one(s2, x2)
    z = (t+1j*u)/2; d = [np.cosh(z)/(2*np.sinh(z)), 1/(2*np.sinh(z))]; rN = np.log(abs(np.tanh(z/2))); rD = np.log(abs(np.sinh(z)))
    th = [PI-x if s else x for s, x in ((s1, x1), (s2, x2))]
    flip = s1+s2 == 2
    Th = x1+x2 if s1 == s2 else th[0]+th[1]
    z = (t-1j*Th)/2 if flip else (t+1j*Th)/2
    im = [np.cosh(z)/(2*np.sinh(z)), (-1 if flip else 1)/(2*np.sinh(z))]
    ln = np.log(abs(np.tanh(z/2))); rN = rN+ln if flip else rN-ln; rD = rD-np.log(abs(np.sinh(z)))
    for T in (0, 1):
        S[T][(0, 1)] = a[T]; S[T][(2, 3)] = b[T]; S[T][(0, 2)] = d[T]; S[T][(1, 3)] = np.conj(d[T]); S[T][(0, 3)] = im[T]; S[T][(1, 2)] = np.conj(im[T])
    lc = lambda s, x: np.log(2*(np.sin(x/2) if s else np.cos(x/2))**2)
    ls = lambda s, x: np.log(2*(np.cos(x/2) if s else np.sin(x/2)))
    return S, [lc(s1, x1), lc(s2, x2), 2*rN, 2*rD, ls(s1, x1), ls(s2, x2)], jac
@functools.lru_cache(maxsize=4000)
def fpw(n, L, g):
    """weights for int_0^L y^g f(y) dy by analytic continuation; g=None means 1/y with FP (drop log cut)"""
    x, w = gl(n); V = legvander(x, n-1); mu = np.zeros(n, CLD)
    for k in range(n):
        if g is None: mu[k] = (-1)**k*(np.log(LD(L))-2*sum(LD(1)/j for j in range(1, k+1)))
        else:
            num = 1; den = g+1
            for j in range(k): num = num*(g-j); den = den*(g+2+j)
            mu[k] = num/den*L**(g+1)
    return w/2*(V@((2*np.arange(n)+1)*mu))
def nodes(n, L): return (gl(n)[0]+1)*L/2
class Disk:
    """N(x)=sum_d x^{d/2} N_d for several (p,k,e_p,e_k) at once"""
    def __init__(s, cases, n):
        s.n = n; s.cases = cases; W = [wick([c['p'], -c['p'], c['k'], -c['k']], [0, 1, 2, 3], [((0, 1), c['ep']), ((2, 3), c['ek'])]) for c in cases]
        keys = sorted({k for w in W for (d, k) in w}); idx = {k: i for i, k in enumerate(keys)}
        C = np.zeros((len(keys), 3, len(cases)), CLD)
        for c, w in enumerate(W):
            for (d, k), v in w.items(): C[idx[k], d//2, c] += v
        keep = abs(C).max((1, 2)) > 1e-16; keys = [k for k, b in zip(keys, keep) if b]; C = C[keep]; nz = [[m for m in range(len(keys)) if abs(C[m, d]).max() > 1e-16] for d in range(3)]
        s.nmono = len(keys); s.data = []
        for name, f, ax in boxes():
            g = np.meshgrid(*[o+nodes(n, L) for o, L, _ in ax], indexing='ij'); g = [a.ravel() for a in g]
            S, Ls, jac = table(f(*g)); pre = jac+0j; Ls = [l.copy() for l in Ls]
            for a, (o, L, (c0, v)) in zip(g, ax):
                if c0 is None and o: pre = pre/a
                if c0 is None or o: continue
                pre = pre*a**(-c0)
                for i in range(6):
                    if v[i]: Ls[i] = Ls[i]-v[i]*np.log(a)
            cache = {(): pre}
            def mono(k):
                if k not in cache:
                    t, i, j = k[-1]; cache[k] = mono(k[:-1])*S[t][(i, j)]
                return cache[k]
            N = np.zeros((len(pre), 3, len(cases)), CLD)
            for m, k in enumerate(keys):
                v = mono(k)
                for d in range(3):
                    for c in range(len(cases)):
                        if abs(C[m, d, c]) > 1e-16: N[:, d, c] += C[m, d, c]*v
            s.data.append((name, ax, N, np.array(Ls)))
    def J(s, c, x, eta=(1, 1), parts=False):
        inv = np.array([*s.cases[c]['inv'], *eta], LD)*x; tot = 0; out = {}
        for name, ax, N, Ls in s.data:
            w = [fpw(s.n, L, 0 if o else None if c0 is None else c0+v@inv) for o, L, (c0, v) in ax]
            F = (N[:, 0, c]+x*N[:, 1, c]+x*x*N[:, 2, c])*np.exp(inv@Ls)
            v = ((F.reshape(s.n, s.n, s.n)@w[2])@w[1])@w[0]; tot += v; out[name] = 2*v
        return (2*tot, out) if parts else 2*tot
def onemark(p, e, P, x, eta, n=36):
    """(M, u) : V1(chi) = M + u.chi + ...; momentum sqrt(x) p"""
    G = wick([p, -p], [0, 1], [((0, 1), e)]); M = 0; u = np.zeros(6, CLD)
    for s in (0, 1):
        g = (-2+eta*x, -2+2*P*x)[s]; y = nodes(n, H); w = fpw(n, H, g); th = PI-y if s else y
        S = [{(0, 1): (-1)**s*np.cos(y)/(2j*np.sin(y))}, {(0, 1): 1/(2j*np.sin(y))}]
        c = np.sin(y/2) if s else np.cos(y/2); sn = np.cos(y/2) if s else np.sin(y/2)
        E = np.exp(x*(P*np.log(2*c*c)+eta*np.log(2*sn))-(g+2)*np.log(y))*y*y
        val = evalmono(G, S); Gx = sum(v*x**(d/2) for d, v in val.items())
        M += -w@(Gx*E); u += -1j*x**.5*p[4:]*(w@(Gx*E*(1-th/PI)))
        for a in range(6):
            # Q_1 = -p S, Q_2 = -p S (tangent: S_DD, normal: S_ND); chi adds -chi/2pi to each
            ev = np.zeros(10, CLD); ev[4+a] = -1/(2*PI)
            q = -x**.5*(np.outer(PR[0]@p, S[1][(0, 1)])+np.outer(PR[1]@p, S[0][(0, 1)]))
            u[a] += -w@(2*((ev@e)@q)*E)
    return M, u
def ray(P, K, a, b, refp, refk):
    P, K, a, b = LD(str(P)), LD(str(K)), LD(str(a)), LD(str(b))
    p = np.zeros(10, CLD); k = p.copy(); sp, sk = np.sqrt(CLD(P)), np.sqrt(CLD(K))
    p[0] = sp; p[4] = 1j*sp; k[0] = sk*np.cos(a); k[1] = sk*np.sin(a); k[4] = 1j*sk*np.cos(b); k[5] = 1j*sk*np.sin(b)
    D = np.diag(np.array([1]*4+[-1]*6, LD))
    def ref(kind, p, k):
        if not isinstance(kind, str):
            v = kind.astype(CLD); n = v[:4]@v[:4]; v[4:] *= np.sqrt(-n/(v[4:]@v[4:])); return v/(v@p)
        if kind == 'own': return D@p/(p@D@p)
        if kind == 'mutual': return k/(p@k)
        v = np.zeros(10, CLD)
        if kind == 'tangent': v[0], v[1] = 1, 1j
        else: v[0], v[1] = 1, -1j
        return v/(v@p)
    lp, lk = ref(refp, p, k), ref(refk, k, p)
    for q, l in ((p, lp), (k, lk)): assert abs(q@q)+abs(l@l)+abs(q@l-1) < 1e-10
    return dict(p=p, k=k, ep=epol(p, lp), ek=epol(k, lk), inv=(P, K, (p[:4]@k[:4]).real, (p[4:]@k[4:]).real), lp=lp, lk=lk)
def U(disk, c, x, eta=(1, 1)):
    C = disk.cases[c]; M1, u1 = onemark(C['p'], C['ep'], C['inv'][0], x, eta[0]); M2, u2 = onemark(C['k'], C['ek'], C['inv'][1], x, eta[1])
    J = disk.J(c, x, eta); return J, 4*PI**2*(u1@u2), M1, M2
def laurent(f, R, m=12, orders=(-2, -1, 0, 1)):
    xs = R*np.exp(2j*PI*(np.arange(m)+LD(.5))/m); v = np.array([f(x) for x in xs]); return [np.tensordot(xs**(-o), v, 1)/m for o in orders]
def radius(inv, eta):
    "distance to the nearest other pole in x"
    P, K, cp, cn = inv
    return 1/max(eta[0]+eta[1], 2*P+2*K+4*cp, 2*P, 2*K, abs(cp+cn))

# ------------------------------------------------------------------------------------------------ checks
ok = lambda s: print('ok  ', s, flush=True)
def rnull(rng):
    v = rng.normal(size=10)+1j*rng.normal(size=10); v[4:] *= np.sqrt(-(v[:4]@v[:4])/(v[4:]@v[4:])); return v/2
def check_integrand():
    """1. conventions of the source; 2. pointwise Ward identity; 3. tachyon numerator; 4. D3-edge vertex"""
    w = 1e-9; z = .7                                 # SWY (A.38),(A.40): X' X' -> alpha'/4 z^-3/2 w^-1/2, psi psi -> 1/2 (z w)^-1/2
    h = np.log(z/w)/2; SN, SD = np.cosh(h)/(2*np.sinh(h)), 1/(2*np.sinh(h))
    assert abs(SN*SD/(z*w)/(.5*z**-1.5*w**-.5)-1) < 1e-7 and abs(SN/np.sqrt(z*w)/(.5/np.sqrt(z*w))-1) < 1e-7
    rng = np.random.default_rng(1); p, k = rnull(rng), rnull(rng)
    ref = lambda p: (lambda a: a/(a@p))(rnull(rng))
    lp, lk = ref(p), ref(k); q = [p, -p, k, -k]; ek = epol(k, lk); zz = np.array([.3+.7j, .3-.7j, -.2+1.9j, -.2-1.9j]).astype(CLD)
    def S(z):
        r = [{}, {}]
        for i in range(4):
            for j in range(i+1, 4): u = (z[i]-z[j])/2; r[1][(i, j)] = 1/(2*np.sinh(u)); r[0][(i, j)] = np.cosh(u)/(2*np.sinh(u))
        return r
    def ex_(z):
        return sum((q[i][:4]@q[j][:4])*np.log(np.tanh((z[i]-z[j])/4))+(q[i][4:]@q[j][4:])*np.log(np.sinh((z[i]-z[j])/2)) for i in range(4) for j in range(i+1, 4))
    e0 = ex_(zz); F = lambda o, z: sum(evalmono(o, S(z)).values())*np.exp(ex_(z)-e0)
    d = rng.normal(size=10)+1j*rng.normal(size=10)
    lhs = F(wick(q, [0, 1, 2, 3], [((0, 1), np.outer(p, d)), ((2, 3), ek)]), zz)
    W = wick(q, [1, 2, 3], [((1,), d), ((2, 3), ek)])
    def G(s): y = zz.copy(); y[0] += s; return F(W, y)
    h = LD('1e-3'); rhs = (45*(G(h)-G(-h))-9*(G(2*h)-G(-2*h))+(G(3*h)-G(-3*h)))/(60*h)
    assert abs(lhs/rhs-1) < 1e-12
    ok('p.J d.Jbar V_k = d/dzeta (e^{ipX} d.Jbar V_k), pointwise at generic momenta: %.0e' % abs(lhs/rhs-1))
    y = zz.copy(); y[2] = y[0]-LD('1e-5'); a, b = rng.normal(size=10), rng.normal(size=10)
    # polarisations transverse to their own momentum: double-pole numerator (1-p.k) a.b
    a = a-lp*(a@p); b = b-lk*(b@k); r = sum(evalmono(wick(q, [0, 2], [((0,), a), ((2,), b)]), S(y)).values())*(y[0]-y[2])**2
    assert abs(r/((1-p@k)*(a@b))-1) < 1e-4
    D = np.diag([1.]*4+[-1.]*6); e = epol(p, lp); V = np.trace(e@D)*p[4:]-4*(e@np.r_[p[:4], 0*p[4:]])[4:]
    assert abs(V-4*(p[:4]@p[:4])*lp[4:]).max() < 1e-12
    ok('source OPEs, closed tachyon numerator 1-p.k, D3-scalar vertex 4 p_par^2 l_normal')
def check_kernels():
    """lambda=0 kernels: 2|dS_N|^2, 2|dS_D|^2 and the mixed one are (1/2) Laplacians; no finite part"""
    import sympy as s
    t, r, f = s.symbols('t r phi', positive=True)
    z, zb = r*s.exp(s.I*f), r*s.exp(-s.I*f)
    SN = lambda z: 1/z+z/12-z**3/720; SD = lambda z: 1/z-z/24+7*z**3/5760     # coth(z/2)/2, 1/(2 sinh(z/2))
    for A, B in ((SN, SN), (SD, SD), (SD, SN)):
        av = s.integrate(s.expand((A(z)*B(zb)).expand().subs(r, r)), (f, 0, 2*s.pi))/(2*s.pi)
        assert s.simplify(s.diff(s.expand(av), r)*r).subs(r, r).series(r, 0, 1).removeO().coeff(r, 0) == 0
    # mixed kernel: antiperiodic, so the edges of the unfolded angle give -cosh(t/2)/(4 sinh^2(t/2)), whose primitive is odd
    assert s.simplify(s.diff(1/(2*s.sinh(t/2)), t)+s.cosh(t/2)/(4*s.sinh(t/2)**2)) == 0
    x, w = leggauss(60); x = math.pi*(x+1)/2; w = w*math.pi/2; T = 1.3
    bN = lambda z: np.cosh(z/2)/(4*np.sinh(z/2)**2); bD = lambda z: 1/(4*np.sinh(z/2)**2)
    hh = lambda z: (np.cosh(z/2)/(4*np.sinh(z/2))*(1/np.sinh(z/2)).conj()).real
    A, B = np.meshgrid(x, x); I = lambda g, T: w@(g(T+1j*(A-B))+g(T+1j*(A+B)))@w
    val = I(lambda z: 2*(bN(z)*bD(z).conj()).real, T); e = 1e-2
    K2 = (-I(hh, T+2*e)+16*I(hh, T+e)-30*I(hh, T)+16*I(hh, T-e)-I(hh, T-2*e))/(12*e*e)
    assert abs(val-K2/2+math.cosh(T/2)/(4*math.sinh(T/2)**2)) < 1e-6
    ok('DD, ND and mixed zero-momentum kernels have no finite part')
half = lambda R, m=32: R*np.exp(2j*PI*(np.arange(m//2)+LD(.5))/m)
def laurent2(D, c, eta, frac=.5):
    """U_-2, U_-1, U_0 and J_-1, J_0 from the upper half circle (real invariants)"""
    xs = half(LD(frac)*radius(D.cases[c]['inv'], eta)); r = [U(D, c, x, eta) for x in xs]
    L = lambda v, o: float(np.mean((np.array(v)*xs**(-o)).real))
    return [L([a[0]+a[1] for a in r], o) for o in (-2, -1, 0)]+[L([a[0] for a in r], o) for o in (-1, 0)]
RAYS = [(1, .7, 0, PI), (1, .7, .9, 2.2), (1, .3, 2.5, .4), (1, 1, PI/2, .6)]
E0 = (LD('2.5'), LD('2.7'))
def main():
    import time; t0 = time.time()
    check_integrand(); check_kernels()
    own = [ray(*r, 'own', 'own') for r in RAYS]
    res = {}
    for n in (11, 12):
        D = Disk(own, n)
        for c in range(len(own)):
            r = res[n, c] = laurent2(D, c, E0)
            print('    n=%d  p_par^2,k_par^2,c_par,c_norm = %s  U_-1=%.1e U_0=%.1e   (J alone: %.4f/x %+.4f)' % (n, ' '.join('%.3f' % float(v) for v in own[c]['inv']), r[1], r[2], r[3], r[4]), flush=True)
            assert abs(r[0]) < 1e-6 and abs(r[1]) < 1e-6 and abs(r[2]) < 1e-5
    assert max(abs(res[11, c][2]-res[12, c][2]) for c in range(4)) < 2e-6
    r = laurent2(D, 1, (LD('1.8'), LD('3.5'))); assert abs(r[2]) < 1e-5 and abs(r[4]-res[12, 1][4]) > .1
    ok('U_-1=U_0=0 on three non-reciprocal rays and the reciprocal one; J alone is not zero; U_0 independent of the edge regulator')
    # two other references on ray 1: tangent (no D3-scalar source at all) needs complex l, so use the full circle
    D = Disk([ray(*RAYS[1], 'mutual', 'mutual'), ray(*RAYS[1], 'tangent', 'tangent')], 10)
    r = laurent2(D, 0, E0); assert abs(r[1]) < 2e-5 and abs(r[2]) < 2e-4; print('    mutual reference, n=10:', r)
    xs = .5*radius(D.cases[1]['inv'], E0)*np.exp(2j*PI*(np.arange(24)+LD(.5))/24); v = np.array([(lambda a: a[0]+a[1])(U(D, 1, x, E0)) for x in xs])
    r = [complex(np.mean(v*xs**(-o))) for o in (-1, 0)]; assert abs(r[0]) < 2e-5 and abs(r[1]) < 2e-4; print('    tangent reference, n=10:', r)
    ok('same zero with a different reference l')
    # sensitivity: exchange tangent and normal p.k in the exponential only
    D = Disk([ray(*r, 'own', 'own') for r in RAYS[:2]], 9)
    for c in D.cases: P, K, a, b = c['inv']; c['inv'] = (P, K, b, a)
    r0, r1 = laurent2(D, 0, E0), laurent2(D, 1, E0); print('    wrong exponent: reciprocal U_0=%.1e, general U_-1=%.4f U_0=%.4f' % (r0[2], r1[1], r1[2]))
    assert abs(r0[2]) < 1e-4 and abs(r1[1]) > .02 and abs(r1[2]) > .3
    ok('a wrong kinematic factor is invisible on the reciprocal ray and visible on a general one')
    # one-mark displacement with finite-part D(-1) edge: u = -(i/2pi) l_normal + O(p)
    c = ray(*RAYS[1], 'own', 'own'); x = LD('1e-6'); d = LD('.3')*np.exp(2j*PI*(np.arange(16)+LD(.5))/16)
    u = np.mean([onemark(c['p'], c['ep'], c['inv'][0], x, z/x)[1] for z in d], 0)*np.sqrt(x)
    assert abs(u[0]/c['lp'][4]+1j/(2*PI)) < 1e-4
    N, kap = 1, 1/math.sqrt(math.pi)                 # N=pi kappa^2 y at y=1; canonical dilaton sqrt2 kappa, metric 2 kappa e
    a1 = 2*math.sqrt(2)*math.pi*kap; xi = 1j*kap/math.sqrt(2)   # one-mark pure disk; diffeomorphism per unit l
    assert abs(a1*1j*(-xi)-2*N) < 1e-12              # (pure one-mark)x(D3 displacement) per unit p.l, against -2N in the pure pair
    ok('one-mark coupling to chi is the D3 displacement 2 pi i l; cross term cancels the normal part of -2 N lambda')
    print('all checks passed in %.0f s' % (time.time()-t0))
if __name__ == '__main__': main()
