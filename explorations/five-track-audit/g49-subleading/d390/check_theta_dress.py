"""D390 THETA-DRESS: theta-dressed photons on the D(-1)/D3 disc, by explicit free-field correlators.

Engine: bosonised psi, spin fields and phi as lattice operators with cocycles (all signs fixed by mutual locality), DN and DD
propagators for X, changers taken as exp(phi) G onto vertices.  z = zeta^2; the D(-1) edge is zeta = i u, the D3 edge zeta > 0.
Default run under a minute (eight-theta disc coarse, 1e-2).  `--full`: eight-theta disc at 1e-3, both nestings, three s: roughly an hour.
"""
import itertools
import sys
import time
import numpy as np
import sympy as sp

np.seterr(all='ignore')
AL = 2.0                                            # alpha'
t_start = time.time()

# ------------------------------------------------------------------ lattice operators: charges (H1..H5; phi)
g = np.array([1, 1, 1, 1, 1, -1.])
dot = lambda a, b: float(np.sum(g*a*b))


def find_cocycle():
    L = []
    for i, sg in itertools.product(range(5), (1, -1)):
        for ph in (1, -1):
            e = np.zeros(6); e[i] = sg; e[5] = ph; L.append((e, 0))
    for s in itertools.product((.5, -.5), repeat=5):
        if np.prod(np.sign(s)) > 0:
            L.append((np.array(list(s)+[-.5]), 1))
    Q = np.array([q for q, _ in L]); st = np.array([s for _, s in L]); D = (Q*g)@Q.T
    low = [(i, j) for i in range(6) for j in range(i)]
    for signs in itertools.product((1, -1), repeat=15):
        M = np.zeros((6, 6))
        for (i, j), s in zip(low, signs):
            M[i, j] = s
        A = Q@M@Q.T
        if np.allclose(np.exp(1j*np.pi*(A-A.T+D-np.outer(st, st))), 1):
            return M


M = find_cocycle(); assert M is not None
eps = lambda q, p: np.exp(1j*np.pi*(q@M@p))
PX = -0.5*1j*np.sqrt(2/AL)                          # changer: -1/2 exp(phi) G, SWY (A.26), (A.28)
PSI = [(i, sg) for i in range(5) for sg in (1, -1)]


def unit(i, sg, p):
    e = np.zeros(6); e[i] = sg; e[5] = p; return e


def vec(i, sg):                                     # psi.V = sum psi^{sg i} (vec(i,sg).V)
    v = np.zeros(10, complex); v[2*i] = 1/np.sqrt(2); v[2*i+1] = -sg*1j/np.sqrt(2); return v


comp = lambda V, i, sg: np.dot(vec(i, sg), V)
kd = lambda i, sg: np.conj(vec(i, sg))              # polarisation with V.psi = psi^{sg i}


def raise_R(terms, k=None):                         # changer onto a picture -1/2 vertex
    out = []
    for c, q, ins in terms:
        for i, sg in PSI:
            p = unit(i, sg, 1); d = dot(p, q)
            if abs(d) < 1e-9:
                out.append((c*PX*eps(p, q), p+q, ins+[vec(i, sg)]))
                assert k is None or abs(comp(k, i, sg)) < 1e-12       # on shell
            elif k is not None and abs(d-1) < 1e-9 and abs(comp(k, i, sg)) > 0:
                out.append((c*PX*eps(p, q)*(-1j*AL)*comp(k, i, sg), p+q, ins))
    return out


def raise_w(q, far=False):                          # changer onto w (at 0) or wbar (at infinity)
    out = []
    for i, sg in PSI:
        p = unit(i, sg, 1); d = dot(p, q)
        if (i < 2 and abs(d-.5) < 1e-9) or i >= 2:
            out.append((PX, p, [vec(i, sg)]) if far else (PX*eps(p, q), p+q, [vec(i, sg)]))
    return out


boson = lambda pol: [(comp(pol, i, sg), unit(i, sg, -1), []) for i, sg in PSI if abs(comp(pol, i, sg)) > 1e-12]


def boson0(pol, k):                                 # picture 0: pol.dX + (k.psi)(pol.psi)
    out = [(PX*eps(unit(0, 1, 1), unit(0, -1, -1)), np.zeros(6), [np.asarray(pol, complex)])]
    for (i, sg), (j, s2) in itertools.product(PSI, PSI):
        c = comp(k, i, sg)*comp(pol, j, s2)
        if abs(c) < 1e-12 or (i, sg) == (j, s2):
            continue
        assert i != j
        p, q = unit(i, sg, 1), unit(j, s2, -1)
        out.append((PX*(-1j*AL)*c*eps(p, q), p+q, []))
    return out


# ------------------------------------------------------------------ matter Wick contractions; z None = at w, 'inf' = at wbar
def one(v, z, mom, chi):
    far = isinstance(z, str); r = 0
    c6 = np.dot(v[4:], chi)
    if abs(c6) > 1e-14:                             # classical dX^a = -i sqrt(alpha') chi^a / z
        r = r-1j*np.sqrt(AL)*c6*(1 if z is None or far else 1/z**2)
    for k, zl in mom:
        kk = np.dot(v, k)
        if abs(kk) > 1e-14:
            r = r+1j*kk*(AL/zl if z is None else -AL*zl if far else -AL*zl/(z*(z**2-zl**2)))
    return r


def two(v, z, v2, z2):
    a, b = np.dot(v[:4], v2[:4]), np.dot(v[4:], v2[4:]); sp_ = lambda x: x is None or isinstance(x, str)
    if sp_(z):
        z, z2 = z2, z
    if sp_(z):
        return -(AL/4)*a
    if z2 is None:
        return -(AL/4)*a/z**3
    if isinstance(z2, str):
        return -(AL/4)*a/z
    r = 0
    if abs(a) > 1e-14:
        r = r-(AL/4)*a*(z/z2+z2/z)/(z**2-z2**2)**2
    if abs(b) > 1e-14:
        r = r-(AL/2)*b/(z**2-z2**2)**2
    return r


def wick(ins, mom, chi):
    if not ins:
        return 1.
    (v, z), rest = ins[0], ins[1:]; r = 0; o = one(v, z, mom, chi)
    if not (np.isscalar(o) and o == 0):
        r = o*wick(rest, mom, chi)
    for m in range(len(rest)):
        t = two(v, z, *rest[m])
        if not (np.isscalar(t) and t == 0):
            r = r+t*wick(rest[:m]+rest[m+1:], mom, chi)
    return r


def corr(ops, q0, qinf, w0=False, winf=False, chi=np.zeros(6)):
    """ops (terms, zeta, k or None), ordered between the leg qinf at infinity and the leg q0 at 0."""
    near = raise_w(q0) if w0 else [(1., q0, [])]; far = raise_w(qinf, True) if winf else [(1., np.zeros(6), [])]
    mom = [(k, z) for _, z, k in ops if k is not None]; zs = [z for _, z, _ in ops]; n = len(ops); res = 0
    bg = np.array([0, 0, 0, 0, 0, -2.])
    for fb in far:
        for cb in itertools.product(*[t for t, _, _ in ops], near):
            qs = [c[1] for c in cb]
            if np.max(np.abs(sum(qs)+fb[1]+qinf-bg)) > 1e-9:
                continue
            f = np.prod([c[0] for c in cb])*fb[0]; acc = qs[-1].copy()
            for m in range(n-1, -1, -1):
                f = f*eps(qs[m], acc); acc = acc+qs[m]
            f = f*eps(fb[1], acc)
            for m in range(n):
                f = f*zs[m]**int(round(2*dot(qs[m], qs[-1])))
                for l in range(m+1, n):
                    r = int(round(dot(qs[m], qs[l])))
                    if r:
                        f = f*(zs[m]**2-zs[l]**2)**r
            ins = [(v, zs[m]) for m in range(n) for v in cb[m][2]]+[(v, None) for v in cb[-1][2]]+[(v, 'inf') for v in fb[2]]
            res = res+f*wick(ins, mom, chi)
    for (ka, za), (kb_, zb) in itertools.combinations(mom, 2):
        kk = np.dot(ka, kb_)
        if abs(kk) > 1e-14:
            res = res*(((za-zb)/(za+zb))**2)**(AL*kk)
    return res


# ------------------------------------------------------------------ vertices
S6 = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
sp6 = lambda A, sg: [.5*sg*s for s in S6[A]]
Rv = lambda a, b, A, sg: [(1., np.array([.5*a, .5*b]+sp6(A, sg)+[-.5]), [])]
theta = lambda A, al=1: Rv(al, al, A, 1)            # undotted current
lam = lambda A, al: Rv(al, -al, A, -1)              # dotted current
wop = lambda al: np.array([.5*al, -.5*al, 0, 0, 0, -1.])
mu = lambda A: np.array([0, 0]+sp6(A, 1)+[-.5])
one_ = np.array(1.+0j)


def scal(A, B):
    q = -(np.array(S6[A])+np.array(S6[B]))/2.; i = int(np.argmax(np.abs(q))); return kd(2+i, int(q[i]))


KT, KB = 1.3, 0.9
k1, k2 = kd(0, -1)*KT, kd(0, 1)*KB                  # k1 = lambda1 lt1, lambda1=(--), lt1=(-+); k2 with lambda2=(++), lt2=(+-)
bot1, bot2, top1, top2 = kd(1, 1), kd(1, -1), kd(1, -1), kd(1, 1)
assert abs(np.dot(k1, k1))+abs(np.dot(k1, top1))+abs(np.dot(k1, bot1))+abs(np.dot(k2, top2)) < 1e-12
# legs needing p thetas to become the dotted photon; gaugino of the last step raised on request
leg1 = {0: lambda k: boson0(bot1, k), 1: lambda k: raise_R(Rv(-1, 1, 0, -1), k), 2: lambda k: boson0(scal(0, 1), k),
        3: lambda k: raise_R(Rv(-1, -1, 3, 1), k), 4: lambda k: boson0(top1, k)}
leg2 = {0: lambda k: boson0(bot2, k), 1: lambda k: raise_R(Rv(1, -1, 0, -1), k), 2: lambda k: boson0(scal(0, 1), k),
        3: lambda k: raise_R(Rv(1, 1, 3, 1), k), 4: lambda k: boson0(top2, k)}


def edge(shifts, n):
    """theta on the D(-1) edge itself: trapezoid in tau, u=tan tau, over both signs of u (the integrand is even). Yields (zetas, weight)."""
    T = [(np.arange(n)+.5+.37*m/len(shifts))*np.pi/n-np.pi/2+1j*e for m, e in enumerate(shifts)]
    G = np.meshgrid(*T, indexing='ij'); W = 1.
    for m, t in enumerate(T):
        u = np.tan(t); sh = [1]*len(T); sh[m] = -1; W = W*(0.5*np.pi/n*(1+u**2)*2*u).reshape(sh)
    return [1j*np.tan(x) for x in G], W


def circles(spec):
    """theta contours closed on the photons.  spec: per theta a list of (centre, radius, nodes)."""
    nd = []
    for m, L in enumerate(spec):
        zz, ww = [], []
        for c, r, n in L:
            ph = np.exp(2j*np.pi*(np.arange(n)+.5+.13*m)/n); zz.append(c+r*ph); ww.append(1j*r*ph*2*np.pi/n*(c+r*ph))
        nd.append((np.concatenate(zz), np.concatenate(ww)))
    G = np.meshgrid(*[x[0] for x in nd], indexing='ij', sparse=True); W = 1.
    for m, (_, w) in enumerate(nd):
        sh = [1]*len(nd); sh[m] = -1; W = W*w.reshape(sh)
    return G, W


# ================================================================== 1. one photon, four theta: SWY (3.8)/(3.7)
b0 = corr([(boson0(bot1, k1), one_, k1)], wop(1), wop(1))
for alt in (dict(w0=True), dict(winf=True)):        # the changer may sit on the photon, w or wbar
    assert abs(corr([(boson(bot1), one_, k1)], wop(1), wop(1), **alt)-b0) < 1e-12
gen = np.array([.3, .5, -.2, .6, .1, .4]); gen /= np.linalg.norm(gen)


def topdisc(cset, raised, w0, h=0., n=14, q0=wop(1), qi=wop(1), eta=.25):
    """{wbar, V_-, theta^4, w} integrated along the D(-1) edge; principal value where theta_+ meets theta_-."""
    neg = [m for m, (_, al) in enumerate(cset) if al < 0]; tot = 0; sg = list(itertools.product((1, -1), repeat=len(neg)))
    for s in sg:
        e = [0.]*4
        for m, x in zip(neg, s):
            e[m] = x*eta*(1+.3*m)
        Z, W = edge(e, n)
        ops = [(boson0(top1, k1), one_, k1)]+[(raise_R(theta(A, al)) if m in raised else theta(A, al), Z[m], None) for m, (A, al) in enumerate(cset)]
        tot = tot+np.sum(corr(ops, q0, qi, w0=w0, chi=np.sqrt(h)*gen)*W)/len(sg)
    return tot


main = tuple((A, 1) for A in range(4))
T4 = {(r, w0, h): topdisc(main, r, w0, h) for r, w0 in (((0,), True), ((2,), True), ((0, 1), False), ((1, 3), False)) for h in (0., 1.)}
R4 = T4[(0,), True, 0.]
assert max(abs(x-R4) for x in T4.values()) < 1e-9*abs(R4)
# SWY: ratio = (1/4!) 2^-8 alpha' [e k k k (th sig Sig th)(th sig Sig th) wsw]/[e' k wsw], with their matrices (A.2), (A.3), (A.8)
s1, s2, s3 = [np.array(m, complex) for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
sigma = [1j*s1, 1j*s2, 1j*s3, np.eye(2)]; sbar = [-1j*s1, -1j*s2, -1j*s3, np.eye(2)]  # H1 <-> (1,2), H2 <-> (3,0)
sl = lambda A, B, x, y: .5*sum(x[m]*y[n_]*(A[m]@B[n_]-A[n_]@B[m]) for m in range(4) for n_ in range(4))
X = []
for P, Q in ((sigma, sbar), (sbar, sigma)):         # the undotted chirality is the one top1 couples to
    f = .5*sum(top1[m]*k1[j]*(P[m]@Q[j]-P[j]@Q[m]) for m in range(4) for j in range(4))
    if np.max(abs(f)) < 1e-12:
        continue
    i = np.unravel_index(np.argmax(abs(f)), (2, 2))
    ks = [.5*sum(k1[l]*(P[l]@Q[m]-P[m]@Q[l]) for l in range(4))[i] for m in range(4)]
    wsw = [.5*sum(k1[j]*(Q[m]@P[j]-Q[j]@P[m]) for j in range(4)) for m in range(4)]
    low = sum(bot1[m]*wsw[m] for m in range(4)); j = np.unravel_index(np.argmax(abs(low)), (2, 2))
    X.append(abs(f[i]*sum(ks[m]*wsw[m][j] for m in range(4))/low[j]))
assert len(X) == 1
ratio38 = 2.**-8*AL*2*X[0]                          # (A.8): Sigma_a Sigma_a = 2 eps_ABCD, so 2*4! cancels 1/4!
ours = abs(R4/b0)/(2*np.pi)**4                      # dz/(2 pi i) for each theta
assert abs(ours/ratio38-1) < 1e-9, (ours, ratio38)
print("1 W^2F, four theta integrated along the D(-1) edge. top/bottom: SWY (3.8)/(3.7) =", ratio38, " here:", ours)
assert all(abs(T4[key]-R4) < 1e-9*abs(R4) for key in T4)
print("  same at h=0 and h=1 (exact in the separation, i.e. all W^2 chi^2n F) and for four changer placements")
bad = 0.
for cs in (((0, 1), (1, 1), (2, -1), (3, 1)), ((0, 1), (1, 1), (2, 1), (2, -1))):
    for a in (1, -1):
        bad = max([bad]+[abs(topdisc(cs, (0, 1), False, h, 20, wop(a), wop(-a))) for h in (0., 1.)])
assert bad < 1e-7*abs(R4)
print("  components other than (theta lambda)^4 vanish, with and without chi:", bad)

# ================================================================== 2. W mu lambda F at every lambda position
worst = 0.
for lams, a in itertools.product((1, -1), (1, -1)):
    for y in (.05, .3, 2., 9.):
        zl = np.array(1j*y)
        den = corr([(boson0(bot1, k1), one_, k1), (lam(2, lams), zl, None)], mu(2), wop(a))
        if abs(den) < 1e-12:
            continue
        tot = 0; sg = list(itertools.product((1, -1), repeat=4))
        for s in sg:
            Z, W = edge([x*.2*(1+.3*m) for m, x in enumerate(s)], 16)
            ops = [(boson0(top1, k1), one_, k1), (lam(2, lams), zl, None)]+[(raise_R(theta(A)) if A < 2 else theta(A), Z[A], None) for A in range(4)]
            tot = tot+np.sum(corr(ops, mu(2), wop(a))*W)/len(sg)
        worst = max(worst, abs(tot/den-R4/b0)/abs(R4/b0))
assert worst < 1e-3
print("2 W mu lambda F: same factor pi^4 kappa^2 at each lambda position, theta-lambda collisions included; worst", worst)

# mubar mu F_top: zero in every component, h=0 and h=1
mx = big = 0.
for cs in itertools.combinations([(A, al) for A in range(4) for al in (1, -1)], 4):
    Z, W = circles([[(1., (.004 if al > 0 else .08)*(1+.1*m), 6)] for m, (A, al) in enumerate(cs)])
    for r in (0, 3):
        for A, B in itertools.product(range(4), range(4)):
            ops = [(boson0(top1, k1), one_, k1)]+[(raise_R(theta(c, al)) if m == r else theta(c, al), Z[m], None) for m, (c, al) in enumerate(cs)]
            if np.max(np.abs(sum(t[0][0][1] for t in ops)+mu(A)+mu(B))) > 4:
                continue
            c = corr(ops, mu(A), mu(B), chi=gen)
            if not np.isscalar(c):
                mx = max(mx, abs(np.sum(c*W))); big = max(big, np.max(np.abs(c)))
assert big > 1 and mx < 1e-3
print("  mubar mu F_top with chi: every theta component integrates to", mx, "(integrand up to %.1e)" % big)


# ================================================================== 3. two photons: leg 2 at zeta=1, leg 1 at zeta=v, p and q thetas
def pair(p, q, s, raised=(), w0=False, winf=False, N=14, nr=5, nu=3, rp=.001, rm=.03, chi=np.zeros(6), at=None):
    """int dz/z (dressed/R - bare), in units of the w-exchange residue, times 2s; s = alpha' k1.k2."""
    sc = s/(AL*KT*KB); kt = k1*sc; L1, L2 = leg1[p](kt), leg2[q](k2)
    bare = lambda v: corr([(boson0(bot2, k2), one_, k2), (boson0(bot1, kt), np.array(v+0j), kt)], wop(1), wop(-1))*v*v
    th = [theta(m, 1) for m in range(p)]+[theta(m, -1) for m in range(q)]
    th = [raise_R(t) if m in raised else t for m, t in enumerate(th)]

    def dressed(v):
        d = abs(1-v); spec = []
        for m in range(p+q):
            r = rp*(1+.3*m) if m < p else rm*(1+.3*(m-p)); n = nr if m in raised else nu
            spec.append([(c, r*min(c, d), n) for c in (v, 1.)])            # every theta round both photons
        G, W = circles(spec); tot = 0.
        for j in range(G[0].size):                  # split the first contour to save memory
            cut = (slice(j, j+1),)+(slice(None),)*(p+q-1)
            ops = [(L2, one_, k2), (L1, np.array(v+0j), kt)]+[(t, z, None) for t, z in zip(th, [G[0][cut]]+list(G[1:]))]
            tot += np.sum(corr(ops, wop(1), wop(-1), w0=w0, winf=winf, chi=chi)*W[cut])
        return tot*v*v

    if at is not None:
        return dressed(at)
    f0 = bare(1e-9); r1, r2 = dressed(1e-3)/f0, dressed(1e-4)/f0; R = r2+(r2-r1)/9
    x, w = np.polynomial.legendre.leggauss(N); u = (x+1)/2; w = w/u
    I = sum(wi*(dressed(y)/R/f0-bare(y)/f0+dressed(1/y)/R/f0-bare(1/y)/f0) for y, wi in zip(u, w))
    return I*2*s, R




def pair_edge(p, q, s, R, w0=False, winf=False, N=8, acc=14):
    """the same integral with every theta ON the D(-1) edge, no contour pulled (theta_- shifted off theta_+ by either sign)."""
    sc = s/(AL*KT*KB); kt = k1*sc; L1, L2 = leg1[p](kt), leg2[q](k2); R = R*sc**max(p-1, 0)
    bare = lambda v: corr([(boson0(bot2, k2), one_, k2), (boson0(bot1, kt), np.array(v+0j), kt)], wop(1), wop(-1))*v*v

    def dressed(v, sg=1):
        c = min(v, 1/v)**.5; a = np.arctanh(c); e = min(.45, a/2); n = int(np.ceil(acc/(2*e))); c = v**.5
        T = [(np.arange(n)+.63+.37*m/(p+q))*np.pi/n-np.pi/2+(1j*e*sg if m >= p else 0) for m in range(p+q)]
        G = np.meshgrid(*T, indexing='ij'); W = 1.
        for m, t in enumerate(T):
            sh = [1]*(p+q); sh[m] = -1; W = W*(0.5*np.pi/n*c*(1+np.tan(t)**2)*2*c*np.tan(t)).reshape(sh)
        ops = [(L2, one_, k2), (L1, np.array(v+0j), kt)]
        ops += [(theta(m, 1) if m < p else theta(m-p, -1), 1j*c*np.tan(t), None) for m, t in enumerate(G)]
        return np.sum(corr(ops, wop(1), wop(-1), w0=w0, winf=winf)*W)*v*v

    assert abs(dressed(.4, 1)/dressed(.4, -1)-1) < 1e-4                    # no principal-value ambiguity
    f0 = bare(1e-9); x, w = np.polynomial.legendre.leggauss(N); u = (x+1)/2; w = w/u
    return sum(wi*(dressed(y)/R/f0-bare(y)/f0+dressed(1/y)/R/f0-bare(1/y)/f0) for y, wi in zip(u, w))*2*s


print("3 int dz/z (dressed - bare) x 2s, photon pair; (p,q) = thetas on each leg")
for p, q, R, a, b in ((1, 1, -1j*np.pi**2, False, False), (2, 1, -np.pi**3*KT, True, False), (1, 2, -np.pi**3*KB, False, True)):
    for s in (2.34, 3.3):
        I = pair_edge(p, q, s, R, a, b); assert abs(I) < 2e-4
        print("   on the edge itself (%d,%d) s=%.2f w%d wbar%d : %.1e" % (p, q, s, a, b, abs(I)))
rows = [  # p, q, raised thetas, w raised, wbar raised, expected integer
    (1, 1, (), False, False, 0), (2, 1, (), True, False, 0), (3, 1, (), True, False, 0), (4, 0, (0,), True, False, 0), (0, 4, (0,), False, True, 0),
    (4, 0, (0, 1), False, False, -2), (2, 2, (), True, True, -2)]
for p, q, r, a, b, expect in rows:
    for s in (2.34, 3.3):
        I, R = pair(p, q, s, r, a, b, N=10)
        assert abs(I-expect) < 2e-3, (p, q, r, s, I)
        print("   (%d,%d) s=%.2f raised %s w%d wbar%d : %.5f  (chart value %d)" % (p, q, s, r, a, b, I.real, expect))
I, R = pair(2, 2, 2.34, (3,), False, True, N=6); assert abs(I) > 5
print("   rejected chart (2,2) raised (3,) wbar1, two changers at one neck: %.1f, extra pole" % I.real)
c0, c1, c2 = [pair(1, 1, 2.34, (), at=.4, chi=c*gen) for c in (0, 1, 2)]; assert abs(c1/c0-1)+abs(c2/c0-1) < 1e-9
c0, c1, c2 = [pair(2, 2, 2.34, (), True, True, at=.4, chi=c*gen) for c in (0, 1, 2)]; assert abs((c2-c0)/(c1-c0)-4) < 1e-6
print("   chi-dependence at v=.4: none with changers on the legs (1,1); c0(1+%.3f chi^2) with both changers on w, wbar (2,2)" % (c1/c0-1).real)
assert .01*2*2.34 > 20*2e-3                         # a planted regular term 0.01 s^0 would be seen
full = '--full' in sys.argv
res = []
for s in ((1.7, 2.34, 3.3) if full else (2.34,)):
    for rp, rm in (((.001, .03), (.03, .001)) if full else ((.001, .03),)):
        I, R = pair(4, 4, s, (0, 4), True, True, N=12 if full else 8, nu=3 if full else 2, rp=rp, rm=rm)
        assert abs(I+4) < (3e-3 if full else 5e-2), I
        assert abs(abs(R)/(np.pi**8*KT**2*KB**2)/(s/(AL*KT*KB))**2-1) < 1e-2
        print("   (4,4) EIGHT theta, s=%.2f: %.5f %+.5fi ; residue/(product of one-photon factors) = %.5f ; regular part %.1e"
              % (s, I.real, I.imag, abs(R)/(np.pi**8*KT**2*KB**2)/(s/(AL*KT*KB))**2, abs(I+4)/(2*s)))

# ================================================================== 4. algebra of I
n, a, b, ct, cb, be = sp.symbols('n a b c_tt c_tb beta')
mom = lambda j: sp.factorial(j)                     # int dW W^j e^{-hW} at h=1
# top photon vertex f.W(1 + a h + b/W), pair f1.f2 W c ; density W^(5+2n), two or four photons, two of them dressed
dS1 = 2*a+2*b*mom(6)/mom(7)+3*ct*mom(6)/mom(7)
dS2 = 2*a+2*b*mom(8)/mom(9)+sp.Rational(5, 3)*(ct+4*cb)*mom(8)/mom(9)
I_ = sp.expand(9*dS2-sp.Rational(21, 2)*dS1)
scale = {a: -2*be, b: 8*be, ct: 4*be, cb: 2*be}     # w -> (1+beta F_top) w in chi^2 w w, (w w)^4, F w w
assert sp.simplify(dS1.subs(scale)) == 0 and sp.simplify(dS2.subs(scale)) == 0
assert sp.expand(I_.subs(cb, ct/2)-(-3*a-b+ct/2)) == 0
w_ = sp.Symbol('w')                                # P12/(P12+P13+P14), generic momenta
ep2, ep1 = ct/2, cb/2; d_ = b+3*a
Iw = -d_+20*(1-w_)*ep1+(10*w_-9)*ep2
assert sp.expand(Iw.subs(w_, sp.Rational(1, 3))-I_) == 0
assert Iw.subs({a: 0, b: 0, ct: 0, cb: 0}) == 0 and Iw.subs({a: 0, b: -3, cb: 1, ct: 2}).expand() == 4   # D395 control: I = 4
m_, bb, tt = sp.symbols('m b_bot t_top')           # density 1+m chi^2, photons 1+b chi^2, 1+t chi^2
S = lambda nb, nt: m_+2*(nb*bb+nt*tt)/2
assert sp.expand(9*(S(2, 2)-S(4, 0))-sp.Rational(21, 2)*(S(0, 2)-S(2, 0))+3*(tt-bb)) == 0
h_, T_ = sp.symbols('h T', positive=True)          # long strip: constant A from the w loop, next open level half a unit up
A_, B_ = sp.symbols('A B')
assert sp.limit(h_*sp.integrate((A_+B_*sp.exp(-T_/2))*sp.exp(-h_*T_), (T_, 0, sp.oo)), h_, 0) == A_
# Bose: tensor f12 f34, f13 f24, f14 f23 must have equal weights. Dressed 1,2; bare pair error 0
w12, w13 = ct+0, cb+cb
assert sp.solve(w12-w13, ct) == [2*cb]
print("4 I = -3a - b + c_tt/2 (a: W2chi2F, b: WmulamF, c: pair); zero under w rescaling; eps2 = 2 eps1 from Bose symmetry")
print("all checks passed in %.0f s" % (time.time()-t_start))
