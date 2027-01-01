"""Checks for PURE-SINGLE-MARK.md: the one-mark constant of the pure D(-1)-instanton.

Free-field correlators on the upper half plane, doubling trick, Dirichlet boundary, alpha'=2.
Picture changer as in 2606.06596 (3.x): X = 2{Q,xi} = 2c dxi + 2e^phi T_F - (1/2)(d eta e^{2phi} b + d(eta e^{2phi} b)).
L stands for lambda-tilde. S is the sum called (2.66) in Agmon's thesis; a_1 = (1+S/pi)/128.
"""
import itertools
import numpy as np
import sympy as sp
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.polynomial import polyfit

i = sp.I
bc3 = lambda a, b, c: (a-b)*(a-c)*(b-c)
X0, W0 = leggauss(40)


def quad(f, edges):
    t = 0
    for l, h in zip(edges[:-1], edges[1:]):
        t = t + np.sum(f((h+l)/2+(h-l)/2*X0)*(h-l)/2*W0, axis=-1)
    return t


def intx(f, y, a=-1e7, b=1e7):
    ed = np.linspace(np.arcsinh(a/y), np.arcsinh(b/y), 121)
    return quad(lambda u: f(y*np.sinh(u))*y*np.cosh(u), ed)


def pairings(idx):
    if not idx:
        yield 1, []
        return
    for j in range(1, len(idx)):
        for s, P in pairings(idx[1:j]+idx[j+1:]):
            yield s*(-1)**(j-1), [(idx[0], idx[j])]+P


# ------------------------------------------------------------------ 1. targets
def targets():
    y, w, N, a0, a1, a2 = sp.symbols('y w N a0 a1 a2')
    f = y**w*sp.exp(-2*sp.pi*y)
    # tau = tau_1 + i y, f e^{2 pi i tau_1}:  i y d_tau = (y/2) d_y - pi y on this harmonic
    dil = sp.simplify(y*sp.diff(f, y)/2/f)              # half from the dilaton
    ax = -sp.pi*y + w/2                                 # half from the axion with its U(1) connection
    assert sp.simplify(dil+ax-(-2*sp.pi*y*(1-w/(2*sp.pi*y)))) == 0
    assert sp.simplify(dil-(-sp.pi*y+w/2)) == 0         # the dilaton alone supplies w/2
    C = lambda n: a0*n*(n-1)/2+a1*n+a2
    s = sp.solve(sp.Poly(sp.expand(C(N+1)-C(N)-(4-N)/32), N).coeffs(), [a0, a1], dict=True)[0]
    assert s[a0] == -sp.Rational(1, 32) and s[a1] == sp.Rational(1, 8)
    assert 128*s[a1]-1 == 15                            # S = 15 pi
    # R^4 mode at N=4: sqrt(y) K_1(2 pi y) ~ e^{-2 pi y}(1+3/(16 pi y)): power y^0
    asy = sp.sqrt(y)*sp.sqrt(sp.pi/(4*sp.pi*y))*sp.exp(-2*sp.pi*y)
    assert sp.simplify(y*sp.diff(sp.log(asy), y)+2*sp.pi*y) == 0


# ------------------------------------------------------------------ 2. annulus
def annulus():
    b, u, L = sp.symbols('b u L', positive=True)
    lim = lambda F, v, lo, hi: sp.simplify(F.subs(v, hi)-F.subs(v, lo))
    F = sp.integrate(sp.apart((1-b**2)**2/(b**2*(1+b**2)), b), b)/2
    loop = lim(F, b, 1/(2*L), 2*L)                      # kappa^1 loop, thesis (2.44)
    assert sp.limit(loop-2*L, L, sp.oo) == -sp.pi
    # Ramond loop: density with both PCOs on C is d/du of 8 cot u; seam height 2 pi t0 = ln(a^2 L^2 sin^2 u)
    p, z, wt = sp.symbols('p z wt')
    G = 8*sp.tan((p-wt)/2)*sp.cot((p-z)/2)*sp.cot((z-wt)/2)
    val = complex(G.subs({p: 0.3+40*sp.I, z: 0.7, wt: -0.7}).evalf())
    assert abs(val-8/np.tan(0.7)) < 1e-9
    assert abs(complex(G.subs({p: 0.3-40*sp.I, z: 0.7, wt: -0.7}).evalf())-8/np.tan(0.7)) < 1e-9
    t0p = sp.diff(sp.log(sp.sin(u)**2), u)
    K = sp.integrate(sp.expand(2*(1/sp.sin(u)**2-1)), u)
    assert sp.simplify(t0p*sp.cot(u)-2*sp.cot(u)**2) == 0
    seam = 4*(K.subs(u, sp.pi-1/L)-K.subs(u, 1/L))      # 4 * int 2cot^2 = 8 int cot^2
    assert abs(sp.N((seam-16*L).subs(L, 10**5))+sp.N(8*sp.pi)) < 1e-3
    # curved seam from the thesis's own COO coordinates: dz/dw=(1+b^2)/(a L); multiplier v0=1/(4 b^2 rho^2)
    a = sp.symbols('a', positive=True)
    rho = a*L/(1+b**2)
    assert sp.simplify(1/(4*b**2*rho**2)*(a**2*L**2)*(2*b/(1+b**2))**2-1) == 0


# ------------------------------------------------------------------ 3. gauge-parameter diagram
def gauge():
    A = 1e4
    F = lambda x, g2, g4: -2*np.log(abs(x-1))+np.log(g2)+np.log(g4)
    s = lambda sg: F(sg/A**2, 1/A, A**-3)
    t = lambda sg: F(1+sg/A**2, A**-3, A**-3)
    u = lambda sg: F(sg*A**2, 1/A, A)
    tot = (s(-1)-u(-1))+(t(-1)-s(1))+(u(1)-t(1))
    assert abs(tot) < 1e-6                              # with g_2,g_4>0 throughout; thesis (2.152) has -2 pi i


# ------------------------------------------------------------------ 4. vertical-integration rule
def vi_rule():
    from sympy import Symbol
    b, r, q = sp.symbols('b r q')
    x0 = Symbol('x0_')

    def corr(ls):
        """letters ('xi',z)('dxi',z)('eta',z)('e',q,z)('c',z)('psi',z); one fermion direction"""
        for n, l in enumerate(ls):
            if l[0] == 'dxi':
                t = sp.Dummy()
                l2 = list(ls); l2[n] = ('xi', t)
                return sp.diff(corr(l2), t).subs(t, l[1])
        sec = {'c': 0, 'xi': 1, 'eta': 1, 'e': 2, 'psi': 3}
        ls = [('xi', x0)]+list(ls)
        key = lambda l: (sec[l[0]], 1 if l[0] == 'eta' else 0)
        s = 1
        for m in range(len(ls)):
            for n in range(m+1, len(ls)):
                if key(ls[m]) > key(ls[n]):
                    s = -s                              # every letter used here is odd
        c = [l[1] for l in ls if l[0] == 'c']; x = [l[1] for l in ls if l[0] == 'xi']
        h = [l[1] for l in ls if l[0] == 'eta']; e = [l[1:] for l in ls if l[0] == 'e']; ps = [l[1] for l in ls if l[0] == 'psi']
        if len(c) != 3 or len(x)-len(h) != 1 or sum(k for k, _ in e) != -2:
            return sp.Integer(0)
        P = bc3(*c)
        for v in itertools.combinations(x, 2): P *= v[0]-v[1]
        for v in x:
            for k in h: P /= v-k
        for v, k in itertools.combinations(e, 2): P *= (v[1]-k[1])**(-v[0]*k[0])
        M = sum(sg*sp.prod([1/(ps[m]-ps[n]) for m, n in Q]) for sg, Q in pairings(list(range(len(ps)))))
        return s*P*M
    W = lambda z, c=True: ([('c', z)] if c else [])+[('e', -1, z), ('psi', z)]
    gV = [('eta', i), ('c', -i), ('e', 1, i), ('psi', i), ('e', -1, -i), ('psi', -i)]
    mV = [('c', i), ('c', -i), ('e', -1, -i), ('psi', -i)]
    B = lambda pre, post: -corr(pre+W(-b, False)+W(b)+post)-corr(pre+W(-b)+W(b, False)+post)
    om = lambda r: 2*B([('c', r), ('dxi', r)], gV)*sp.Rational(-1, 2)-B([('e', 1, r), ('psi', r)], mV)/(r-i)**2
    Gf = lambda r: corr([('xi', r)]+W(-b)+W(b)+gV)*sp.Rational(-1, 2)
    lhs = om(r)-om(q); rhs = sp.diff(Gf(r)-Gf(q), b)
    for v in ({b: .7, r: .3+.4*i, q: 1.1+.2*i}, {b: 1.3, r: -.9+.5*i, q: .2+1.8*i}):
        v = {**v, x0: sp.Rational(3, 7)+2*i}
        assert abs(complex(sp.N(lhs.subs(v)))/complex(sp.N(rhs.subs(v)))-2) < 1e-9   # X -> 2 xi, sign +


# ------------------------------------------------------------------ 5. phi sector
g = np.zeros((10, 10)); g[0, 1] = g[1, 0] = g[2, 3] = g[3, 2] = 1
for _a in range(4, 10): g[_a, _a] = 1
p = np.eye(10)[0]; lp = np.eye(10)[1]
k = np.array([3, -2, 1, 5, 1, 1, 0, 0, 0, 0.])
_u = np.array([1, -1, 1, 0, 1, 1, 0, 0, 0, 0.]); lk = _u/(k@g@_u)
pol = lambda q, l: np.linalg.inv(g)-np.outer(q, l)-np.outer(l, q)   # sqrt8 times the dilaton polarisation


def phi_dilaton_pair():
    """-2<[xi(x)-xi(old)] e^-phi psi^rho(x) XV(i) XV(iy)>, fitted to p, k, e1.k, e2.p"""
    e1, e2 = pol(p, lp), pol(k, lk)
    assert abs(k@g@k) < 1e-12 and abs(lk@g@lk) < 1e-12 and abs((e1@g).trace()-8) < 1e-12
    plans = {}

    def wick(name, T, zs, excl):
        if name not in plans:
            let = 'abcdef'; n = len(zs); pl = []
            for s, P in pairings(list(range(n))):
                if excl in P: continue
                sub = [''.join(let[q] for q in sl) for _, sl in T]; ops = [A for A, _ in T]; ff = None
                for a, b in P:
                    if 0 in (a, b): ff = b if a == 0 else a
                    else: sub.append(let[a]+let[b]); ops.append(g)
                pl.append((s, P, np.einsum(','.join(sub)+'->'+let[ff], *ops, optimize=True)))
            plans[name] = pl
        out = 0
        for s, P, v in plans[name]:
            f = s
            for a, b in P: f = f/(zs[a]-zs[b])
            out = out+np.multiply.outer(v, f*np.ones_like(zs[0]))
        return out

    def VI(x, y, old):
        z1, w1, z2, w2 = 1j, -1j, 1j*y, -1j*y
        x = x.astype(complex); tot = 0
        for first in (True, False):
            if first: zo, wo, zm, wm, P, Po, em, eo = z1, w1, z2, w2, k, p, e2, e1
            else: zo, wo, zm, wm, P, Po, em, eo = z2, w2, z1, w1, p, k, e1, e2
            # ghosts: xi eta, ccc, e-charges -1(x),+1(zo),-1(wo),-1(wm)
            gh = (1/(x-zo)-1/(old-zo))
            c = bc3(w1, z2, w2) if first else bc3(z1, w1, w2)
            ch = (x-zo)/(x-wo)/(x-wm)*(zo-wo)*((zo-wm)/(wo-wm) if first else (wm-zo)/(wm-wo))
            c0 = 1/(zm-zo)-1/(zm-wo); ePo = Po@g@em
            if first:
                v1 = wick('f1', [(eo, (1, 2)), (ePo, (3,))], [x, zo, wo, wm], None)
                v2 = wick('f2', [(eo, (1, 2)), (P, (3,)), (em, (4, 5))], [x, zo, wo, zm, zm, wm], (3, 4))
            else:
                v1 = wick('g1', [(ePo, (1,)), (eo, (2, 3))], [x, wm, zo, wo], None)
                v2 = wick('g2', [(P, (1,)), (em, (2, 3)), (eo, (4, 5))], [x, zm, zm, wm, zo, wo], (1, 2))
            # e-ordering V2: charges of V1 come first; +/- from moving the single odd psi past the eta block
            tot = tot+(0.5*gh*c*ch)*(c0*v1+v2)
        return tot
    B = np.array([p, k, e1@g@k, e2@g@p]).T

    def coef(L):
        y = 1/L**2; c = 1/L
        A = np.array([intx(lambda x: VI(x, y, -1j*y)[m], y, -c, c) for m in range(10)])
        C = np.array([intx(lambda x: VI(x, y, -1j)[m], y, c, 1e7)+intx(lambda x: VI(x, y, -1j)[m], y, -1e7, -c) for m in range(10)])
        s, _, rk, _ = np.linalg.lstsq(B, A+C, rcond=None)
        assert rk == 4 and abs(B@s-A-C).max() < 1e-6
        return s/8
    a, b = coef(300.), coef(600.)
    slope = (b-a)/300; const = (2*a-b)/np.pi
    scale = slope[0]/4                                  # common orientation factor, |scale|=1
    assert abs(abs(scale)-1) < 1e-3
    assert np.allclose(slope/scale, [4, 4, 0, 0], atol=1e-3)
    assert np.allclose(const/scale, [4, 4, -1, -1], atol=3e-2)
    # => half of DD: -2sqrt2 (L+pi)(ip+ik) + 2pi(e.k+e.p), thesis (2.163)


def phi_axion_route():
    """same field map from D(i) A(iy): only the axion momentum multiplies it"""
    x, y = sp.symbols('x y', positive=True)
    w1, w2 = i*y, -i*y
    s2 = lambda z: (z-w1)*(z-w2)
    R = lambda z, w: ((z-w1)*(w-w2)+(z-w2)*(w-w1))/(2*(z-w))
    es = (x-i)*(2*i)/(x+i)

    def V(old):
        pre = (1/(x-i)-1/(old-i))*bc3(-i, w1, w2)*(-1)*es/(s2(x)*s2(-i))/(2*i*y)
        return sp.simplify(pre*(R(x, i)-R(x, -i))), sp.simplify(pre*R(i, -i))
    eB, tB = V(-i)
    assert abs(complex((eB*(x**2+1)).subs({x: .7, y: 1e-4}).evalf())-2/1j) < 1e-3     # int -> -2 pi i e.k
    assert abs(complex((tB*x**2).subs({x: .01, y: 1e-6}).evalf())-0.5j) < 1e-3       # int_{|x|>1/L} -> i L tr e
    f = [sp.lambdify((x, y), V(o)[1], 'numpy') for o in (w1, w2)]
    L = 1e3
    part = [intx(lambda t: F(t+0j, L**-2), L**-2, -1/L, 1/L) for F in f]
    assert abs(part[0]+part[1]) < 1e-2 and abs(abs(part[0].imag)-np.pi) < 1e-2        # +-pi cancels in the average
    # kappa^1 exchange (2.168): (b-i)^2 for one PCO side, (b+i)^2 for the other
    b = sp.symbols('b', positive=True)
    one = sp.integrate(sp.simplify((b-i)**2/(b+b**3)-(b**2-1)/(b+b**3)), (b, 0, sp.oo))
    assert sp.simplify(one+i*sp.pi) == 0                # averages to zero


# ------------------------------------------------------------------ 6. theta sector
def gammas():
    s0, sx, sy, sz = np.eye(2), np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1]).astype(complex)
    out = []
    for a in range(5):
        for s in (sx, sy):
            m = np.eye(1)
            for f in [sz]*a+[s]+[s0]*(4-a): m = np.kron(m, f)
            out.append(m)
    return np.array(out)


Gm = gammas(); E = np.eye(10, dtype=complex)
sl = lambda v: np.einsum('m,mab->ab', v, Gm)
n1, m1 = (E[0]+1j*E[1])/2**.5, (E[0]-1j*E[1])/2**.5
n2, m2 = (E[2]+1j*E[3])/2**.5, (E[2]-1j*E[3])/2**.5
C_ = np.eye(32, dtype=complex)
for _g in Gm:
    if np.allclose(_g, _g.T): C_ = C_@_g
chi = np.eye(32, dtype=complex)
for _g in Gm: chi = chi@_g
chi = chi/np.sqrt((chi@chi)[0, 0]+0j)
CG = np.array([C_@m for m in Gm])


def matchings(idx, excl):
    def rec(r):
        if not r: yield [], []; return
        for P, U in rec(r[1:]): yield P, [r[0]]+U
        for j in range(1, len(r)):
            if (r[0], r[j]) in excl: continue
            for P, U in rec(r[1:j]+r[j+1:]): yield [(r[0], r[j])]+P, U
    for P, U in rec(list(idx)):
        o = [q for pr in P for q in pr]+U
        yield (round(np.linalg.det(np.eye(len(o))[o])) if o else 1), P, U


class Theta:
    """theta(x), dilatino (-1/2,-1) at iy with closed polarisation u_m = g_m lam - k_m lk-slash lam"""
    def __init__(s, pk, seed, lkv):
        r = np.random.default_rng(1)
        s.p, s.lp, s.k = n1, m1, pk*m1+n2; s.pk = pk
        s.lk = lkv/(lkv@s.k)
        v = r.normal(size=32)+1j*r.normal(size=32); v = v+chi@v
        s.lam = sl(s.k)@v; s.sg = (s.lam@(chi@s.lam).conj()/(s.lam@s.lam.conj())).real
        s.PL = (np.eye(32)-round(s.sg)*chi)/2        # chirality of u_m: all four spin fields share it
        r = np.random.default_rng(50+seed); s.c1 = s.PL@(r.normal(size=32)+1j*r.normal(size=32)); s.ep = s.c1@C_
        s.u = [Gm[m]@s.lam-s.k[m]*(sl(s.lk)@s.lam) for m in range(10)]
        assert max(abs(sl(s.k)@v).max() for v in s.u) < 1e-9
        assert np.allclose(sum(Gm[m]@s.u[m] for m in range(10)), 8*s.lam)
        s.basis = [s.ep@s.lam, s.ep@sl(s.p)@sl(s.lp)@s.lam, s.ep@sl(s.p)@sl(s.lk)@s.lam, s.ep@sl(s.lk)@sl(s.lp)@s.lam]
        s.pol = [(E[m], E[m], 8**-.5) for m in range(10)]+[(s.lp, s.p, -8**-.5), (s.p, s.lp, -8**-.5)]
        s.c = {}

    def terms(s, ops, excl):
        key = tuple(ops)
        if key in s.c: return s.c[key]
        ps = [o for o in ops if o in tuple('pqstm')]; out = []
        for sg, P, U in matchings(range(len(ps)), excl):
            tot = 0
            for es, et, co in s.pol:
                f0 = co*(s.k@es if 'ks' in ops else 1)*(s.k@et if 'kt' in ops else 1)*(es@et if 'st' in ops else 1)
                if f0 == 0: continue
                for m in range(10):
                    vec = {'p': s.p, 'q': -s.p, 's': es, 't': et, 'm': E[m]}; f = f0
                    for a, b in P: f = f*(vec[ps[a]]@vec[ps[b]])
                    if f == 0: continue
                    M = [sl(vec[ps[a]]) for a in U]; w = 0
                    perms = list(itertools.permutations(range(len(U))))
                    for pm in perms:
                        t = s.u[m]
                        for q in reversed(pm): t = M[q]@t
                        w = w+round(np.linalg.det(np.eye(len(U))[list(pm)]))*t
                    tot = tot+f*(s.ep@w)/len(perms)/2**(len(U)/2)
            if abs(tot) > 1e-12: out.append((sg, P, U, tot))
        s.c[key] = out
        return out

    def mat(s, ops, excl, zs, x, w1):
        out = 0
        for sg, P, U, co in s.terms(ops, excl):
            f = sg*co*(w1-x)**((len(U)-3)//2+0.0)
            for a, b in P: f = f*((zs[a]-w1)*(zs[b]-x)+(zs[b]-w1)*(zs[a]-x))/(2*(zs[a]-zs[b]))
            out = out+f
        return out

    def dil(s, x, y):                                    # density, both PCOs on the dilaton
        w1, w2, J, K = 1j*y, -1j*y, 1j, -1j
        s2 = lambda z: (z-x)*(z-w1)
        ks, kt = 1/(J-w1)-1/(J-w2), 1/(K-w1)-1/(K-w2)
        r = ks*kt*s.mat(['ks', 'kt', 'm'], [], [w2], x, w1)-s.mat(['st', 'm'], [], [w2], x, w1)/4
        r = r+ks/s2(K)*s.mat(['ks', 'q', 't', 'm'], [(0, 1)], [K, K, w2], x, w1)
        r = r+kt/s2(J)*s.mat(['kt', 'p', 's', 'm'], [(0, 1)], [J, J, w2], x, w1)
        r = r+s.mat(['p', 's', 'q', 't', 'm'], [(0, 1), (2, 3)], [J, J, K, K, w2], x, w1)/s2(J)/s2(K)
        return 1j*(bc3(J, K, w2)+bc3(J, K, w1))/s2(w2)*r

    def vi(s, x, y, keep, old):                          # keep = PCO left on the dilaton (+i or -i)
        w1, w2, J, K = 1j*y, -1j*y, 1j, -1j
        s2 = lambda z: (z-x)*(z-w1)
        m = s.mat(['s', 't', 'm'], [], [J, K, w2], x, w1)/s2(w2)
        xe = lambda a, b, e: 1/(a-e)-1/(b-e)
        if keep == 1: return xe(K, old, J)*bc3(K, w1, w2)*2j*(J-w2)/(K-w2)/s2(K)*m
        return -xe(J, old, K)*bc3(J, w1, w2)*2j/(J-w2)*(K-w2)/s2(J)*m

    def axi(s, x, y):                                    # density, axion at i, PCO on the dilatino at -iy
        w1, w2 = 1j*y, -1j*y; z = [x, w1, 1j, -1j]
        if 'A' not in s.c:
            f = s.PL@sl(s.p)@np.linalg.inv(C_)@s.PL.T; kp = -s.k
            def N(c1, c2, f):
                a = np.einsum('a,mab,b->m', c1, CG, c2)@np.einsum('mab,ab->m', CG, f)
                return np.array([a, np.einsum('ma,mb,ab->', np.einsum('a,mab->mb', c1, CG), np.einsum('a,mab->mb', c2, CG), f)])
            T = [N(s.c1, sum(s.p[m]*s.u[m] for m in range(10)), f)]+[np.zeros(2, complex) for _ in range(4)]
            for m in range(10):
                A = (sl(kp)@Gm[m]-kp[m]*np.eye(32))/2; u = s.u[m]
                T[1] += N(A@s.c1, u, f); T[2] += N(s.c1, A@u, f); T[3] += N(s.c1, u, A@f); T[4] += N(s.c1, u, f@A.T)
            s.c['A'] = T
        T = s.c['A']; D = 1
        for a in range(4):
            for b in range(a+1, 4): D = D*(z[a]-z[b])
        co = lambda t: (t[0]*(z[0]-z[2])*(z[1]-z[3])+t[1]*(z[0]-z[1])*(z[2]-z[3]))/D
        r = (1/(w2-1j)-1/(w2+1j))*co(T[0])+sum(co(T[n+1])/(w2-z[n]) for n in range(4))
        return 1j*(bc3(1j, -1j, w2)+bc3(1j, -1j, w1))*r


def theta():
    ys = np.array([.15, .25, .35, .45, .55, .65, .8])
    for pk, l in ((1., m2), (2., m1+.7*m2+.3*n2-.21*n1)):
        A = [Theta(pk, s, l) for s in range(5)]; M = np.array([q.basis for q in A])

        def fit(f, y):
            v = np.array([intx(lambda x: f(q, x), y) for q in A])/(1j*np.pi)
            s = np.linalg.lstsq(M, v, rcond=None)[0]
            assert abs(M@s-v).max() < 1e-9*max(1, abs(v).max())
            return s
        D = np.array([fit(lambda q, x: q.dil(x, y), y) for y in ys])/8
        c = polyfit(ys, (D*(ys**2*(1-ys**2)**2)[:, None]).real, 6)
        # density (1-y^2)/y^2 - (pk/(1-y^2))(pslash lpslash + pslash lkslash)
        assert np.allclose(c[:, 0], [1, 0, -3, 0, 3, 0, -1], atol=1e-3)
        assert np.allclose(c[:, 1], [0, 0, -pk, 0, pk, 0, 0], atol=1e-3) and np.allclose(c[:, 2], c[:, 1], atol=1e-3)
        v = {}
        for kp in (1, -1):
            a = (np.array([fit(lambda q, x: q.vi(x, y, kp, -1j*y), y)[0] for y in (1e-3, 5e-4)])/8).real
            pole = (a[1]-a[0])/(1/5e-4-1/1e-3); v[kp] = a[0]-pole/1e-3
            assert abs(pole+1) < 1e-2                    # cancels the 1/y0 of the density
        assert abs(v[1]-2) < 2e-2 and abs(v[-1]) < 2e-2
        # axion
        a = np.array([fit(lambda q, x: q.axi(x, y), y) for y in ys])
        c = polyfit(ys, (a*(ys*(1-ys**2))[:, None]).real, 5)/(64*2*pk)
        # (2-y+2y^2)/(y-y^3), thesis (2.176), plus the same pslash lkslash term as the dilaton
        assert np.allclose(c[:, 0], [2, -1, 2, 0, 0, 0], atol=1e-3) and np.allclose(c[:, 2], [0, .5, 0, 0, 0, 0], atol=1e-3)
        assert np.allclose(c[:, [1, 3]], 0, atol=1e-3)
        # moving the dilatino's PCO from -iy to +iy in |x|<1/L
        q = A[0]; L = 300.; y = L**-2
        sh = {kp: (intx(lambda x: q.vi(x, y, kp, 1j*y)-q.vi(x, y, kp, -1j*y), y, -1/L, 1/L)/(1j*np.pi*q.basis[0])/8).real for kp in (1, -1)}
        assert abs(sh[1]+4) < 2e-2 and abs(sh[-1]-4) < 2e-2
    # kappa^1 exchange with the dilatino's PCO at -i or +i: principal values in the ratio -1 : 3
    PV = lambda F: quad(lambda t: (F(np.sinh(t))+F(-np.sinh(t)))*np.cosh(t), np.linspace(1e-9, 17, 80))
    ka, kb = PV(lambda x: -1j/(2*x*(x-1j))), PV(lambda x: 1j*(3*x-1j)/(2*x*(x**2+1)))
    assert abs(kb/ka+3) < 1e-5
    # size of the exchange: |P A_D| = 4/|A_D'| from (2.37), |A_D'| = sqrt2, dilatino vertex (gamma.u=8)/sqrt2 * |PV|; unit 8 pi
    assert abs(4/2**.5*(8/2**.5)*abs(ka)/(8*np.pi)-1) < 1e-4
    # constant in the bracket = -(VI const) + exchange; exchange = e*(+1 or -3), sign e flips with the dilaton's PCO side
    vals = []
    for kp, e in ((1, 1), (-1, -1)):
        V = 2 if kp == 1 else 0; S = -4 if kp == 1 else 4
        vals += [-V+e*1, -(V+S)+e*(-3)]
    assert vals == [-1]*4
    return sp.Integer(-1), -sp.Rational(1, 2)           # dilaton, axion


# ------------------------------------------------------------------ 7. totals
def dilaton_pair_scheme():
    """the same rule reproduces the kappa^1 exchange -2 of (2.37): VI[(i,iy)<-(i,-iy)] = 2e in half-DD units"""
    y = sp.symbols('y', positive=True)
    z1, w1, z2, w2 = i, -i, i*y, -i*y
    ch = (z1-w1)*(z1-z2)*(z1-w2)/((w1-z2)*(w1-w2)*(z2-w2))
    xe = 1/(z2-z1)-1/(w2-z1)
    v = sp.limit(2*sp.Rational(1, 2)*xe*bc3(w1, z2, w2)*ch*8/((z1-w1)*(z2-w2)), y, 0)
    assert abs(v) == 8                                  # my normalisation is twice half-DD, so |2e| = 4, |e| = 2


def totals(c):
    cD, cA = c
    L, pi = sp.symbols('L'), sp.pi
    thesis = (-pi+2*L)+(2*pi+2*L)+(-pi-10*L)+16*pi
    assert sp.expand((1+thesis/pi)/128-(sp.Rational(17, 128)-3*L/(64*pi))) == 0
    # field map for delta tau: x = phi(1+M), M = 2L - sqrt2 pi e, tr e = sqrt8
    phi = -(10*2*L-sp.sqrt(2)*pi*sp.sqrt(8))
    th = -16*pi*(cD+sp.Rational(1, 4))                  # 1/4 = spinor trace of pslash lpslash /4
    S_D = (-pi+2*L)+(-8*pi+16*L)+2*L+phi+th
    assert sp.expand(S_D) == 7*pi
    # string-frame measure: 10 bosons, 16 fermions, one ghost pair: g_s^(7/2), Sen 2104.11109 (4.50)
    assert sp.Rational(-10+16+1, 2) == sp.Rational(7, 2) and sp.expand(S_D/(2*pi)) == sp.Rational(7, 2)
    # dilaton half of N legs: -2 pi N; +pi from (2.39). Exact: -2 pi (N-4)
    N = sp.symbols('N')
    assert sp.expand(-2*pi*N+S_D+pi+2*pi*(N-4)) == 0
    S_A = -16*pi*cA
    assert sp.expand(-2*pi*N+S_A+2*pi*(N-4)) == 0          # axion half: the U(1) weight of sixteen theta
    assert sp.expand(S_D+S_A) == 15*pi and (1+(S_D+S_A)/pi)/128 == sp.Rational(1, 8)


if __name__ == '__main__':
    import time
    t = time.time()
    for f in (targets, annulus, gauge, dilaton_pair_scheme, phi_dilaton_pair, phi_axion_route):
        f(); print('ok', f.__name__, round(time.time()-t, 1))
    vi_rule(); print('ok vi_rule', round(time.time()-t, 1))
    totals(theta()); print('ok theta, totals', round(time.time()-t, 1))
    print('lambda-tilde cancels; S = 7 pi (dilaton) + 8 pi (axion) = 15 pi, a_1 = 1/8')
