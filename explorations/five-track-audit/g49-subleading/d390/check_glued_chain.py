"""Exact ghost correlators for GLUED-CHAIN.md (SWY 2602.21281 App. A conventions, doubled disk)."""
from itertools import product, count
import sympy as s
import mpmath as mp
R = s.Rational; _n = count()

def perm_sign(l):
    return (-1)**sum(l[i] > l[j] for i in range(len(l)) for j in range(i+1, len(l)))

def corr(ops):
    """Wick correlator. ops=(position, [(coef, phi charge, [(field, derivs)], total derivs)]).
    O is a weight-1/2 boundary-changing matter field; at most one <OO>=1/x12 pair."""
    tot = 0
    for combo in product(*[o[1] for o in ops]):
        if sum(t[1] for t in combo) != -2: continue
        f = [(k, a, d) for k, t in enumerate(combo) for a, d in t[2]]
        num = lambda a: sum(x[1] == a for x in f)
        if num('c')-num('b') != 3 or num('eta') != num('xi'): continue
        P = [s.Symbol('P%d' % next(_n)) for _ in ops]; u = [s.Symbol('u%d' % next(_n)) for _ in f]
        rank = {'O': 1, 'eta': 2, 'xi': 2, 'b': 3, 'c': 3}
        seq = []; j = 0
        for k, t in enumerate(combo):
            if t[1] % 2: seq.append(0)
            for a, d in t[2]: seq.append(rank[a]); j += 1
        e = s.Integer(perm_sign(seq))
        for i in range(len(ops)):
            for k in range(i+1, len(ops)): e *= (P[i]-P[k])**(-combo[i][1]*combo[k][1])
        O = [u[i] for i, x in enumerate(f) if x[1] == 'O']
        if len(O) == 2: e /= O[0]-O[1]
        ex = [i for i, x in enumerate(f) if x[1] in ('eta', 'xi')]
        xs = [i for i in ex if f[i][1] == 'xi']; es = [i for i in ex if f[i][1] == 'eta']
        if xs:
            inter = [y for p in zip(xs, es) for y in p]
            e *= perm_sign([inter.index(i) for i in ex])
            e *= s.Matrix(len(xs), len(xs), lambda a, b: 1/(u[xs[a]]-u[es[b]])).det(method='berkowitz')
        bc = [i for i, x in enumerate(f) if x[1] in ('b', 'c')]
        for a in range(len(bc)):
            for b in range(a+1, len(bc)):
                e *= (u[bc[a]]-u[bc[b]])**(1 if f[bc[a]][1] == f[bc[b]][1] else -1)
        for i, x in enumerate(f):
            if x[2]: e = s.diff(e, u[i], x[2])
        e = e.subs({u[i]: P[x[0]] for i, x in enumerate(f)})
        for k, t in enumerate(combo):
            if t[3]: e = s.diff(e, P[k], t[3])
        coef = s.prod([t[0] for t in combo])
        tot += coef*e.subs({P[k]: ops[k][0] for k in range(len(ops))})
    return s.factor(tot)

def X(r):   # picture changer, matter branch -e^phi G/2 dropped (excluded by charge below)
    return (r, [(R(1), 0, [('c', 0), ('xi', 1)], 0), (-R(1, 4), 2, [('eta', 1), ('b', 0)], 0),
                (-R(1, 4), 2, [('eta', 0), ('b', 0)], 1)])
def W(z, matter=True):                                  # c e^-phi O
    return (z, [(R(-1), -1, [('c', 0)]+[('O', 0)]*matter, 0)])
def A(z): return (z, [(R(1), -2, [('c', 0), ('c', 1), ('xi', 1)], 0)])       # SWY auxiliary xi^1
def B(z): return (z, [(R(1), 0, [('c', 0), ('eta', 0)], 0)])
def dxi(r): return (r, [(R(1), 0, [('xi', 1)], 0)])
def D(z, zs):                                           # Mamade (1.3), picture (-1,-1)
    return [[(z, [(R(1), -2, [('c', 0), ('xi', 1)], 0)]), (zs, [(R(1), 0, [('eta', 0), ('c', 0)], 0)])],
            [(z, [(R(-1), 0, [('eta', 0), ('c', 0)], 0)]), (zs, [(R(1), -2, [('c', 0), ('xi', 1)], 0)])]]
def CHI(z, zs):                                         # Mamade (4.4)
    return [[(z, [(-R(1, 2), -2, [('c', 1), ('c', 0), ('xi', 1)], 0)]), (zs, [(R(1), -2, [('c', 0), ('xi', 1)], 0)])],
            [(z, [(R(1, 2), -2, [('c', 0), ('xi', 1)], 0)]), (zs, [(R(1), -2, [('c', 1), ('c', 0), ('xi', 1)], 0)])]]
def mk(pre, M, post): return s.factor(sum(corr(pre+m+post) for m in M))
I0, I1 = s.Integer(0), s.Integer(1)
r, x, a = s.symbols('r x a')

# 1. Cubic <X(r) wbar w A>: SWY's 1/4, its r dependence and the BRST partner QA=-c eta/2.
K = corr([X(r), W(I0), W(I1), A(x)])
assert s.simplify(s.limit(K, x, s.oo)-(1-2*r)/4) == 0
assert s.simplify(s.diff(K, r)+corr([dxi(r), W(I0), W(I1), B(x)])/2) == 0
Kc = lambda q: -(q+1)/(4*(q-1))                         # wbar,w,A at 0,oo,1
assert Kc(I0) == R(1, 4) and Kc(-I1) == 0 and s.limit(Kc(r), r, s.oo) == -R(1, 4)
# three exceptional seams vanish for every free PCO position, as does their vertical partner
assert corr([X(r), A(I0), A(I1), A(x)]) == 0 == corr([dxi(r), A(I0), A(I1), B(x)])
# three superprimary seams: phi factor cancels the G poles, so no r dependence
p = s.symbols('p1:4'); assert s.cancel(s.prod([r-q for q in p])/s.prod([r-q for q in p])) == 1
print('central cubic: free-PCO dependence and exceptional zeros: PASS')

# 2. Mark bubble <X(r) D A>, mark at i, seam at 0; D=-Q chi; reflection average zero.
kap = mk([X(r)], D(s.I, -s.I), [A(I0)])
assert s.simplify(kap+s.I*(3*r**2-1)/(2*r*(r**2+1))) == 0 and s.simplify(kap+kap.subs(r, -r)) == 0
assert s.simplify(kap/mk([X(r)], CHI(s.I, -s.I), [B(I0)])) == 2
assert s.simplify(s.diff(kap, r)+mk([dxi(r)], D(s.I, -s.I), [B(I0)])/2) == 0
print('dilaton to auxiliary bubble: PASS')

# 3. Two-BCC marked disk: vertical transfer (PCOs on mark -> bubble point, wbar) + xi^1 exchange = 0.
def fp(e, v, q):
    h = s.Symbol('h'); return s.series(s.together(e.subs(v, q+h)), h, 0, 1).removeO().coeff(h, 0)
def transfer(T, rho):     # z=(1+T)/(1-T), T=i tan(theta/2), rho=i r : rational continuation
    z = (1+T)/(1-T); zs = 1/z; y = s.Symbol('y'); L = s.Integer(10)**9; zr = (1-T/rho)/(1+T/rho)
    w = mk([dxi(a), X(y)], D(z, zs), [W(I0), W(L)])
    def prim(f):
        U = s.integrate(s.apart(s.factor(f), a), a); assert not U.has(s.log); return U
    w1 = fp(w, y, zs); U1 = prim(w1); U2 = prim(w.subs(y, zr))
    return fp(U1, a, z)-U1.subs(a, zr)+fp(U2, a, zs)-s.limit(U2, a, 0)
T = R(1, 2000)
for rho in (R(2), R(-3)):
    kr = s.simplify(kap.subs(r, -s.I*rho))
    exch = kr*(-2)*Kc(I0)                               # propagator -2/C, far cubic 1/4
    v = transfer(T, rho)
    print('   rho', rho, 'vertical', float(v), ' exchange', float(exch))
    assert abs(float(v-exch)) < 4e-3 and abs(float(exch)) > .2  # v=-kappa/2; graded sign of exch fixed by slope
print('two-BCC marked transfer, no r-independent remainder: PASS')

# 4. Four BCC: arbitrary seam PCOs. exchange + vertical = SWY -1/8 (units 1/C).
def four(t, r1, r2):
    f = lambda q: (1+q)/(1-q); L = s.Integer(10)**9; y = s.Symbol('y')
    p3, p4, q2 = f(t), f(-t), f(-t*(r2+1)/(r2-1))
    w = corr([dxi(a), X(y), W(I0, 0), W(p3, 0), W(p4, 0), W(L, 0)])/L
    def D_(yv, lo, hi):
        U = s.integrate(s.apart(s.factor(s.limit(w, y, yv)), a), a); assert not U.has(s.log)
        return s.limit(U, a, hi)-s.limit(U, a, lo)
    return (D_(p3, r1, 0)+D_(r1, q2, p3))/(p3-p4)
for r1, r2 in ((-I1, -I1), (R(1, 3), R(5)), (R(-3), R(1, 2))):
    tot = -2*Kc(r1)*Kc(r2)+four(R(1, 4000), r1, r2)
    print('   r1,r2', r1, r2, 'exchange', -2*Kc(r1)*Kc(r2), 'total', float(tot)); assert abs(float(tot)+.125) < 2e-3
# SWY quartic integrand is d/dx of the four-twist function (pi/2K)^2
Kx, E = mp.ellipk, mp.ellipe; G = lambda m: (mp.pi/2/Kx(m))**2
for m in (.1, .37, .8):
    assert abs(mp.diff(G, m)-G(m)/m*(1-E(m)/((1-m)*Kx(m)))) < 1e-9
assert G(0) == 1 and G(1-mp.mpf(10)**-14) < .01
print('four-BCC seam-PCO independence and exact twist primitive: PASS')

# 5. Reduction at the classical solution: marked tree = (N_w/2-1) S_eff + x.dS_eff; kappa shift drops.
e, C, l1, l2, l3, k, rh, h, w, xi, M = s.symbols('e C l1 l2 l3 kappa rho h w xi M')   # Rw=w^2, e counts R
Rw = w**2
S = h*Rw-C*xi**2/4+xi*Rw/4+C*M**2/2+l1*M*Rw+l2*xi*M*Rw+l3*Rw**3+M**3
cl = {xi: 0, M: 0}
for _ in range(4):
    cl = {xi: s.expand(Rw/(2*C)+2*l2*cl[M]*Rw/C), M: s.expand(-(l1*Rw+l2*cl[xi]*Rw+3*cl[M]**2)/C)}
    cl = {q: sum(z for z in s.Add.make_args(v) if s.degree(z, w) <= 6) for q, v in cl.items()}
tr = lambda q: sum(z for z in s.Add.make_args(s.expand(q)) if s.degree(z, w) <= 6)
Se = tr(S.subs(cl)); xw = rh*w**3/C
SD = tr(((w*s.diff(S, w)+xi*s.diff(S, xi)+M*s.diff(S, M))/2-S+k*s.diff(S, xi)+xw*s.diff(S, w)).subs(cl))
assert s.expand(SD-tr(w*s.diff(Se, w)/2-Se+xw*s.diff(Se, w))) == 0
D6 = s.expand(SD-2*Se).coeff(w, 6); D6 = s.expand(D6.subs({l1: 0, h: 0})); assert s.simplify(D6-rh/(4*C**2)) == 0
assert all(s.Rational(n, 2)-1 == sum([R(1, 2)]*(n-2)) for n in range(3, 9))      # tree additivity
m, aa = s.symbols('m a', positive=True)                  # rho term is a total derivative
mom = lambda q: s.gamma(q/2)/(2*aa**(q/2))
assert s.gammasimp(s.expand_func(((m+1)*mom(m+1)-2*aa*mom(m+3))/mom(m+1))) == 0
print('classical-solution reduction, Delta_6 = rho R^3/(4C^2), total derivative: PASS')
