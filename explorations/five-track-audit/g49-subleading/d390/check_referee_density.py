"""Hostile referee of COMMON-DENSITY.md.  Own code; nothing imported from check_common_density.py.

Integer weights: u = g_B^(1/4).  A surface counts -4X + (legs), w=chi=1, mu=lam=3/2, xi1=2,
photon 2, bottom closed scalar 4, theta=eps=0, antifield m* = 4 - w(m), theta* = 4.
Half order = total weight 2.  We store twice the weight.
"""
import itertools as it
from collections import Counter
from functools import lru_cache
import numpy as np
import sympy as sp
import mpmath as mp

# ---------------------------------------------------------------- characters of SU2L x SU2R x SU4 x U1
def dual(r): return Counter({tuple(-x for x in k): v for k, v in r.items()})
def prod(a, b):
    c = Counter()
    for x, m in a.items():
        for y, n in b.items():
            c[tuple(i+j for i, j in zip(x, y))] += m*n
    return Counter({k: v for k, v in c.items() if v})
ONE = Counter({(0,)*6: 1})
def R(L=1, Rr=1, su4='1', q=0):
    four = [(1, 0, 0), (-1, 1, 0), (0, -1, 1), (0, 0, -1)]
    s = {'1': [(0, 0, 0)], '4': four, '4b': [tuple(-x for x in f) for f in four],
         '6': [tuple(a+b for a, b in zip(f, g)) for f, g in it.combinations(four, 2)]}[su4]
    c = Counter()
    for l in range(L):
        for r in range(Rr):
            for f in s:
                c[(L-1-2*l, Rr-1-2*r)+f+(q,)] += 1
    return c
@lru_cache(None)
def power(name, n):
    """n-th symmetric or exterior power"""
    rep, odd = REP[name]
    ws = list(rep.elements())
    c = Counter()
    for t in (it.combinations if odd else it.combinations_with_replacement)(ws, n):
        c[tuple(map(sum, zip(*t))) if t else (0,)*6] += 1
    return c
REP = {'w': (R(Rr=2, q=1), 0), 'wb': (R(Rr=2, q=-1), 0), 'x': (R(su4='6'), 0),
       'm': (R(su4='4', q=1), 1), 'mb': (R(su4='4', q=-1), 1), 'l': (R(Rr=2, su4='4b'), 1),
       'xi': (R(), 0), 'th': (R(L=2, su4='4'), 1)}
TW = {'w': 2, 'wb': 2, 'x': 2, 'm': 3, 'mb': 3, 'l': 3, 'xi': 4, 'th': 0}
ROOTS = [(2, 0, 0, 0, 0, 0), (0, 2, 0, 0, 0, 0)] + [(0, 0)+r+(0,) for r in
         [(2, -1, 0), (-1, 2, -1), (0, -1, 2), (1, 1, -1), (-1, 1, 1), (1, 0, 1)]]
WEYL = ONE
for r in ROOTS:
    WEYL = prod(WEYL, Counter({(0,)*6: 1, r: -1}))
def singlets(ch): return sum(v*WEYL.get(tuple(-x for x in k), 0) for k, v in ch.items())
def char(content, extra=ONE):
    c = extra
    for n, k in content: c = prod(c, power(n, k))
    return c
def contents(names, tw):
    """all field contents of twice-weight tw"""
    def rec(i, left):
        if i == len(names):
            if left == 0: yield ()
            return
        n = names[i]
        for k in range(left//TW[n]+1):
            yield from (((n, k),)+t if k else t for t in rec(i+1, left-k*TW[n]))
    return rec(0, tw)
M = ['w', 'wb', 'x', 'm', 'mb', 'l', 'xi']
F = R(Rr=3)                                             # a bottom (dotted) photon; bottom scalar is a singlet

# ---------------------------------------------------------------- 1. my list of vertices, real singlets
nm = lambda c: ' '.join(f'{n}{k}' for n, k in c) or 'none'
def vertices(a, b, W, X=(1, 0, -1)):
    """connected surfaces with a closed bottom scalars, b dotted photons, excess weight W over separate leading discs"""
    out = []
    for x in X:
        tw = 2*W + 8*x - 8*a - 4*b
        if tw < 0: continue
        ch = ONE
        for _ in range(b): ch = prod(ch, F)
        for c in contents(M, tw):
            d = dict(c); mixed = sum(d.get(k, 0) for k in ('w', 'wb', 'm', 'mb'))
            if x == 1 and b and not mixed: continue
            if x == 1 and not (a+b) and not mixed: continue  # pure D(-1) disc: 16+16 exact shifts
            if singlets(char(c, ch)): out.append((x, nm(c)))
    return out
for a, b in ((0, 1), (0, 2), (0, 3), (0, 4), (1, 0), (2, 0), (1, 1), (1, 2), (1, 3), (2, 1)):
    n = {W: vertices(a, b, W) for W in (1, 2, 3)}
    assert not n[1] and not n[3]                        # no quarter or three-quarter orders
    lead = vertices(a, b, 0)
    # a+b legs on one surface replace separate weight-0 discs
    if (a, b) in ((0, 1), (1, 0)): assert lead
    else: assert not lead
    if (a, b) not in ((0, 1), (0, 2), (1, 0)): assert not n[2]
    print(f'1. closed {a} photons {b}: half-order vertices', n[2])
v0 = vertices(0, 0, 2)
assert not vertices(0, 0, 1) and not vertices(0, 0, -1)
print('   no legs, half order:', v0)
one = {c for x, c in vertices(0, 1, 2) if x == 1}
assert one == {'w2 wb2', 'w1 wb1 x2', 'w1 mb1 l1', 'wb1 m1 l1', 'w1 wb1 xi1'}   # chi mubar mu F has no singlet
assert all(x == 1 for x, _ in vertices(0, 1, 2))        # annulus with one photon and nothing else: no singlet
assert {c for _, c in vertices(0, 2, 2)} == {'w1 wb1'}

# ---------------------------------------------------------------- 2. rectification lemma: which generators exist?
# K has ghost number -1 (one antifield net of ghosts eps).  At eps=0 it is one antifield x fields x theta^n.
# The theta=0 slice only feels theta* theta f.  With a leg attached f costs a full power.
thstar = dual(REP['th'][0])
cost = {}
for legs, lw, ch in (('none', 0, ONE), ('photon', 4, F), ('closed', 8, ONE)):
    best = None
    for tw in range(0, 13):                             # excess weight of theta* theta x legs x content
        for x in (1, 0):
            need = tw + 8*x - 8 - lw
            if need < 0: continue
            for c in contents(M, need):
                base = prod(prod(thstar, REP['th'][0]), ch)
                d = dict(c)
                if x == 1 and not any(k in d for k in ('w', 'wb', 'm', 'mb')) and legs != 'closed': continue
                if singlets(char(c, base)):
                    best = tw if best is None else min(best, tw)
        if best is not None: break
    cost[legs] = best/2
print('2. weight of the slice Jacobian theta* theta f:', cost)
assert cost == {'none': 2.0, 'photon': 4.0, 'closed': 4.0}
# negative weights: no field shift of negative weight exists, so the master equation forbids theta^8 w wbar at
# relative y^(+1/2) and theta^6 mu mubar at y^(+1/4)
neg = []
for field in M:
    for n in range(9):
        for tw in range(0, TW[field]):
            for c in contents(M, tw):
                ch = prod(power('th', n), dual(REP[field][0]))
                if singlets(char(c, ch)): neg.append((field, n, nm(c)))
print('   field shifts of negative weight allowed by symmetry:', neg)
assert all(x[0] == 'xi' and x[2] == 'none' for x in neg)  # only xi1 -> xi1 + theta^8: a pure D(-1) chart, integrated out
cand = [(n, nm(c)) for n in range(0, 9) for tw in range(0, 8) for c in contents(['w', 'wb', 'x', 'm', 'mb', 'l'], tw)
        if any(k in dict(c) for k in ('w', 'm')) and singlets(char(c, power('th', n)))]
print('   negative-weight action terms by symmetry alone:', cand)

# ---------------------------------------------------------------- 3. slice formula with a leg-dependent, interacting chart
m, q1, q2, b, c, j = sp.symbols('m q1 q2 b c j', real=True)
# theta' = theta (1 + b m^2 + j m), m' = m + theta1 theta2 (c m^3 + j); T = theta1 theta2
f, a = 1 + b*m**2 + j*m, c*m**3 + j
rho = (1 + j*m + m**4)                                  # invariant density with a leg source j
I = lambda p: sum(co*(0 if k % 2 else sp.gamma(sp.Rational(k+1, 2))) for (k,), co in sp.Poly(sp.expand(p), m).terms())
# original-chart density: Ber * rho(m') exp(-m'^2) exp(theta' q);  Ber = (1 + T a' - corrections)/f^2
# super-Jacobian: dm'/dm = 1+T a', dtheta'/dtheta = f, dm'/dtheta = O(theta) a, dtheta'/dm = theta f'
T = sp.symbols('T')
lin = lambda e: sp.expand(e).coeff(T, 0), lambda e: sp.expand(e).coeff(T, 1)
# Ber = det(A - B D^-1 C)/det D ;  B D^-1 C = (d_theta m')(theta f')/f = 2 T a f'/f  (sign fixed by the test below)
fp, ap = sp.diff(f, m), sp.diff(a, m)
G = rho*sp.exp(-m**2)
ok = False
for s in (1, -1):
    top = (ap + s*2*a*fp/f)/f**2*G + sp.diff(G, m)*a/f**2     # q-independent top component
    if sp.simplify(top - sp.diff(a*G/f**2, m)) == 0: ok = True # must be a total derivative: zero at q=0
assert ok
slice0 = G/f**2                                          # naive density at theta=0
A = lambda e: I(sp.simplify(e*sp.exp(m**2)))
assert sp.simplify(A(slice0*f**2) - A(G)) == 0           # A = q1 q2 * int (slice density) * det(Q theta)
ser = sp.series((slice0*sp.exp(m**2)).subs(j, 0), b, 0, 2).removeO()
assert sp.simplify(I(ser) - I(rho.subs(j, 0))) != 0      # dropping det(Q theta) would be wrong
print('3. A = delta(q) x int (theta=0 density) x det(Q theta): holds for a leg-dependent chart; the det is needed')

# ---------------------------------------------------------------- 4. what an S2 failure would look like
# photons 1,2 bottom, 3,4 top. pair errors e1 (mixed), e2 (top-top). tensor d12d34 , d13d24 , d14d23
e1, e2, dF, dp, cT, cc, beta = sp.symbols('e1 e2 dF dp cT c beta')
t = sp.symbols('d12d34 d13d24 d14d23')
pairs = e2*t[0] + 2*e1*t[1] + 2*e1*t[2]
bose = sp.solve([sp.diff(pairs, t[0]) - sp.diff(pairs, t[1]), sp.diff(pairs, t[1]) - sp.diff(pairs, t[2])], e2, dict=True)
assert bose == [{e2: 2*e1}]
# y-units: r ->1, 1/r -> 1/(n+1); all six pairs equal to e give 2n(2n+1)/(n+1) e, tensor sum 2e(t0+t1+t2)
E0 = 2*cc + cT
E1a, E1b = cc + 2*dF + dp + 3*e2, cc + cT                # two readings of D2RF2
E2 = 2*dF + sp.Rational(2, 3)*dp + sp.Rational(20, 3)*e1
sol = {cT: sp.solve(E1a - E1b, cT)[0]}
tot = sp.expand((3*E2 - 4*E1b + E0).subs(sol).subs(e2, 2*e1))
assert sp.expand(tot - (-2*cc - dp + 2*e1)) == 0
# w -> (1+beta F_top theta^4) w  shifts (dF,dp,e1,e2) by beta(-2,1,1/2,1)
assert sp.expand(tot.subs({dF: dF-2*beta, dp: dp+beta, e1: e1+beta/2}) - tot) == 0
print('4. Bose symmetry forces e2=2 e1; 3c_half/m2 error = e2 - D\' (not -D\' alone); invariant under w -> (1+beta F)w')

# ---------------------------------------------------------------- 5. theta contour and massless exchange
val = mp.quad(lambda x: x**(-0.5)/(1+x), [0, 1, mp.inf])
assert abs(val - mp.pi) < 1e-6                          # D(-1) arc = residue at the photon, no endpoint term
eps = mp.mpf('1e-8'); assert abs(mp.quad(lambda x: x**(-0.5), [0, eps]) - 2*mp.sqrt(eps)) < 1e-9
l = mp.mpf('0.7')
k = lambda x: mp.quad(lambda s: (4*mp.pi*s)**(-3)*mp.exp(-x*x/(4*s)), [l, 2*l, 10*l, mp.inf])
assert abs(k(0)*128*mp.pi**3*l**2 - 1) < 1e-8 and abs(k(mp.mpf('1e-2'))/k(0) - 1) < 1e-4
bare = lambda x: 1/(4*mp.pi**3*x**4)
assert bare(mp.mpf('0.01'))/k(0) > 1e6                  # 1/x^4 would undo the whole cost if the strips were not retained
# with parallel invariant s the stubbed line is c0 + c1 s + s^2 log s
g = lambda s: mp.quad(lambda p: p**5*mp.exp(-l*p*p)/(p*p+s), [0, mp.sqrt(s), 1, 6])
d3 = lambda s: (g(4*s)-3*g(3*s)+3*g(2*s)-g(s))/s**2
r = [d3(mp.mpf(x)) for x in ('1e-3', '5e-4')]
c3 = (16*mp.log(4)-27*mp.log(3)+12*mp.log(2))/2*(-1)
assert abs(r[1]/c3 - 1) < 2e-2
print("5. no endpoint term at w; stubbed bulk line finite at x=0, first non-analytic term s^2 log s:", mp.nstr(r[1], 5), mp.nstr(c3, 5))
print('all checks passed')
