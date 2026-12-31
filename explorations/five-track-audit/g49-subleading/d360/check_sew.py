"""D360. Exact rational checks for SEW.md. No on-shell amplitude library."""
from collections import Counter
from itertools import combinations, product
from random import Random
import sympy as sp


def kind(t):
    n = sum(i < 4 for i in t)
    if n == 3:
        return "E"
    if n == 2:
        return "D"
    if {4, 5} <= t or {6, 7} <= t:
        return "L" if n else "R"
    return "Q"


def pair(a, b):
    return a * b.T - b * a.T


def momentum(l):
    return pair(*l)


def pf(p):
    return p[0, 1]*p[2, 3] - p[0, 2]*p[1, 3] + p[0, 3]*p[1, 2]


def dot(p, q):
    return pf(p+q)-pf(p)-pf(q)


def minor(v):
    return sp.Matrix.hstack(*v).det()


def total(p):
    return sum(p, sp.zeros(4))


def minus(l):
    return (-l[0], l[1])


e, f, g, h = sp.eye(4).columnspace()
ext = [(e,g), (f,h), (e+f,-(g+h)/2), (e-f,-(g-h)/2)]
ks = list(map(momentum, ext))
assert total(ks).is_zero_matrix
assert minor([ext[i][i//2] for i in range(4)])**2 == sp.Rational(1,4)
rng = Random(360)


def sample():
    return sp.Matrix([rng.randint(-100,100) for _ in range(4)])


triples = list(map(frozenset, combinations(range(8), 3)))
compatible = [(a, b) for a,b in combinations(triples,2) if not a & b]
assert len(compatible) == 280
assert Counter(map(kind,triples)) == dict(E=4,L=8,R=4,D=24,Q=16)
simple = Counter(''.join(sorted([kind(a),kind(b)])) for a,b in compatible
                 if kind(a) in 'DQ' and kind(b) in 'DQ')
assert simple == dict(DD=36,DQ=96,QQ=24)
coalescing = [(a,b) for a,b in compatible if kind(a)==kind(b)=='D'
              and ({4,5} <= a|b or {6,7} <= a|b)]
assert len(coalescing)==12
simple['DD'] -= len(coalescing)
# Graph basis choices times 2! * 2^2 label/orientation choices / |Aut|.
assert simple['DD'] == 3 * 4 * 8 // 4
assert simple['DQ'] == 6 * 4 * 8 // 2
assert simple['QQ'] == 6 * 1 * 8 // 2
assert 24 == 6 * 2 * 8 // 4  # each sextic/quartic bubble and tadpole
assert 16 == 4 * 3 * 8 // 6  # sunset
assert 1 == 1 * 1 * 8 // 8   # double tadpole
# Match each labelled opening, independently of the tree classification.
def opening(a, b):
    return frozenset([frozenset(a), frozenset(b)])


marked = Counter()
for i,j in combinations(range(4),2):
    b,c = sorted(set(range(4))-{i,j})
    for x,y in product([4,5],[6,7]):
        if i==0:  # chain ends carry the unordered external partition
            for u,v in [(x,y),(y,x)]:
                marked[opening([i,j,u],[b,c,v])] += 4//4
        # Ostrich QQ: cut the parallel lines, leaving both spokes.
        for u,v in [(x,y),(y,x)]:
            marked[opening([i,u,v],[j,u^1,v^1])] += sp.Rational(1,2)
        # Ostrich PQ: cut one spoke and either of the two parallel lines.
        for k in [i,j]:
            for u,v in [(x,y),(y,x)]:
                marked[opening([k,u,v],[b,c,u^1])] += 2//2
expected = Counter(opening(a,b) for a,b in compatible
                   if kind(a) in "DQ" and kind(b) in "DQ" and (a,b) not in coalescing)
assert marked==expected and len(marked)==144
print('56 poles, 280 compatible pairs, surviving double residues', dict(simple))


def regulator():
    l, m = (sample(),sample()), (sample(),sample())
    ll = ext+[l,minus(l),m,minus(m)]
    p = list(map(momentum, ll))
    assert total(p).is_zero_matrix
    # Infinitesimal versions of a_i -> a_i+t a_j, b_j -> b_j-t b_i,
    # allowing both determinant-one swaps (a,b) -> (b,-a).
    directions = []
    for i,j in product(range(4), [5,7]):
        for a,b in product(range(2), repeat=2):
            aa,bb = ll[i][1-a],ll[j][b]
            dp = [sp.zeros(4) for _ in p]
            dp[i] = pair(bb,aa)
            dp[j] = -dp[i]
            assert dot(dp[i], p[i]) == dot(dp[j], p[j]) == 0
            directions.append(dp)
    grad = {}
    for t in triples:
        v = total(p[i] for i in t)
        assert (pf(v)==0) == (kind(t) in "ELR")
        if pf(v)==0:
            grad[t] = [dot(v,total(dp[i] for i in t)) for dp in directions]
            assert any(grad[t])
    for a,b in compatible:
        if a in grad and b in grad:
            assert sp.Matrix([grad[a],grad[b]]).rank() == 2
    # Construct two directions with simple primary zeros and distinct
    # ratios for every compatible pair.
    for _ in range(50):
        u,v = (sp.Matrix([rng.randint(-50,50) for _ in directions]) for _ in range(2))
        uv = {t: (u.dot(gr), v.dot(gr)) for t,gr in grad.items()}
        if all(a*b for a,b in uv.values()) and all(
            uv[i][0]*uv[j][1]!=uv[i][1]*uv[j][0] for i,j in compatible
            if i in uv and j in uv):
            break
    else:
        raise AssertionError("no transverse directions")


def qcut():
    # GL(4) preserving k_0, realised by fixing e,g, varying f,h.
    a,b = sample(),sample()
    legs = [(a,b),(e+a,-(g+b)/2),(e-a,-(g-b)/2)]
    x = list(map(momentum, legs))
    assert total(x) == -ks[0]
    u = [pf(t+ks[0]) for t in x]
    assert sum(u)==0 and all(u)
    raw = poles = contact = 0
    for i in range(3):
        j,k = (i+1)%3,(i+2)%3
        # Per-R coefficient of delta^4 times z_i by the remaining minor.
        zi = minor(legs[j]+legs[k])
        assert zi == u[i]
        for h1,h2 in combinations(ks[1:],2):
            s,d = pf(h1+h2),pf(h1+h2-x[i])
            assert d,(a,b,i,ks.index(h1),ks.index(h2))
            # X's top coefficient, independently as two 4x4 minors.
            h1l,h2l = ext[ks.index(h1)],ext[ks.index(h2)]
            top = -minor(legs[i]+h1l)-minor(legs[i]+h2l)
            assert top == d-s
            raw += (zi*top)**2/d
            poles += u[i]**2*s**2/d
        for h1 in [j,k]:
            contact -= pf(x[i]+x[h1])*zi*u[h1]
    assert raw != poles
    assert raw-poles == -contact == 6*sp.prod(u)
    assert raw+contact == poles


def dcut():
    # Four nulls with fixed k1+k2, and an independent forward leg.
    a = sp.Rational(rng.randint(1,8),rng.randint(1,8))
    b = sp.Rational(7,11)
    x,y = (e+a*f,-g-b*(-h+a*g)),(f+b*(e+a*f),-h+a*g)
    quartet = ks[:2]+list(map(momentum,[x,y]))
    assert total(quartet).is_zero_matrix
    z = momentum((sample(),sample()))
    raw = poles = 0
    for h1,h2 in combinations(quartet,2):
        s,d = pf(h1+h2),pf(h1+h2+z)
        assert d and s
        raw += (d-s)**2/d
        poles += s**2/d
    assert raw == poles


for _ in range(3):
    regulator()
for _ in range(10):
    qcut()
    dcut()
print("3 regulator charts, 10 Q and 10 D cuts passed; photon minor squared = 1/4")
# Repeated-edge model: distinct residues add, they are not averaged.
d,r,c,a,b = sp.symbols('d r c a b')
n = (d*a+(d+r)*b+r**4*c)*(1+d)
r1,r2 = n.subs(d,0)/r, -n.subs(d,-r)/r
assert sp.limit(r1+r2,r,0) == sp.diff(n.subs(r,0),d).subs(d,0) == a+b
print('Coalescing poles retain the derivative term')
