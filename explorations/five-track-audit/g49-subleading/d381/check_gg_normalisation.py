"""Absolute two-graviton check in Sen's alpha'=1 units. Requires SymPy."""
from functools import lru_cache, reduce
from itertools import combinations

import sympy as s

# Orthonormal ten-dimensional Euclidean Clifford representation.
X = s.Matrix([[0, 1], [1, 0]])
Y = s.Matrix([[0, -s.I], [s.I, 0]])
Z = s.diag(1, -1)
I = s.eye(2)
gam = [s.kronecker_product(*([Z]*j + [u] + [I]*(4-j)))
       for j in range(5) for u in (X,Y)]
C = reduce(lambda a,b: a*b, gam[::2])
assert all(C*g == (C*g).T for g in gam)
assert all(g*g == s.eye(32) for g in gam)
assert all(g*f == -f*g for g,f in combinations(gam,2))
basis = [i for i in range(32)
         if (i//8).bit_count()%2 == 0 and (i%8).bit_count()%2 == 0]
assert len(basis) == 8


@lru_cache(None)
def bilinear(r,m,t):
    """(Gamma^{rmt})_{ba} theta_a theta_b with a,b restricted to common modes."""
    if len({r,m,t}) < 3:
        return {}
    A = (C*gam[r]*gam[m]*gam[t]).extract(basis,basis)
    assert A == -A.T
    return {(1<<i)+(1<<j): 2*A[j,i] for i,j in combinations(range(8),2) if A[j,i]}


def wedge(a,b):
    result = {}
    for i,x in a.items():
        for j,y in b.items():
            if i & j:
                continue
            sign = (-1)**sum((i>>(l+1)).bit_count() for l in range(8) if j>>l & 1)
            result[i+j] = result.get(i+j,0) + x*y*sign
    return {k:s.expand(v) for k,v in result.items() if s.expand(v) != 0}


def grav(ks,ep):
    """The four-form in Sen (6.22) including the 1/4! from (6.1)."""
    terms = {}
    for (m,n),e in ep.items():
        for r,u in ks.items():
            for v,w in ks.items():
                for t in range(10):
                    pair = wedge(bilinear(r,m,t), bilinear(v,n,t))
                    for p,c in pair.items():
                        terms[p] = terms.get(p,0) + u*w*e*c
    return {k:s.expand(v/24) for k,v in terms.items() if s.expand(v) != 0}


pols = [{(1,1):1, (2,2):-1}, {(2,2):1, (3,3):-1}]
pols += [{(i,j):1, (j,i):1} for i,j in combinations([1,2,3],2)]
# Independent normal directions span a plane. Check all angles symbolically.
a,b = s.symbols("a b")
first = [grav({0:s.I,4:1}, pol) for pol in pols]
second = [grav({0:-s.I,4:a,5:b}, pol) for pol in pols]
for i,pol in enumerate(pols):
    for j,rho in enumerate(pols):
        trace = sum(v*rho.get((n,m),0) for (m,n),v in pol.items())
        top = wedge(first[i],second[j])
        assert set(top).issubset({255})
        remainder = s.rem(top.get(255,0)-16*trace, a*a+b*b-1, b)
        assert s.expand(remainder) == 0

# Collect magnitudes only. The two-pure-disk source precedes the light integral.
pi = s.pi
y, k, kappa, sigma, m = s.symbols("y k kappa sigma m", positive=True)
T = 2*pi*y
T3 = y/(2*pi)**3
sen = y**(-s.Rational(7,2))*2**(-s.Integer(18))*pi**(-26)
swy = y**(-s.Rational(7,2))*2**6*pi**(-10)
factor = 1/((2*pi)**4*2**2)
assert s.simplify((sen/swy)**s.Rational(1,4) - factor) == 0
disk = factor*pi**4*kappa*T/2
assert s.simplify(disk-kappa*T/128) == 0
measure = 16/(pi**4*y**2*k**2)*sigma
inst = measure*(k*disk)**2*16
tree = T3*kappa**2*4*pi**2/48
assert s.simplify(inst-sigma*kappa**2/(16*pi**2)) == 0
assert s.simplify(inst/tree-2*pi*sigma/(2*s.zeta(2)*y)) == 0
# m_k is the unknown centred normalisation relative to charge one before sources.
assert s.solve((m*(k*disk)**2*16)*16/(pi**4*y**2)-inst,m) == [sigma/k**2]
print("PASS: all 25 tangent spin-two matrix elements at generic angle, normalisations and charge powers.")

