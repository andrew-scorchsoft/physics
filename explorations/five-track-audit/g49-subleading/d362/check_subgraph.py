#!/usr/bin/env python3
"""Exact algebra checks for the local six-field / quartic D-term bounds."""
from fractions import Fraction as F
from itertools import combinations, permutations
from collections import defaultdict
import sympy as S

# Exterior algebra on all 4 eta's per leg, ordered leg, I, a.
def add(*ps):
    c=defaultdict(lambda:0)
    for p in ps:
        for k,v in p.items():c[k]+=v
    return {k:S.expand(v) for k,v in c.items() if S.expand(v)!=0}
def scale(p,c):return {k:S.expand(v*c) for k,v in p.items() if v*c!=0}
def sign(a,b):
    return (-1)**sum((a>>(i+1)).bit_count() for i in range(24) if b>>i&1)
def mul(a,b):
    d=defaultdict(lambda:0)
    for i,x in a.items():
        for j,y in b.items():
            if not i&j:d[i|j]+=sign(i,j)*x*y
    return {k:S.expand(v) for k,v in d.items() if S.expand(v)!=0}
def der(a,i):
    b=1<<i
    return {k^b:(-1)**((k&(b-1)).bit_count())*v for k,v in a.items() if k&b}
def pmat(a,b):return a*b.T-b*a.T
def pf(P):return S.expand(P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2])
def top(i):return 15<<(4*i)
def D8(poly,cols,legs):
    for I in range(2):
        for A in range(4):
            poly=add(*[scale(der(poly,4*i+2*I+a),(1 if a else -1)*cols[i][1-a][A]) for i in legs for a in range(2)])
    return poly

def lam(a):return S.Matrix([a[0],a[1],0,0])
def til(b):return S.Matrix([0,0,b[0],b[1]])
ch=[(1,0),(0,1),(1,1),(1,-1)]
ant=[(-3,-3),(1,-1),(1,2),(2,1)]
cols0=[(lam(a),til(b)) for a,b in zip(ch,ant)]
P0=[pmat(*c) for c in cols0]
assert sum(P0,S.zeros(4))==S.zeros(4)
sij=lambda i,j:pf(P0[i]+P0[j])
# Γ top-pair Qbar8 yields invariant square in each pair, independently of others.
for i,j in combinations(range(4),2):
    assert D8({top(i)|top(j):1},cols0,range(4))=={0:sij(i,j)**2}
sumS=sum(sij(i,j)**2 for i,j in combinations(range(4),2))
assert sumS==2*sum(sij(0,i)**2 for i in range(1,4))
# Bare p8 six D-term forward trace is double ext seed; nonzero.
assert D8({top(i)|top(j):2 for i,j in combinations(range(4),2)},cols0,range(4))=={0:2*sumS}
assert sumS!=0
print('Quartic D-term derivative identity and bare sextic p8 forward trace:',2*sumS)

# For a six-point plumbing residue, quartic F-term multiplier = sum of
# within-triplet pair-squares (or cubes); complementary 4th pairs duplicate.
# Check explicit conserved left/right fourpoint configuration.
for r in (0,1):
    for L in combinations(range(4),3):
        D=D8({top(i)|top(j):sij(i,j)**r for i,j in combinations(L,2)},cols0,range(4))
        if not D: D={0:0}
        assert D=={0:sum(sij(i,j)**(r+2) for i,j in combinations(L,2))}
        assert 2*D[0]==sum(sij(i,j)**(r+2) for i,j in combinations(range(4),2))
print('Both quartic CT prepotential residue normalizations pass.')

# Forward chart lambda6=(-lambda50,lambda51), eta60=eta50, eta61=-eta51.
# Verify derivative tangent chain rule on all individual eta generators.
hard=(S.Matrix([2,1,3,0]),S.Matrix([1,-1,2,4]))
cols=cols0+[hard,(-hard[0],hard[1])]
P=[pmat(*c) for c in cols]
assert P[4]+P[5]==S.zeros(4)
def restrict(poly):
    out={}
    for key,v in poly.items():
        a={0:v}
        for j in range(24):
            if not key>>j&1:continue
            k=j if j<20 else j-4
            a=mul(a,{1<<k:(-1 if j>=20 and j%2 else 1)})
        out=add(out,a)
    return out
for A in range(4):
    for I in (0,1):
        for j in range(24):
            a={1<<j:1}
            lhs=restrict(add(*[scale(der(a,4*i+2*I+k),(1 if k else -1)*cols[i][1-k][A]) for i in range(6) for k in range(2)]))
            rhs=add(*[scale(der(restrict(a),4*i+2*I+k),(1 if k else -1)*cols[i][1-k][A]) for i in range(5) for k in range(2)])
            assert lhs==rhs
print('Forward-restricted conjugate supercharge is tangent (192 exact checks).')

# Construct the one-hard triplet B coefficients directly from determinants;
# t=sqrt(rho) scaling external momenta. Every nonzero coefficient >= t².
# The term can use either hard member; restrict then check the claimed valuation.
q=S.symbols('t',positive=True)
cs=[(q*v[0],q*v[1]) for v in cols0]+cols[4:]
Ps=[pmat(*c) for c in cs]
def B(L,I):
    d={}
    for (i,a),(j,b) in combinations([(i,a) for i in L for a in range(2)],2):
        c=sum(S.Matrix.hstack(cs[k][0],cs[k][1],cs[i][a],cs[j][b]).det() for k in L)
        c=S.expand(c)
        if c:d[(1<<(4*i+2*I+a))|(1<<(4*j+2*I+b))]=c
    return d
def val(v):
    return min(x[0][0] for x in S.Poly(v,q).terms()) if v else math.inf
import math
n=0
for L in combinations(range(6),3):
    if len(set(L)&{4,5})!=1:continue
    den=pf(sum((Ps[i] for i in L),S.zeros(4)))
    if val(den)!=2:continue
    b1,b2=B(L,0),B(L,1)
    assert all(val(v)>=2 for v in b1.values())
    assert all(val(v)>=2 for v in b2.values())
    H=mul(b1,b2)
    other=[i for i in range(6) if i not in L]
    for r in (0,1):
        G=add(*[{top(i)|top(j):pf(Ps[i]+Ps[j])**r} for sub in [L,other] for i,j in combinations(sub,2)])
        term=restrict(mul(H,G))
        traced={k&~top(4):v for k,v in term.items() if k&top(4)==top(4)}
        ext=D8(traced,cs,range(4))
        assert all(val(v)>=12 for v in ext.values())
        # Dividing by den(t^2) and multiplying delta8Q_ext(t^8):
        # >= t^18 = rho^9, cannot affect rho^8.
        assert all(val(v)-val(den)+8>=18 for v in ext.values())
        n+=1
assert n>=12
print('One-hard triplet full forward Grassmann trace/derivative valuations pass:',n)

# Generic linear field redefinition: each internal propagator receives inverse
# quadratic dressing and ends each receive A. The exact factor is identity.
K,c,e=S.symbols('K c e')
for j in range(1,4):
    A=1+e*c*K**j
    assert S.cancel(A*(1/(K*A**2))*A-1/K)==0
    assert S.limit(A,K,0)==1
print('Inverse-propagator field redefinition cancellation and canonical LSZ pass.')
