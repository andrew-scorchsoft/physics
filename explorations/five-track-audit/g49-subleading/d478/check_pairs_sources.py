"""Exact equivariant pair identities, graded boundaries and auxiliary Gaussian source moments."""
from fractions import Fraction as F
from math import factorial
import itertools as it
import random
import sympy as S
# Independent finite monomial superalgebra for all actual centred pairs.
# (boson-first or odd-first, charge); five neutral boson-first, three neutral odd-first,
# four charged boson-first, four charged odd-first; phi inert.
pairs=[(0,0)]*5+[(1,0)]*3+[(0,q) for q in (1,1,-1,-1)]+[(1,q) for q in (1,1,-1,-1)]
par=[0];chg=[0]; wt=[2]
for first,q in pairs:
    par.extend((first,1-first));chg.extend((q,q));wt.extend((3 if first else 2,4 if first else 3))
nv=len(par)
zero=(0,)*nv
def v(i):
    a=list(zero);a[i]=1;return tuple(a)
def poly_add(P,m,k):
    if k:
        P[m]=P.get(m,0)+k
        if not P[m]:del P[m]
def mmul(a,b):
    if any(par[i] and a[i]+b[i]>1 for i in range(nv)):return zero,0
    sign=(-1)**sum(a[i]*b[j] for i in range(nv) for j in range(i) if par[i] and par[j])
    return tuple(x+y for x,y in zip(a,b)),sign
def deriv(m,i):
    if m[i]==0:return zero,0
    a=list(m);a[i]-=1
    return tuple(a),m[i]*((-1)**sum(par[j]*m[j] for j in range(i)) if par[i] else 1)
Q={};K={}
for j,(first,q) in enumerate(pairs):
    i=1+2*j
    Q[i]=(v(i+1),1)
    if q:Q[i+1]=(mmul(v(0),v(i))[0],q)
    K[i+1]=(v(i),1)
def apply(op,P):
    out={}
    for m,k in P.items():
        for i,(w,a) in op.items():
            p,b=deriv(m,i)
            if b:
                z,s=mmul(w,p);poly_add(out,z,k*a*b*s)
    return out
rng=random.Random(478)
tests=set(v(i) for i in range(nv))
# Exact weighted monomials through disk weight6 (doubled weight 12).
for _ in range(1800):
    a=zero
    for _ in range(rng.randint(1,6)):
        b,s=mmul(a,v(rng.randrange(nv)))
        if s and sum(x*y for x,y in zip(b,wt))<=12:a=b
    tests.add(a)
for m in tests:
    P={m:1}; qq=apply(Q,apply(Q,P)); charge=sum(a*b for a,b in zip(chg,m))
    target={}
    if charge:target[mmul(v(0),m)[0]]=charge
    assert qq==target
    out=apply(Q,apply(K,P))
    for w,c in apply(K,apply(Q,P)).items():poly_add(out,w,c)
    n=sum(m[1:]);assert out==({m:n} if n else {})
    # Pair ideal and integer degree are preserved, including charged odd-first auxiliaries.
    for op,delta in ((Q,1),(K,-1)):
        for w in apply(op,P):
            assert sum(w[1:])==sum(m[1:])
            assert sum(a*b for a,b in zip(chg,w))==charge
            assert sum(a*b for a,b in zip(w,wt))==sum(a*b for a,b in zip(m,wt))+delta
            if sum(m[1+2*8:]):assert sum(w[1+2*8:])
# Finite primitive radial ledger: total weighted degree7 before normalized aux contractions.
checks=0
for p,d,a,b in it.product(range(8),range(8),range(9),range(9)):
    if 2*(p+d)+3*(a+b)>14:continue
    if b>a or (a-b)%2:continue
    E=F(d-p)+F(3*a-b,2)
    weight=F(p+d)+F(3*(a+b),2)
    assert E==weight-2*(p+b)
    # CP-neutral nonzero charged field count even. Aux contractions (minimum weight loss4)
    # or explicit inert F (minimum loss2) yield strict decay even when p+b=0.
    if weight==7 and p+b>0 and (p+b)%2==0:assert E-7<=-4
    if weight<=3:assert E-7<=-4
    if weight<=5:assert E-7<=-2
    checks+=1
print("actual pair homotopy/charge/weight/ideal checks:",len(tests),"; primitive ledger:",checks)
# Three-dimensional conditional auxiliary Gaussian radial moments.
t,v,g,u,c,m=S.symbols("t v g u c m",positive=True)
MG=(1-2*v*t)**(-S.Rational(3,2))*S.exp(-t*g**2*u**2/(1-2*v*t))
mom=[S.simplify(S.diff(MG,t,n).subs(t,0)) for n in range(6)]
assert mom[0]==1
assert S.expand(mom[1]-(3*v-g**2*u**2))==0
assert S.expand(mom[2]-(15*v**2-10*v*g**2*u**2+g**4*u**4))==0
for n,p in enumerate(mom):assert S.Poly(p,u).LC()==(-g**2)**n
# Literal imaginary SWY W source: conditional mean igW, full W Gaussian cov 1/(2c).
# g²=2cv makes H covariance zero, all positive H moments vanish.
J=S.symbols("J")
full_mgf=S.exp(v*J**2/2-g**2*J**2/(4*c))
assert S.simplify(full_mgf.subs(g**2,2*c*v))==1
# f=H² example, reduced bare moment ratio at each integer even radial mark.
for n in range(7):
    up2=(n+S.Rational(3,2))/c
    assert S.simplify(3*v-2*c*v*up2)==-2*n*v
H,z=S.symbols("H z")
gauss=S.exp(v*J**2/2+z*J)
assert S.simplify(S.diff(gauss,J,2)/gauss-(v+(z+v*J)**2))==0
print("auxiliary radial triangular moments, full H-null moments and exact Wick/source counterexample passed")
