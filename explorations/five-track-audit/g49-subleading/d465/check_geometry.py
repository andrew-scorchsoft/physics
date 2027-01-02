"""Exact finite ghost occupation and endpoint-chain homotopy fixtures.
No physical worldsheet coefficient or arbitrary geometric path is computed."""
from math import factorial
from fractions import Fraction as F
from itertools import product
from collections import defaultdict

# Canonical R dual zero creators contracted with complementary physical pair.
for p in range(21):
    # formal oscillator pairing recurrence <gamma^p beta^p>=p!
    ans=1
    for k in range(1,p+1):ans*=k
    assert ans==factorial(p)
    assert F(ans*ans,factorial(p)*factorial(p))==1
# Ghost-only seam vacuum φ charge -2; any zero beta occupations negative.
assert -F(3,2)-F(3,2)+1==-2
assert -F(1)-F(1)==-2
ncheck=0
for p,q,b,g in product(range(9),repeat=4):
    if p+q+b!=g: continue  # equal total ordinary β and γ probes
    # At least one positive integer level per gamma creator on R seam.
    Nplus=b+g
    assert p+q<=Nplus
    for a in range(5):assert 2*a*(p+q)<=2*a*Nplus
    ncheck+=1
# Endpoint-additive star chain contraction, 0=hub, 1,2=old endpoints;
# 3=[hub,1], 4=[hub,2]. Exact sparse chain algebra.
degree={0:0,1:0,2:0,3:1,4:1}
def add(x,key,v):
    x[key]+=v
    if not x[key]:del x[key]
def bd1(v):
    if v==3:return {1:1,0:-1}
    if v==4:return {2:1,0:-1}
    return {}
def h1(v):return {3:1} if v==1 else {4:1} if v==2 else {}
def pi(v):return {0:1} if degree[v]==0 else {}
def bd(cell):
    out=defaultdict(int);sign=1
    for i,v in enumerate(cell):
        for w,c in bd1(v).items(): add(out,cell[:i]+(w,)+cell[i+1:],sign*c)
        if degree[v]:sign*=-1
    return dict(out)
def H(cell):
    out=defaultdict(int);sign=1
    for i,v in enumerate(cell):
        if any(degree[x] for x in cell[:i]):break
        for w,c in h1(v).items():add(out,(0,)*i+(w,)+cell[i+1:],sign*c)
        if degree[v]:sign*=-1
    return dict(out)
def apply(fun,c):
    out=defaultdict(int)
    for a,k in c.items():
        for b,l in fun(a).items():add(out,b,k*l)
    return dict(out)
def sumchains(*args):
    out=defaultdict(int)
    for ch in args:
        for a,k in ch.items():add(out,a,k)
    return dict(out)
count=0
for K in range(1,5):
 for cell in product(range(5),repeat=K):
    lhs=sumchains(apply(bd,H(cell)),apply(H,bd(cell)))
    rhs={cell:1}
    if all(degree[v]==0 for v in cell):
        rhs=sumchains(rhs,{(0,)*K:-1})
    assert lhs==rhs
    assert not apply(bd,bd(cell))
    count+=1
# Every coordinate edge [a,b] is [h,b]-[h,a] in the endpoint quotient;
# verify all differences on abstract independent endpoint generators.
for a,b in product(range(3),repeat=2):
    e=lambda v:tuple(int(i==v) for i in range(3))
    assert tuple(x-y for x,y in zip(e(b),e(a)))==tuple(x-y for x,y in zip(
        [z-h for z,h in zip(e(b),e(0))],[z-h for z,h in zip(e(a),e(0))]))
# Relative filling for an oriented 1-cycle and an augmentation-zero 0-chain.
for K in range(1,5):
   c={ (1,)*K:1,(2,)*K:-1 }
   assert bd((1,)*K)=={}
   assert apply(bd,apply(H,c))==c
# Weighted angular averages preserve the same boundary linearly.
c={(1,2):1,(0,1):-1}
fill=apply(H,c)
weights=[F(1,3),F(2,5),F(4,15)]
assert sum(weights)==1
af=defaultdict(F)
for w in weights:
    for k,v in fill.items():af[k]+=w*v
assert apply(bd,dict(af))==c
print('factorial ghost/level reserve',ncheck,'cases; endpoint cubical contraction',count,'cells; relative augmentation and normalized averages passed')
