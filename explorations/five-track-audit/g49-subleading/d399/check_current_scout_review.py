"""Independent closed form phase and residue path count for local D399 review."""
from fractions import Fraction as F
from itertools import product, permutations

# Full 8-charge matrix reproduced from actual D390 referee cocycle() (spin, phi, c, xi).
M=((0,0,0,0,0,0,0,0),(-1,0,0,0,0,0,0,0),
   (-1,-1,0,0,0,0,0,0),(-1,-1,-1,0,0,0,0,0),
   (-1,-1,-1,-1,0,0,0,0),(-1,1,-1,1,-1,0,0,0),
   (1,1,1,1,1,-1,0,0),(1,1,1,1,1,-1,1,0))
ns=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
def bil(a,b):
    return sum(a[i]*M[i][j]*b[j] for i,j in product(range(8),repeat=2))
def pair(a,b):
    return sum(a[i]*b[i] for i in range(5))-a[5]*b[5] # c a spectator
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def spin(s,n):
    return tuple(F(v,2) for v in (s,s,*n,-1))+(0,0)
def phase_of(ops,initial):
    # Bilinear pairing of every operator with every earlier field.
    xs=[initial]+list(ops)
    return sum(bil(x,y) for i,x in enumerate(xs) for y in xs[:i])%2
for s in [1,-1]:
    ts=[spin(s,n) for n in ns]
    v=(0,-s,0,0,0,-1,1,0)
    p=(-s,0,0,0,0,1,0,0)
    for i,j in product(range(4),repeat=2):
        assert pair(ts[i],ts[j])==(1 if i==j else 0)
    assert phase_of(ts+[p,p],v)==F(3,2)
    assert phase_of([ts[0],p,ts[1],ts[2],p,ts[3]],v)==F(3,2)
    for order in permutations(range(4)):
        tt=[ts[i] for i in order]
        inv=sum(a>b for i,a in enumerate(order) for b in order[i+1:])
        expect=(F(3,2)+inv)%2
        assert phase_of(tt+[p,p],v)==expect
        assert phase_of([tt[0],p,tt[1],tt[2],p,tt[3]],v)==expect
    # Ghost fused phase is −1, from the fully bosonized D390 convention.
    gg=(0,0,0,0,0,2,-1,-1)
    assert all(bil(gg,t)%2==1 for t in ts)
    # Validate key charge pairings explicitly, rather than copying enumeration.
    A,B,C,D=ts
    q=add(add(v,A),p)
    assert all(pair(q,t)==(-1 if i!=0 else 0) for i,t in enumerate(ts))
    assert all(pair(q,spin(-s,n))==(0 if i!=0 else 1) for i,n in enumerate(ns))
    q=add(q,B)
    assert pair(q,C)==pair(q,spin(-s,ns[2]))==-1
    assert pair(add(q,C),p)-1==0
    assert pair(add(q,spin(-s,ns[2])),p)-1==1
    q=add(add(q,C),p)
    assert pair(q,D)==pair(q,spin(-s,ns[3]))==-1
    assert add(q,D)==(0,s,0,0,0,-1,1,0)
    assert add(q,spin(-s,ns[3]))==(-s,0,0,0,0,-1,1,0)
print('two independent local path trees, 96 direct/interleaved order phases, 8 ghost cocycles pass')
