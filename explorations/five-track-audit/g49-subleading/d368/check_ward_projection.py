"""Direct exterior evaluation for selected new translation rows n=7,8.

Independent of symbolic biharmonic argument: use polarised matchings, actual
Grassmann wedge signs, and the displayed explicit n=4..8 coefficients.
This is a spot check, not the all-component general proof.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from collections import defaultdict
from itertools import combinations

coef={4:[192],5:[576],6:[1152,-384],
      7:[1920,-1536],8:[2880,-3840,576]}
pairs=list(combinations(range(4),2))
epairs=[((0,1),(2,3),1),((0,2),(1,3),-1),((0,3),(1,2),1)]

def wedge(p,q):
    r=defaultdict(int)
    for a,x in p.items():
        for b,y in q.items():
            if a&b: continue
            inversions=0
            u=a
            while u:
                low=u&-u;u-=low
                inversions+=(b&(low-1)).bit_count()
            r[a|b]+=(-1 if inversions%2 else 1)*x*y
    return {m:x for m,x in r.items() if x}
def add(*ps):
    d=defaultdict(int)
    for p in ps:
        for b,x in p.items():d[b]+=x
    return {m:x for m,x in d.items() if x}
def scl(p,c):
    return {m:x*c for m,x in p.items() if x*c}
def evaluate(tl,v,residual):
    n=len(tl)
    # 8 Qbar integration symbols; all remaining bits are selected hard/soft theta.
    lookup={a:8+j for j,a in enumerate(residual)}
    assert len(lookup)==2*n-8
    target=(1<<(2*n))-1
    def th(i,a):
        p={}
        if tl[i] is not None:
            if tl[i][0]:p[1<<a]=tl[i][0]
            if tl[i][1]:p[1<<(4+a)]=tl[i][1]
        if (i,a) in lookup:p[1<<lookup[i,a]]=1
        return p
    x=[{(a,b):wedge(th(i,a),th(i,b)) for a,b in pairs} for i in range(n)]
    W=[add(*(scl(d[ab],v.get(ab,0)) for ab in pairs)) for d in x]
    C={}
    for i,j in combinations(range(n),2):
        C[i,j]=add(*(scl(add(wedge(x[i][a],x[j][b]),
                                 wedge(x[i][b],x[j][a])),sgn)
                     for a,b,sgn in epairs))
    pf=sum(sgn*v.get(a,0)*v.get(b,0) for a,b,sgn in epairs)
    @lru_cache(None)
    def matching(L,k):
        if k<0 or 2*k>len(L):return {}
        if not L:return {0:1} if k==0 else {}
        i,*rest=L
        terms=[]
        if len(L)>2*k:terms.append(wedge(W[i],matching(tuple(rest),k)))
        if k:
            for j in rest:
                terms.append(wedge(C[i,j],matching(tuple(s for s in rest if s!=j),k-1)))
        return add(*terms)
    result=F(0)
    for j,c in enumerate(coef[n]):
        k=j+2;s=n-2*k
        p=matching(tuple(range(n)),k)
        # diagonal polarization coefficient / n!: each q factor assigns a
        # pair, each W a singleton; equal-power assignments k!s! times.
        result+=F(c*pf**j*factorial(k)*factorial(s),factorial(n))*p.get(target,0)
    return result

# Hard residual choose arbitrary components with the correct total degree.
# Extra scalar legs need not all be soft in the hard amplitude.
v={(0,1):2,(2,3):3,(0,2):1,(1,3):-2}
spin=[(1,0),(0,1),(1,2),(-1,2),(3,-1),(2,1),(1,-3)]
for n,soft in [(7,(0,1)),(8,(2,3))]:
    hard=spin[:n-1]
    rem=[(i,a) for i in range(4,n-1) for a in ((0,1) if i%2==0 else (2,3))]
    R=evaluate(hard,v,rem)
    S=evaluate(hard+[None],v,rem+[(n-1,a) for a in soft])
    assert R and S==v[soft]*R,(n,R,S)
    print(n,"direct projected hard/soft coefficient",R,S,"ratio",S/R)
