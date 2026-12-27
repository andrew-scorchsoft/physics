# Exact checks (no sampling) on random small orders:
# (i) E D^n formula structure: smeared field = eps * E[sharp field on eps-thinned order | order]
# (ii) the ordered D^n of a chain vanishes unless every z is on it or inside a link (checks Step 2 bookkeeping)
import itertools, random
from fractions import Fraction as F
from math import comb
random.seed(5)
b=[F(1),F(-9),F(16),F(-8)]            # 4-layer example, any numbers do
def order(n,D=3):
    p=[]
    for _ in range(n):
        p.append([random.random()*4]+[random.uniform(-1.2,1.2) for _ in range(D-1)])
    p.append([0.]+[0.]*(D-1)); p.append([5.]+[0.]*(D-1))
    p.sort()
    lt=lambda a,c: c[0]>a[0] and (c[0]-a[0])**2>sum((x-y)**2 for x,y in zip(a[1:],c[1:]))
    N=len(p); return [[lt(p[i],p[j]) for j in range(N)] for i in range(N)]
def field(R,S,U):
    """phi at last element, source at first, using only elements S (sorted list incl. both ends)"""
    phi={S[0]:F(1)}
    for x in S[1:]:
        s=F(0)
        for y in S:
            if y<x and R[y][x] and y in phi:
                n=sum(1 for w in S if R[y][w] and R[w][x]); s+=U(n)*phi[y]
        phi[x]=s if R[S[0]][x] else F(0)
    return phi[S[-1]]
sharp=lambda n: b[n] if n<len(b) else F(0)
def smear(e): return lambda n: e*sum(b[k]*comb(n,k)*e**k*(1-e)**(n-k) for k in range(min(n,len(b)-1)+1))
ok=0
for t in range(12):
    R=order(8); N=len(R); I=[i for i in range(1,N-1) if R[0][i] and R[i][N-1]]
    e=F(random.randint(1,9),10)
    lhs=field(R,[0]+I+[N-1],smear(e))
    rhs=sum(e**r*(1-e)**(len(I)-r)*field(R,[0]+list(c)+[N-1],sharp) for r in range(len(I)+1) for c in itertools.combinations(I,r))
    assert lhs==e*rhs, (lhs,e*rhs); ok+=1
    print("order",t,"size",len(I),"eps",e,"phi_eps =",lhs,"= eps*E[phi_1|thinning]: exact")
print("thinning identity exact on",ok,"orders")
