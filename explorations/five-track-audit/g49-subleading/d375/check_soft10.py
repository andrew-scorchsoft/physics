"""D375: three direct polynomial representatives, literal exterior-algebra check."""
from itertools import permutations
from functools import lru_cache
from math import prod
import sympy as s
P=tuple(permutations(range(4)))
def br(k,i,j):
    return k[i][0]*k[j][1]-k[i][1]*k[j][0]
def parity(a):
    return (-1)**sum(x>y for i,x in enumerate(a) for y in a[i+1:])
def bit(i): return 1<<i
def mask(legs): return sum(map(bit,legs))
def act(terms,weights,create):
    new={}
    for a,x in terms.items():
        for i,y in enumerate(weights):
            if bool(a&bit(i))==create or not y: continue
            b=a^bit(i)
            new[b]=new.get(b,0)+(-1)**((a&(bit(i)-1)).bit_count())*x*y
    return new
def project(L,D,out):
    @lru_cache(None)
    def coeff(triple,wanted):
        T={mask(triple):1}
        for axis in (1,0): T=act(T,[q[axis] for q in D],False)
        for axis in (1,0): T=act(T,[q[axis] for q in L],True)
        return T.get(mask(wanted),0)
    def seed(j,first,second):
        total=0
        for p in P:
            f=br(D,p[0],p[1])*br(L,p[0],p[j])
            if not f: continue
            for a in set(permutations(first)):
                for b in set(permutations(second)):
                    if any(x==y for x,y in zip(a,b)): continue
                    # third epsilon on bulk 5. Odd sign restores flavour-major order.
                    tri=[(p[x],p[y],4) for x,y in zip(a,b)]
                    total+=f*prod(parity(t)*coeff(tuple(sorted(t)),r) for t,r in zip(tri,out))
        return total
    return [seed(1,(0,0,2,2),(1,1,3,3)),seed(1,(0,0,1,2),(1,2,3,3)),
            seed(2,(0,0,2,2),(1,2,3,3))]
def soft(q,anti):
    L=[(1,2),(2,-1),(3,1),(-1,4),(1,0),(0,1)]
    D=[(1,-3),(2,2),(-1,2),(3,-2)]
    (D if anti else L)[0]=(0,0)
    for i in range(2): D.append(tuple(-sum(L[r][i]*D[r][j] for r in range(4)) for j in range(2)))
    return project(L,D,[tuple(map(int,x))+(4,) for x in q.split()])
S=s.Matrix([soft('01 12 12 12',False),soft('01 12 12 13',False),soft('01 01 01 12',True)])
T=s.Matrix([project([(1,0),(0,1),(2,3),(4,5),(0,0),(0,0)],
                    [(-14,-20),(-18,-26),(1,2),(3,4),(0,0),(0,0)],[(0,1,4)]*4)])
print(S,S.det(),T,T*S.inv())
assert S.det()==3790372876568148049920000 and T==s.Matrix([[-2764800,-5529600,5529600]])
assert T*S.inv()==s.Matrix([[-s.Rational(249708392,1684289295),-s.Rational(19727192,187143255),
                             -s.Rational(50224,1094405)]])
