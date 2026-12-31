"""Check whether the diagnostic six-leg degree-eight D-term meets even scalar Adler zero.
This is not a search of all nonlinear supersymmetric sextic counterterms."""
from fractions import Fraction as F
from itertools import product, combinations, permutations
from collections import defaultdict
from functools import lru_cache

# 6 legs with leg 4 soft bottom (slot eta^0); five remaining hard momenta sum zero.
# Start four conserving 6D-null spinors from D359, split leg 0 collinearly into
# legs 0 and 5 with exact slopes 3/5 and 4/5, so their momentum sum is unchanged.
basis=[[(1,0,0,0),(0,0,1,0)],[(0,1,0,0),(0,0,0,1)],[(1,1,0,0),(0,0,F(-1,2),F(-1,2))],[(1,-1,0,0),(0,0,F(-1,2),F(1,2))]]
lam=[[tuple(F(3,5)*a for a in c) for c in basis[0]],*basis[1:],[(0,0,0,0),(0,0,0,0)],[tuple(F(4,5)*a for a in c) for c in basis[0]]]
for i,j in combinations(range(4),2):
    assert sum(a[i]*b[j]-a[j]*b[i] for a,b in lam)==0
hard=set(range(24))-set(range(16,20))
def sign(a,b):return (-1)**sum(i>j for i in a for j in b)
def mult(p,q):
    out=defaultdict(int)
    for a,x in p.items():
        for b,y in q.items():
            if set(a)&set(b):continue
            out[tuple(sorted(a+b))]+=sign(a,b)*x*y
    return {k:v for k,v in out.items() if v}
def B(i,j): # 2*scalar singlet
    a=list(range(4*i,4*i+4)); b=list(range(4*j,4*j+4))
    terms=[(a,2),(b,2),(a[:2]+b[2:],-2),(a[2:]+b[:2],-2)]
    for (aa,ii),(bb,jj) in product([([a[0],a[3]],1),([a[1],a[2]],-1)],[([b[0],b[3]],1),([b[1],b[2]],-1)]):
        terms.append((aa+bb,ii*jj))
    return {tuple(sorted(t)):c for t,c in terms if set(t)<=hard}
def matchings(xs):
    if not xs:yield ();return
    for j in xs[1:]:
        for tail in matchings([i for i in xs[1:] if i!=j]):yield ((xs[0],j),)+tail
P=defaultdict(int)
for m in matchings(list(range(6))):
    p={():1}
    for i,j in m:p=mult(p,B(i,j))
    for k,v in p.items():P[k]+=v
P={k:v for k,v in P.items() if v}
@lru_cache(None)
def det(cols):
    return sum((-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))*
               __import__('math').prod(cols[i][p[i]] for i in range(4)) for p in permutations(range(4)))
@lru_cache(None)
def minor(mask,bar):
    A=tuple(j for j in mask if j%4<2); C=tuple(j for j in mask if j%4>=2)
    if len(A)!=4 or len(C)!=4:return 0
    def col(j):
        return tuple(x*(1 if j%2==0 else -1) for x in lam[j//4][(j%2)^1]) if bar else lam[j//4][j%2]
    return sign(A,C)*det(tuple(col(j) for j in A))*det(tuple(col(j) for j in C))
# Act with eight barQ; derivatives consume four eta of each R. Keep remaining 4.
W=defaultdict(F)
for m,c in P.items():
    A=tuple(j for j in m if j%4<2); C=tuple(j for j in m if j%4>=2)
    for x in combinations(A,4):
        for y in combinations(C,4):
            d=tuple(sorted(x+y));r=tuple(j for j in m if j not in d)
            W[r]+=c*minor(d,True)*sign(d,r)
W={k:v for k,v in W.items() if v}
# Try all-hard scalar components with three top and two bottom. Soft leg bottom.
hits=[]
for tops in combinations([0,1,2,3,5],3):
    mon=tuple(j for i in tops for j in range(4*i,4*i+4))
    val=F(0)
    for r,c in W.items():
        if not set(r)<=set(mon):continue
        d=tuple(j for j in mon if j not in r)
        val+=minor(d,False)*c*sign(d,r)
    if val:hits.append((tops,val))
print('soft scalar leg 4: hard polynomial derivative terms',len(W),'nonzero all-scalar components',hits)
assert hits, 'provided countervertex actually passes this particular test'
# The hard conservation map is locally submersive: six antisymmetric momentum
# components vs 40 hard spinor components. This guarantees an analytic
# conserving deformation for any soft null momentum by IFT; the collinear split
# is merely a convenient limiting point, not a pole in our polynomial.
import sympy as sp
pairs=list(combinations(range(4),2)); cols=[]
for i in [0,1,2,3,5]:
    for a in range(2):
        for b in range(4):
            c=[0]*4;c[b]=1
            p,q=(c,lam[i][1]) if a==0 else (lam[i][0],c)
            cols.append([p[m]*q[n]-p[n]*q[m] for m,n in pairs])
J=sp.Matrix(cols).T
assert J.rank()==6
print('hard momentum conservation Jacobian rank 6; soft deformation exists')
