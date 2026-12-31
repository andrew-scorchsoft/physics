"""Six-leg D-term single-forward countervertex check (adapted from D359 independent octic code): perform forward substitution first,
then contract external masks by explicit R-block minors. No import of the originating script.
"""
from collections import defaultdict
from itertools import product, combinations, permutations
from functools import lru_cache
from fractions import Fraction as F
# Slots 0..15 external, slots16..19 one forward loop eta multiplet
V=[]
for i in range(6):
    if i<4: V.append([(4*i+j,1) for j in range(4)])
    else: V.append([(16+4*((i-4)//2)+j,1j if i in (5,7) else 1) for j in range(4)])

def monom(coords):
    ix=[i for i,v in coords]
    if len(set(ix))!=len(ix):return None,0
    sign=(-1)**sum(ix[i]>ix[j] for i in range(len(ix)) for j in range(i+1,len(ix)))
    val=sign
    for _,v in coords:val*=v
    return tuple(sorted(ix)),val

def multiply(p,q):
    out=defaultdict(complex)
    for a,x in p.items():
        for b,y in q.items():
            if set(a)&set(b):continue
            sign=(-1)**sum(i>j for i in a for j in b)
            out[tuple(sorted(a+b))]+=sign*x*y
    return {k:v for k,v in out.items() if v}

def B(i,j,Vs=V):
    # 2 times singlet scalar bilinear.
    a,b=Vs[i],Vs[j]
    terms=[(a,2),(b,2),(a[:2]+b[2:],-2),(a[2:]+b[:2],-2)]
    for (aa,ii),(bb,jj) in product([([a[0],a[3]],1),([a[1],a[2]],-1)],[([b[0],b[3]],1),([b[1],b[2]],-1)]):
        terms.append((aa+bb,ii*jj))
    out=defaultdict(complex)
    for t,k in terms:
        ix,v=monom(t)
        if v:out[ix]+=v*k
    return {k:v for k,v in out.items() if v}

def matchings(xs):
    if not xs:yield ();return
    for j in xs[1:]:
        for tail in matchings([i for i in xs[1:] if i!=j]):yield ((xs[0],j),)+tail

# Verify root's bilinear raising AND lowering generators in full 2-leg Grassmann space.
Vtwo=[[(4*i+j,1) for j in range(4)] for i in range(2)]
pair=B(0,1,Vtwo)
R=[((0,1),1),((4,5),1)], [((2,3),1),((6,7),1)], [((0,3),1),((1,2),-1),((4,7),1),((5,6),-1)]
for terms in R:
    assert multiply(pair,dict(terms))=={}
    lower=defaultdict(complex)
    for inds,c in terms:
        for mon,v in pair.items():
            j,k=inds
            if j not in mon or k not in mon:continue
            a=mon.index(j); rem=tuple(i for i in mon if i!=j); b=rem.index(k)
            rem=tuple(i for i in rem if i!=k);lower[rem]+=v*c*((-1)**(a+b))
    assert not any(lower.values())
print('all six raising/lowering generators annihilate scalar bilinear')
# Forward substitute each pair first, then form Bose sum. Retain only monomials
# carrying 4 external eta in each R and all 4 loop eta. Product remains exact since i arithmetic is unit phase.
S=defaultdict(complex)
for m in matchings(list(range(6))):
    p={():1}
    for i,j in m:p=multiply(p,B(i,j))
    for mon,c in p.items():
        if tuple(i for i in mon if i>=16)!=tuple(range(16,20)):continue
        S[mon[:8]]+=c
S={k:v for k,v in S.items() if v}
# independent determinant via permutation formula (no sympy); l vectors
l=[[(1,0,0,0),(0,0,1,0)],[(0,1,0,0),(0,0,0,1)],[(1,1,0,0),(0,0,F(-1,2),F(-1,2))],[(1,-1,0,0),(0,0,F(-1,2),F(1,2))]]

def det(cols):
    if len(cols)!=4:return 0
    v=F(0)
    for p in permutations(range(4)):
        sig=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
        term=sig
        for i in range(4):term*=cols[i][p[i]]
        v+=term
    return v

def minor(mon,bar=True):
    R1=[j for j in mon if j%4<2]; R2=[j for j in mon if j%4>=2]
    if len(R1)!=4 or len(R2)!=4:return 0
    sign=(-1)**sum(a>b for a in R1 for b in R2)
    def col(j):
        if bar:return tuple(x*(1 if j%2==0 else -1) for x in l[j//4][(j%2)^1])
        return l[j//4][j%2]
    return sign*det([col(j) for j in R1])*det([col(j) for j in R2])
coef=sum(v*minor(m) for m,v in S.items())
print('forward trace then external t8 contraction, P×8 normalization:',coef,'projected monomials',len(S))
assert coef!=0 and coef.imag==0
# External photon component: two + and two − in the 4D splitting (λ_{a=1} undotted,
# λ_{a=2} dotted): each photon takes one little-group component twice across the R slots.
photon=tuple(sorted([0,2,4,6,9,11,13,15]))
Qcoef=minor(photon,False)
print('external delta8Q photon component:',Qcoef,'single-forward p8 component:',Qcoef*coef)
assert Qcoef!=0
