"""D518 bounded scalar-primary D-term test.  D362's scalar bilinear and
six-dimensional little-group/Grassmann conventions are retained.
Pure exact integer/rational exterior arithmetic; no physical loop integral.
"""
from itertools import combinations, permutations, product
from math import prod
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache

def sign(a,b):
    return (-1)**sum(i>j for i in a for j in b)

def mult(p,q):
    out=defaultdict(int)
    for a,x in p.items():
        for b,y in q.items():
            if not set(a)&set(b): out[tuple(sorted(a+b))]+=sign(a,b)*x*y
    return {k:v for k,v in out.items() if v}

def B(i,j):
    a=list(range(4*i,4*i+4)); b=list(range(4*j,4*j+4))
    terms=[(a,2),(b,2),(a[:2]+b[2:],-2),(a[2:]+b[:2],-2)]
    for (aa,x),(bb,y) in product([([a[0],a[3]],1),([a[1],a[2]],-1)],
                                [([b[0],b[3]],1),([b[1],b[2]],-1)]):
        terms.append((aa+bb,x*y))
    return {tuple(sorted(t)):c for t,c in terms}

def matchings(xs):
    if not xs:yield ();return
    for j in xs[1:]:
        for tail in matchings([i for i in xs[1:] if i!=j]):
            yield ((xs[0],j),)+tail

def seed(n,pair=None):
    out=defaultdict(int)
    for M in matchings(list(range(n))):
        if pair is not None and (((4,5) in M)!=pair):continue
        p={():1}
        for i,j in M:p=mult(p,B(i,j))
        for k,v in p.items():out[k]+=v
    return {k:v for k,v in out.items() if v}

A,Bs=seed(6,True),seed(6,False)
P4=seed(4)
# With η6=iη5, scalar bilinears have even degree on both individual legs.
def forward(P):
    out=defaultdict(int)
    for m,c in P.items():
        ext=tuple(j for j in m if j<16)
        hard=tuple((j-16)%4 for j in m if j>=16)
        if sorted(hard)!=[0,1,2,3]:continue
        n6=sum(j>=20 for j in m)
        assert n6%2==0
        out[ext]+=c*((-1)**(n6//2))*((-1)**sum(a>b for i,a in enumerate(hard) for b in hard[i+1:]))
    return {k:v for k,v in out.items() if v}
assert len(P4)==148 and forward(A)=={k:10*v for k,v in P4.items()}
assert forward(Bs)=={k:8*v for k,v in P4.items()}

perms=[(p,(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))) for p in permutations(range(4))]
@lru_cache(None)
def det(cols):
    return sum(sg*prod(cols[i][p[i]] for i in range(4)) for p,sg in perms)

def calc(lam,P,leading=False):
    # In nested-soft path lam gives normalized ordinary columns and exact
    # hard plane at t=0. Only minors with two hard and two soft columns
    # contribute at t^2. Higher powers cannot enter t^8 in the product.
    @lru_cache(None)
    def minor(mask,bar):
        aa=tuple(j for j in mask if j%4<2); bb=tuple(j for j in mask if j%4>=2)
        if len(aa)!=4 or len(bb)!=4:return 0
        if leading and (sum(j>=16 for j in aa)!=2 or sum(j>=16 for j in bb)!=2):return 0
        def col(j):
            return tuple(x*(1 if j%2==0 else -1) for x in lam[j//4][(j%2)^1]) if bar else lam[j//4][j%2]
        return sign(aa,bb)*det(tuple(col(j) for j in aa))*det(tuple(col(j) for j in bb))
    # Leg 4 (zero based 3) is a soft bottom scalar.
    W=defaultdict(F)
    for m,c in P.items():
        if any(12<=j<16 for j in m):continue
        aa=tuple(j for j in m if j%4<2); bb=tuple(j for j in m if j%4>=2)
        for x in combinations(aa,4):
            for y in combinations(bb,4):
                d=tuple(sorted(x+y));r=tuple(j for j in m if j not in d)
                W[r]+=c*minor(d,True)*sign(d,r)
    out={}
    for tops in combinations([0,1,2,4,5],3):
        mon=tuple(j for i in tops for j in range(4*i,4*i+4))
        val=F(0)
        for r,c in W.items():
            if not c or not set(r)<=set(mon):continue
            d=tuple(j for j in mon if j not in r)
            val+=minor(d,False)*c*sign(d,r)
        out[tops]=val
    return out

ordinary=[((1,0,0,0),(0,0,1,0)),((0,1,0,0),(0,0,0,1)),
          ((1,1,0,0),(0,0,F(-1,2),F(-1,2))),
          ((1,-1,0,0),(0,0,F(-1,2),F(1,2)))]
# Remaining p^4 conjugate derivative coefficient after forward trace.
@lru_cache(None)
def bar_minor(mask):
    a=tuple(j for j in mask if j%4<2); b=tuple(j for j in mask if j%4>=2)
    if len(a)!=4 or len(b)!=4:return 0
    def C(j):return tuple(x*(1 if j%2==0 else -1) for x in ordinary[j//4][(j%2)^1])
    return sign(a,b)*det(tuple(C(j) for j in a))*det(tuple(C(j) for j in b))
assert sum(v*bar_minor(k) for k,v in P4.items())==105
# Hence unstripped forward D-term is δ8Q_ext times 1050/840 at this fixture.

pairs=list(combinations(range(4),2))
def wedge(a,b):return {k:a[k[0]]*b[k[1]]-a[k[1]]*b[k[0]] for k in pairs}
def check(lam):
    assert all(sum(wedge(*l)[k] for l in lam)==0 for k in pairs)

l5=((1,0,1,0),(0,1,0,1))
l60=((-1,0,-1,0),(0,1,0,1))
def mixed(a,b,c,d,u,v):
    # det [[a,c],[b,d]]=1, opposite compact momentum components.
    l6=((-1,0,-a,-b),(0,1,c,d))
    assert a*d-b*c==1
    p={k:-(wedge(*l5)[k]+wedge(*l6)[k]) for k in pairs}
    assert p[0,1]==p[2,3]==0
    L=[((1,0,0,0),(0,0,p[0,2]-u,p[0,3]-v)),((0,1,0,0),(0,0,p[1,2]-u,p[1,3]-v)),
       ((1,1,0,0),(0,0,u,v)),((0,0,0,0),(0,0,0,0)),l5,l6]
    check(L)
    return L
rows=[]
for args,want in [((1,2,1,3,2,-1),(44688,111552)),
                  ((2,1,1,1,F(3,2),2),(1505,4732))]:
    L=mixed(*args)
    row=tuple(calc(L,P)[0,1,2] for P in (A,Bs))
    assert row==want
    rows.append(row)
assert rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]==43577856

# Exact nested path: L(t=1) determines normalized soft columns; choose
# nilpotent lower-block deformation I+t² N with tr N=det N=0.
for a,b,c,d,u,v,component,want in (
    (0,0,1,0,1,2,(0,1,4),(840,672)),
    (1,1,-1,-1,2,-1,(0,1,4),(22680,18144)),
    (2,4,-1,-2,F(3,2),2,(0,1,4),(F(1995,2),798))):
    assert a+d==0 and a*d-b*c==0
    L=mixed(1+a,b,c,1+d,u,v)
    # Momentum conservation holds as polynomial in t², since the compact
    # hard entries remain opposite and all cross-block terms are affine.
    for t in (F(0),F(1,2),F(2)):
        Lpath=[tuple(tuple(t*x for x in z) for z in l) for l in L[:4]]+[l5,
              ((-1,0,-1-a*t*t,-b*t*t),(0,1,c*t*t,1+d*t*t))]
        check(Lpath)
    L[5]=l60
    vals=tuple(calc(L,P,True)[component] for P in (A,Bs))
    assert vals==want and 4*vals[0]==5*vals[1]
print('PASS: 148 exact forward seed monomials, 1050/840 derivative fixture, rank2 nonforward soft, rank1 nested t^8 soft obstruction exactly aligned with full trace')
