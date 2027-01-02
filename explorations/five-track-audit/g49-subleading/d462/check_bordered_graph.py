"""Exact generic disk/sphere graph rank bounds. Combinatorial graph superset,
not a numerical worldsheet amplitude."""
from fractions import Fraction as F
from collections import Counter
from random import Random

def rank(A):
    B=[list(map(F,row)) for row in A]
    nr=len(B); nc=len(B[0]) if nr else 0
    k=0
    for j in range(nc):
        p=next((i for i in range(k,nr) if B[i][j]),None)
        if p is None: continue
        B[p],B[k]=B[k],B[p]; z=B[k][j]; B[k]=[a/z for a in B[k]]
        for i in range(k+1,nr):
            z=B[i][j]
            if z: B[i]=[a-z*b for a,b in zip(B[i],B[k])]
        k+=1
        if k==nr: break
    return k

def components(n,edges):
    p=list(range(n))
    def rt(v):
        while p[v]!=v:p[v]=p[p[v]];v=p[v]
        return v
    for a,b in edges:
        a,b=rt(a),rt(b)
        if a!=b:p[a]=b
    r=[rt(i) for i in range(n)]
    return r,len(set(r))

def inc(rows,edges):
    return [[int(v==a)-int(v==b) for a,b in edges] for v in rows]

adm={'3':{'N','C'},'D':{'D','C'},'M':{'N','D','M','C'},'S':{'C'}}
stats=Counter()
def check(types,edges,ext,only=False):
    n=len(types);S=types.count('S');Vd=n-S; E=len(edges)
    assert Vd>=1 and any(t in ('D','M') for t in types)
    assert all(c in adm[types[a]]&adm[types[b]] for a,b,c in edges)
    assert components(n,[(a,b) for a,b,c in edges])[1]==1
    CEdges=[(a,b) for a,b,c in edges if c=='C']
    OEdges=[(a,b) for a,b,c in edges if c!='C']
    B=E-n+1
    chi=Vd+2*S-len(OEdges)-2*len(CEdges)
    A=len(CEdges)-S
    assert B>=0 and A>=0 and A+B==1-chi
    # normal incidence constraints every sphere; independent closed clusters
    rn=rank(inc([i for i,t in enumerate(types) if t=='S'],CEdges))
    assert rn==S
    assert len(CEdges)-rn==A
    # mixed parity incl loops (two flags at one vertex)
    md=[0]*n
    for a,b,c in edges:
        if c=='M':md[a]+=1;md[b]+=1
    assert all(ext[i]==0 if t!='M' else (ext[i]+md[i]>=2 and (ext[i]+md[i])%2==0)
               for i,t in enumerate(types))
    assert sum(ext)%2==0
    P=sum(ext)//2
    nonNN=[(a,b) for a,b,c in edges if c in ('M','D')]
    r,nq=components(n,nonNN)
    B0=len(nonNN)-n+nq
    qe=[(r[a],r[b],c) for a,b,c in edges if c in ('N','C')]
    qb=len(qe)-nq+1
    assert qb==B-B0>=0
    sphere={r[i] for i,t in enumerate(types) if t=='S'}
    pure3={r[i] for i,t in enumerate(types) if t=='3'}
    mixed={r[i] for i,t in enumerate(types) if t=='M'}
    charged={r[i] for i,t in enumerate(types) if t in ('D','M')}
    dd=charged-mixed; C=len(charged);Cm=len(mixed);Cd=len(dd)
    assert len(sphere)==S and len(pure3)==types.count('3')
    assert len(sphere|pure3|charged)==nq
    # independent tangent incidence rows including closed loops
    qedges=[(a,b) for a,b,c in qe]
    rt=rank(inc(sorted(sphere|pure3),qedges))
    assert rt==len(sphere)+len(pure3)
    FT=len(qedges)-rt; assert FT==C-1+qb
    # Exact mixed cluster count and exterior flag inequality.
    medges=[(a,b) for a,b,c in edges if c=='M']
    mr,_=components(n,medges)
    mcl={mr[i] for i,t in enumerate(types) if t=='M'}
    bm=0
    for v in mcl:
        nodes=[i for i,t in enumerate(types) if t=='M' and mr[i]==v]
        me=sum(1 for a,b in medges if mr[a]==v)
        b=me-len(nodes)+1;bm+=b
        assert sum(ext[i] for i in nodes)>=2*(1-b)
    assert Cm<=len(mcl)<=P+bm<=P+B0
    # Closed quotient subclusters carry DD-only vertices.
    qlist=sorted(sphere|pure3|charged); key={v:i for i,v in enumerate(qlist)}
    cre=[(key[a],key[b]) for a,b,c in qe if c=='C']
    cr,_=components(nq,cre)
    for v in set(cr):
        nodes={qlist[i] for i in range(nq) if cr[i]==v}
        assert nodes-sphere
        if nodes<=sphere|dd: assert nodes==set(qlist)
    assert Cd<=A+1
    if P:assert Cd<=A
    assert FT<=(P-chi if P else 1-chi)
    stats[(chi,P)]+=1
    return A,FT,6*A+4*FT,B,C

# Exact topology edge examples: pure DD P0 annulus, separated P0 annulus;
assert check(('D','D'),[(0,1,'C')],[0,0])[:3]==(1,1,10)
assert check(('D','3'),[(0,1,'C')],[0,0])[:3]==(1,0,6)
# P1 mixed disk plus pure Dinst empty hole (closed q10).
assert check(('M','D'),[(0,1,'C')],[2,0])[:3]==(1,1,10)
# P1 simultaneous NN bridge + closed: tree q10 exactly.
assert check(('M','3','D'),[(0,1,'N'),(1,2,'C')],[2,0,0])[:3]==(1,1,10)
# Actual P2 source-free annulus q14: two mixed W pair disks, central 33, pure Dinst closed hole.
assert check(('M','M','3','D'),[(0,2,'N'),(1,2,'N'),(2,3,'C')],[2,2,0,0])[:3]==(1,2,14)
# Planar three-boundary pure Dinst q20: three closed ends into central sphere.
assert check(('D','D','D','S'),[(0,3,'C'),(1,3,'C'),(2,3,'C')],[0,0,0,0])[:3]==(2,2,20)
# Handle on single Dinst disk, closed self-sew, q10.
assert check(('D',),[(0,0,'C')],[0])[:3]==(1,1,10)
# P0 mixed self-sew has two sewn BCC but no external; at χ0 tangent rank0.
assert check(('M',),[(0,0,'M')],[0])[:3]==(0,0,0)
# P1 pure33 cycle with one mixed source disk: q4.
assert check(('M',),[(0,0,'N')],[2])[:3]==(0,1,4)
# P1 NN bridge to mixed open-cycle core: mixed self loop in core.
assert check(('M','M'),[(0,1,'N'),(1,1,'M')],[2,0])[:3]==(0,1,4)

# Deterministic random connected multigraphs filtered to χ=1,0,-1 budget;
# these are a necessary incidence superset, not guaranteed ribbon embeddings.
rng=Random(462)
for _ in range(40000):
    n=rng.randrange(1,10)
    types=tuple(rng.choice(('3','D','M','S')) for _ in range(n))
    if not any(t in ('M','D') for t in types):continue
    # random spanning tree plus up to 2 loops/cycles
    order=list(range(n));rng.shuffle(order)
    edges=[];ok=True
    for j in range(1,n):
        a=order[j];b=order[rng.randrange(j)]
        choices=sorted(adm[types[a]]&adm[types[b]])
        if not choices:ok=False;break
        edges.append((a,b,rng.choice(choices)))
    if not ok:continue
    for _ in range(rng.randrange(3)):
        a,b=rng.randrange(n),rng.randrange(n)
        choices=sorted(adm[types[a]]&adm[types[b]])
        if not choices:ok=False;break
        edges.append((a,b,rng.choice(choices)))
    if not ok:continue
    E_c=sum(c=='C' for a,b,c in edges);S=types.count('S')
    chi=n-S+2*S-(len(edges)-E_c)-2*E_c
    if chi not in (-1,0,1):continue
    maxP={1:4,0:2,-1:0}[chi]
    md=[0]*n
    for a,b,c in edges:
        if c=='M':md[a]+=1;md[b]+=1
    ext=[max(0,2-md[i],md[i]%2) if t=='M' else 0 for i,t in enumerate(types)]
    mix=[i for i,t in enumerate(types) if t=='M']
    if sum(ext)>2*maxP:continue
    if mix:
        for _ in range(rng.randrange(maxP-sum(ext)//2+1)):
            ext[rng.choice(mix)]+=2
    check(types,edges,ext)
print('coloured bordered graph fixtures:',dict(sorted(stats.items())))
print('exact normal/tangent ranks, mixed-loop/closed cluster bounds and q10/q14/q20 examples passed')
