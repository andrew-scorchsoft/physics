"""Exact coloured disk-tree incidence, topology/cost and path Gaussian tests.
Superset of CP-compatible marked trees; does not calculate a string amplitude.
"""
from itertools import product
from fractions import Fraction as F
from collections import Counter
import random

def tree_from_prufer(seq,n):
    if n==1: return []
    d=[1]*n
    for x in seq: d[x]+=1
    out=[]
    for x in seq:
        v=next(i for i in range(n) if d[i]==1)
        out.append((v,x)); d[v]-=1; d[x]-=1
    out.append(tuple(i for i in range(n) if d[i]==1))
    return out

def rank(A):
    B=[list(map(F,row)) for row in A]
    nr=len(B); nc=len(B[0]) if nr else 0
    k=0
    for j in range(nc):
        i=next((i for i in range(k,nr) if B[i][j]),None)
        if i is None: continue
        B[i],B[k]=B[k],B[i]
        v=B[k][j]; B[k]=[x/v for x in B[k]]
        for z in range(k+1,nr):
            v=B[z][j]
            if v: B[z]=[a-v*b for a,b in zip(B[z],B[k])]
        k+=1
        if k==nr: break
    return k

def roots(n,edges):
    p=list(range(n))
    def root(v):
        while p[v]!=v:
            p[v]=p[p[v]]; v=p[v]
        return v
    for a,b in edges:
        a,b=root(a),root(b)
        assert a!=b  # forest: no cycle
        p[a]=b
    return [root(v) for v in range(n)]

def compositions(total,k):
    if k==0:
        if total==0: yield ()
    elif k==1:
        yield (total,)
    else:
        for a in range(total+1):
            for tail in compositions(total-a,k-1): yield (a,)+tail

# Labels 3, D, M; edges N (33), D (DD), M (mixed).
adm={'3':{'N'},'D':{'D'},'M':{'N','D','M'}}
stats=Counter(); rng=random.Random(460)

def check(types,edges,colours,exhaustive=True):
    n=len(types)
    if any(c not in adm[types[a]]&adm[types[b]] for (a,b),c in zip(edges,colours)): return
    mix=[i for i,t in enumerate(types) if t=='M']
    if not mix: return
    md=[0]*n
    for (a,b),c in zip(edges,colours):
        if c=='M': md[a]+=1;md[b]+=1
    # external minimal even >=2 total BCC flags at each mixed vertex.
    extmin=[max(0,2-md[i],md[i]%2) for i in mix]
    # Contract DD/mixed and separately M edges, each a subforest.
    root=roots(n,[e for e,c in zip(edges,colours) if c!='N'])
    mroot=roots(n,[e for e,c in zip(edges,colours) if c=='M'])
    charged=set(root[i] for i,t in enumerate(types) if t!='3')
    pure=set(root[i] for i,t in enumerate(types) if t=='3')
    assert pure.isdisjoint(charged) and len(pure)==types.count('3')
    assert all(any(root[j]==v for j in mix) for v in charged)
    ne=[(root[a],root[b]) for (a,b),c in zip(edges,colours) if c=='N']
    assert all(a!=b for a,b in ne)
    V=len(charged)+len(pure); assert len(ne)==V-1
    # Independent exact rank of pure-33 vertex incidence rows.
    inc=[[int(v==a)-int(v==b) for a,b in ne] for v in pure]
    assert rank(inc)==len(pure)
    C=len(charged); free=len(ne)-rank(inc)
    assert free==C-1
    # Explicit signed path routing for free divergence at nonroot charged comps.
    adj={v:[] for v in charged|pure}
    for i,(a,b) in enumerate(ne): adj[a].append((b,i,1)); adj[b].append((a,i,-1))
    c0=min(charged)
    cols=[]
    for target in sorted(charged-{c0}):
        todo=[(c0,[])]; seen=set(); path=None
        while todo:
            v,p=todo.pop()
            if v in seen: continue
            seen.add(v)
            if v==target: path=p;break
            for w,i,sgn in adj[v]: todo.append((w,p+[(i,sgn)]))
        assert path is not None
        # reverse each coefficient so divergence +1 at target, -1 root
        vals=[0]*len(ne)
        for i,sgn in path: vals[i]=-sgn
        for v in adj:
            div=sum((int(v==a)-int(v==b))*z for (a,b),z in zip(ne,vals))
            assert div==int(v==target)-int(v==c0)
        cols.append(vals)
    if free:
        mat=list(map(list,zip(*cols)))
        assert rank(mat)==free
        # Exact Gram positivity quantitative check via divergence inequality.
        for z in product((-2,0,3),repeat=free):
            flow=[sum(a*b for a,b in zip(row,z)) for row in mat]
            D=max(map(len,adj.values()))
            assert sum(a*a for a in z)<=2*D*sum(a*a for a in flow)
    for P in range(1,5):
        delta=2*P-sum(extmin)
        if delta<0 or delta%2: continue
        choices=compositions(delta//2,len(mix))
        if not exhaustive:
            t=delta//2; choice=[0]*len(mix)
            for _ in range(t): choice[rng.randrange(len(mix))]+=1
            choices=[tuple(choice)]
        for extra in choices:
            ext=[0]*n
            for i,m,x in zip(mix,extmin,extra): ext[i]=m+2*x
            assert sum(ext)==2*P
            assert all((md[i]+ext[i])>=2 and (md[i]+ext[i])%2==0 for i in mix)
            for v in charged:
                assert sum(ext[i] for i in mix if root[i]==v)>=2
            for v in set(mroot[i] for i in mix):
                assert sum(ext[i] for i in mix if mroot[i]==v)>=2
            assert C<=P and free<=P-1
            if C==P:
                assert all(md[i]+ext[i]==2 for i in mix)
                for v in charged:
                    assert len(set(mroot[i] for i in mix if root[i]==v))==1
            if P==2 and free==1:
                assert C==2
                assert all(md[i]+ext[i]==2 for i in mix)
                path=cols[0]
                # On quotient path, each charged component is an endpoint, no charged interior.
                for v in charged:
                    assert sum(1 for _,i,_ in adj[v] if path[i])==1
            stats[P]+=1

# Exhaustive labelled-tree/edge-colour/vertex-type superset, n<=4.
for n in range(1,5):
    for seq in product(range(n),repeat=max(0,n-2)):
        edges=tree_from_prufer(seq,n)
        for types in product(('3','D','M'),repeat=n):
            choices=[adm[types[a]]&adm[types[b]] for a,b in edges]
            for colours in product(*choices):
                check(types,edges,colours)
# Larger random cases with many branches; all allowed labelled tree shapes.
for _ in range(3000):
    n=rng.randrange(5,13)
    edges=tree_from_prufer(tuple(rng.randrange(n) for _ in range(n-2)),n)
    colours=[rng.choice(('N','D','M')) for e in edges]
    acc=[set() for _ in range(n)]
    for (a,b),c in zip(edges,colours): acc[a].add(c);acc[b].add(c)
    types=[]
    for a in acc:
        if a=={'N'}:types.append(rng.choice(('3','M')))
        elif a=={'D'}:types.append(rng.choice(('D','M')))
        else:types.append('M')
    check(tuple(types),edges,colours,exhaustive=False)
assert all(stats[P]>0 for P in range(1,5))

# D447 component source-budget test in the most negative allowed mixed field
# weights (more mu/chi/lambda only raise cost).
allowed={}
for P in range(1,7):
 out=[]
 for no in range(4):
  for nc in range(2):
   cost_min=2*no+4*nc+2*P-4
   if cost_min<=4: out.append((no,nc))
 allowed[P]=out
assert allowed[1]==[(0,0),(0,1),(1,0),(1,1),(2,0),(3,0)]
assert allowed[2]==[(0,0),(0,1),(1,0),(2,0)]
assert allowed[3]==[(0,0),(1,0)]
assert allowed[4]==[(0,0)] and not allowed[5] and not allowed[6]
for P in range(1,5):
 rmin=4*P+2; Emax=4-rmin
 assert Emax==2-4*P
 for j in range(8):
    radial=-7+Emax+j
    assert radial<-1
    assert 6-Emax-j>=4*P-3
 # All extra retained monomial weights only shrink the admitted bound.
 for extra in range(10):
    r=rmin+extra; E=4-r
    assert r>=6 and E<=Emax
 # fixed physical far chi radial power: absolute eps^(14+r) (phase eps^j included)
 for j in range(8):
    assert 12+j+6-Emax-j==14+rmin
print('coloured tree distribution fixtures by P:',dict(stats))
print('exact incidence/path rank, multi-q Gaussian basis bound, maximal P1 lower vertices, P2 unique path and source cost passed')
