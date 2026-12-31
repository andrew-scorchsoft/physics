"""D376 exact parallel-bulk supervertex component and soft diagnostic.
Parallel-null bulk spinors use a complex isotropic four-plane in Spin(8).
Signs common to all components stripped; coefficient calibrated at double soft.
"""
from itertools import permutations,product
from fractions import Fraction as F
import sympy as s
legs=range(4)
orders=list(permutations(legs))
def br(v,i,j):return v[i][0]*v[j][1]-v[i][1]*v[j][0]
def parity(word):return (-1)**sum(a>b for i,a in enumerate(word) for b in word[i+1:])
def seedwords(i,j,k,l):
    for a,b in product(legs,repeat=2):
        yield [(i if r==a else k,r) for r in legs]+[(j if r==b else l,r) for r in legs]
# Per I: seed 3 variables; Qbar² consumes 2; δ(Q²) adds 2.
# All R-index blocks commute once the two odd operations per block are applied.
def block(inp,out,L,D):
    val=0
    for idx,j in enumerate(inp):
        if j not in out:continue
        rem=[a for k,a in enumerate(inp) if k!=idx]
        r=[a for a in out if a!=j]
        # rightmost ∂dot1 then ∂dot0: coefficient -[rem0,rem1]
        # reordering removed pair ahead of survivor sign (-1)^(2-idx).
        con=-(-1)**idx*br(D,*rem)
        ans=br(L,*r)*parity(tuple(r+[j]))
        val+=con*ans
    return val
def component(L,D,out,bulk=4):
    val=0
    for i,j,k,l in orders:
        pref=br(D,i,j)*br(L,k,l)
        if pref==0:continue
        for word in seedwords(i,j,k,l):
            word=word+[(bulk,r) for r in legs]
            # stable regroup from written order by R index
            sign=parity(tuple(r for _,r in word))
            val+=pref*sign*s.prod(block([a for a,r in word if r==R],out[R],L,D) for R in legs)
    return s.expand(val)
# Complete 4D momentum chart with arbitrary L and first 4 D.
def complete(L,D):
    a,b=L[4],L[5]
    A=s.Matrix([[a[0],b[0]],[a[1],b[1]]])
    rhs=-sum([s.Matrix(L[i])*s.Matrix(D[i]).T for i in range(4)],s.zeros(2))
    DD=A.inv()*rhs
    ret=D+[tuple(DD[0,:]),tuple(DD[1,:])]
    assert sum([s.Matrix(p)*s.Matrix(q).T for p,q in zip(L,ret)],s.zeros(2))==s.zeros(2)
    return ret
L=[(1,2),(2,-1),(3,1),(-1,4),(1,0),(0,1)]
D=[(1,-3),(2,2),(-1,2),(3,-2)]
# Calibrate same reduced component against the earlier double-soft formula:
# 4 hard brane, bulk L/D zero; take 4-point momentum-conserving fixture.
LL=[(1,0),(0,1),(2,3),(4,5),(0,0),(0,0)]
DD=[(-2*1-4*3,-2*2-4*4),(-3*1-5*3,-3*2-5*4),(1,2),(3,4),(0,0),(0,0)]
out=[(0,1,4)]*4
ss,tt,uu=[br(LL,0,k)*br(DD,0,k) for k in (1,2,3)]
ans=component(LL,DD,out)
target=240*br(LL,0,1)**2*br(DD,2,3)**2*ss*tt*uu
assert ans==target or ans==-target
print('double-soft calibrated coefficient sign:',ans/target)
cal=target/ans
# Soft θ-degree-one brane Goldstino: output 1,3,4,0 plus bulk top.
out=[(0,2,4)]+[(1,2,4)]*3
base=cal*component(L,complete(L,D),out)
print('hard chosen Goldstino component',base)
e=s.Symbol('e')
Ls=[tuple(e*q for q in L[0])]+L[1:]
soft=cal*component(Ls,complete(Ls,D),out)
print('holomorphic theta-degree-one soft polynomial:',s.factor(soft))
print('soft constant:',soft.subs(e,0))
# Opposite fermion orientation and scalar case (2+2+4+0).
out2=[(0,2,4)]*3+[(1,2,4)]
Ds=[tuple(e*q for q in D[0])]+D[1:]
soft2=cal*component(L,complete(L,Ds),out2)
print('anti-holomorphic theta-degree-three soft polynomial:',s.factor(soft2))
print('soft constant:',soft2.subs(e,0))
out3=[(0,2,4)]*2+[(1,2,4)]*2
Ls2=[tuple(e*q for q in L[0])]+L[1:]
Ds2=[tuple(e*q for q in D[0])]+D[1:]
soft3=cal*component(Ls2,complete(Ls2,Ds2),out3)
print('scalar uniform spinor scaling polynomial:',s.factor(soft3))
print('scalar momentum-linear coefficient:',soft3.coeff(e,2))
# Brane-only p² seeds with exactly two angle/square spinors, total θ degree 8:
# one [ij] and one <kl>, allowing shared endpoints; two SU(4) epsilon tensors.
# This is a restricted subspace: terms with additional bulk spinor/momentum
# factors can change the soft test while vanishing in the double-bulk-soft limit.
from collections import defaultdict
def make_seed(brackets,n1,n2):
    i,j,k,l=brackets
    out=defaultdict(int)
    a0=tuple(q for q,n in enumerate(n1) for _ in range(n))
    b0=tuple(q for q,n in enumerate(n2) for _ in range(n))
    for perm in orders:
        I,J,K,M=[perm[q] for q in brackets]
        sb=(-1)**((I>J)+(K>M))
        keyb=tuple(sorted((I,J))+sorted((K,M)))
        # permutations of leg multiset correspond to unique epsilon terms
        for a,b in product(set(permutations(a0)),set(permutations(b0))):
            word=[(perm[q],r) for r,q in enumerate(a)]+[(perm[q],r) for r,q in enumerate(b)]
            if len(set(word))<8:continue
            canonical=tuple(tuple(sorted(q for q,r0 in word if r0==r)) for r in legs)
            sign=parity(tuple((r,q) for q,r in word))
            out[(keyb,canonical)]+=sb*sign
    return {k:v for k,v in out.items() if v}
candidates=[]
for pat in ((0,1,2,3),(0,1,1,2),(0,1,0,1)):
    ns=[2-int(q in pat[:2])+int(q in pat[2:]) for q in legs]
    for n1 in product(*(range(n+1) for n in ns)):
        if sum(n1)!=4:continue
        n2=tuple(n-m for n,m in zip(ns,n1))
        if n1>n2:continue
        d=make_seed(pat,n1,n2)
        if d:candidates.append((pat,n1,n2,d))
keys=sorted(set().union(*(set(c[3]) for c in candidates)))
M=s.Matrix([[c[3].get(k,0) for c in candidates] for k in keys])
_,ind=M.rref()
basis=[candidates[i] for i in ind]
print('brane-only p2 two-epsilon seed subspace rank:',len(basis),'of',len(candidates),'nonzero candidates')
def eval_basis(L,D,out,bulk=4):
    # all blocks repeated over finite keys, compute once per fixture
    cache={}
    vals=[]
    for _,_,_,d in basis:
        val=0
        for (b,pairs),coef in d.items():
            if (b,pairs) not in cache:
                i,j,k,l=b
                cache[(b,pairs)]=br(D,i,j)*br(L,k,l)*s.prod(block(list(pairs[r])+[bulk],out[r],L,D) for r in legs)
            val+=coef*cache[(b,pairs)]
        vals.append(val)
    return vals
# Test vanishing of brane-fermionic soft constants in both chiralities.
rows=[]
for LL0,DD0 in ((L,D), ([(2,1),(-1,3),(4,-2),(2,5),(1,0),(0,1)],[(3,-2),(1,4),(2,1),(-2,3)])):
    for ix in range(4):
        # soft leg ix degree1/3, choose another complementary fermion, a top photon and bottom photon
        j,k,l=[q for q in legs if q!=ix]
        for deg in (1,3):
            out=[tuple(sorted(([ix] if R<deg else [j])+[k,4])) for R in legs]
            if deg==1:
                LF=LL0.copy();LF[ix]=(0,0);DF=complete(LF,DD0)
            else:
                LF=LL0;D0=DD0.copy();D0[ix]=(0,0);DF=complete(LF,D0)
            rows.append(eval_basis(LF,DF,out))
S=s.Matrix(rows)
print('parallel-null bulk Goldstino-soft matrix rank',S.rank(),'kernel dimension',len(S.nullspace()))
# evaluate double-soft leading coefficient on any surviving direction
LL=[(1,0),(0,1),(2,3),(4,5),(0,0),(0,0)]
DD=[(-14,-20),(-18,-26),(1,2),(3,4),(0,0),(0,0)]
T=s.Matrix([eval_basis(LL,DD,[(0,1,4)]*4)])
print('double-soft vector',list(T))
print('rank with double-soft row',S.col_join(T).rank())
print('double-soft on surviving soft directions',[list(T*v) for v in S.nullspace()])
# Parallel-null bulk relaxed class. In complex isotropic bulk basis the
# spectator top on 5 and empty on 6 are fixed by the selected component.
# Active theta degree 12, SU4 singlet, little-group weights imply one
# square and one angle. Include ALL bulk-labelled brackets in this class.
# SU4 invariant exterior tensors straighten to semistandard (4,4,4)
# tableaux: each epsilon row weakly increasing, columns strictly increasing.
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
alllegs=range(6)
perms6=[p+(4,5) for p in orders]
@lru_cache(None)
def permset(a):return tuple(set(permutations(a)))
def tensor3(rows):
    d=defaultdict(int)
    for aa,bb,cc in product(*(permset(row) for row in rows)):
        if any(len({aa[i],bb[i],cc[i]})<3 for i in legs):continue
        # row-major epsilon order -> R groups. Nine swaps per two row
        # transposition? constant: previous rank parity from index word.
        word=[(r,q) for row in (aa,bb,cc) for r,q in enumerate(row)]
        key=tuple(tuple(sorted((aa[r],bb[r],cc[r]))) for r in legs)
        d[key]+=parity(tuple(word))
    return {k:v for k,v in d.items() if v}
def sym3(sq,an,rows):
    tens=tensor3(rows)
    d=defaultdict(int)
    for p in perms6:
        b1=tuple(p[i] for i in sq);b2=tuple(p[i] for i in an)
        bkey=tuple(sorted(b1)+sorted(b2))
        sg=parity(b1)*parity(b2)
        for tr,v in tens.items():
            t2=tuple(tuple(p[i] for i in row) for row in tr)
            key=tuple(tuple(sorted(row)) for row in t2)
            d[(bkey,key)]+=v*sg*s.prod(parity(row) for row in t2)
    return {k:v for k,v in d.items() if v}
expanded=[]
for sq,an in product(combinations(alllegs,2),repeat=2):
    ns=[(2 if i<4 else 4 if i==4 else 0)-int(i in sq)+int(i in an) for i in alllegs]
    if min(ns)<0 or max(ns)>4:continue
    pat=min((tuple(sorted(p[i] for i in sq)),tuple(sorted(p[i] for i in an))) for p in perms6)
    if pat!=(sq,an):continue
    nrows=[q for q in product(*(range(n+1) for n in ns)) if sum(q)==4]
    for aa in nrows:
        arow=tuple(i for i,v in enumerate(aa) for _ in range(v))
        for bb in nrows:
            brow=tuple(i for i,v in enumerate(bb) for _ in range(v))
            if not all(a<b for a,b in zip(arow,brow)):continue
            cc=tuple(n-a-b for n,a,b in zip(ns,aa,bb))
            if min(cc)<0:continue
            crow=tuple(i for i,v in enumerate(cc) for _ in range(v))
            if not all(b<c for b,c in zip(brow,crow)):continue
            d=sym3(sq,an,(arow,brow,crow))
            if d:expanded.append((sq,an,(arow,brow,crow),d))
# Sparse exact row reduction (select independent original vectors).
def independent(candidates):
    piv={};basis=[]
    for item in candidates:
        vec={k:F(int(v)) for k,v in item[-1].items()}
        while vec:
            k=min(vec)
            if k not in piv:
                c=vec[k];piv[k]={j:v/c for j,v in vec.items()}
                basis.append(item);break
            f=vec[k]
            for j,v in piv[k].items():
                vv=vec.get(j,0)-f*v
                if vv:vec[j]=vv
                else:vec.pop(j,None)
    return basis
expanded_basis=independent(expanded)
print('expanded parallel-bulk candidate rank',len(expanded_basis),'of',len(expanded),'nonzero symmetrized tableaux',flush=True)
def eval_exp(L,D,out):
    cache={}
    blockcache={}
    # Cache single R-index block values over seed triple and desired output.
    for rr in range(4):
        for tr in combinations(alllegs,3):
            blockcache[(tr,out[rr])]=block(list(tr),out[rr],L,D)
    vals=[]
    for _,_,_,d in expanded_basis:
        val=0
        for (b,trs),cf in d.items():
            key=(b,trs)
            if key not in cache:
                i,j,k,l=b
                cache[key]=br(D,i,j)*br(L,k,l)*s.prod(blockcache[(tr,out[rr])] for rr,tr in enumerate(trs))
            val+=cf*cache[key]
        vals.append(val)
    return vals
TT=s.Matrix([eval_exp(LL,DD,[(0,1,4)]*4)])
print('expanded double-soft row',list(TT),flush=True)
# Find exact span of all homogeneous Goldstino constant constraints,
# stop if TT becomes a linear consequence; no statistical interpretation.
rows=[]
fixtures=((L,D), ([(2,1),(-1,3),(4,-2),(2,5),(1,0),(0,1)],[(3,-2),(1,4),(2,1),(-2,3)]))
for LF0,DF0 in fixtures:
    for ix in range(4):
        for deg in (1,3):
            if deg==1:
                LF=LF0.copy();LF[ix]=(0,0);DF=complete(LF,DF0)
            else:
                LF=LF0;D0=DF0.copy();D0[ix]=(0,0);DF=complete(LF,D0)
            outsets=list(combinations_with_replacement(list(combinations(legs,2)),4))
            for rr in outsets:
                if sum(ix in q for q in rr)!=deg:continue
                out=[tuple(q)+(4,) for q in rr]
                row=eval_exp(LF,DF,out)
                # dense rank only if new row; maintain exact pivot dict
                rows.append(row)
    S2=s.Matrix(rows)
    rk=S2.rank();rk2=S2.col_join(TT).rank()
    print('expanded soft constraints',len(rows),'rank',rk,'rank with double-soft',rk2,flush=True)
    if rk==rk2:break
print('expanded double-soft on soft kernel',[list(TT*v) for v in S2.nullspace()])
# Exact witness: choose pivot rows and express TT, no SVD or tolerance.
pivrows=S2.T.rref()[1]
certificate=S2[list(pivrows),:].T.gauss_jordan_solve(TT.T)[0]
assert S2.rank()==3 and len(expanded_basis)==23 and S2.col_join(TT).rank()==3
print('expanded exact soft-row witness',pivrows,list(certificate),flush=True)
assert S2[list(pivrows),:].T*certificate==TT.T
# Check that the standard tableau tensors used really are independent before
# symmetrization (their number equals the skew-Howe/Schur weight multiplicity).
raw_counts=[]
for sq,an in product(combinations(alllegs,2),repeat=2):
    ns=[(2 if i<4 else 4 if i==4 else 0)-int(i in sq)+int(i in an) for i in alllegs]
    if min(ns)<0 or max(ns)>4:continue
    pat=min((tuple(sorted(p[i] for i in sq)),tuple(sorted(p[i] for i in an))) for p in perms6)
    if pat!=(sq,an):continue
    nrows=[q for q in product(*(range(n+1) for n in ns)) if sum(q)==4]
    raw=[]
    for aa in nrows:
        arow=tuple(i for i,v in enumerate(aa) for _ in range(v))
        for bb in nrows:
            brow=tuple(i for i,v in enumerate(bb) for _ in range(v))
            if not all(a<b for a,b in zip(arow,brow)):continue
            cc=tuple(n-a-b for n,a,b in zip(ns,aa,bb))
            if min(cc)<0:continue
            crow=tuple(i for i,v in enumerate(cc) for _ in range(v))
            if not all(b<c for b,c in zip(brow,crow)):continue
            raw.append((tensor3((arow,brow,crow)),))
    assert len(independent(raw))==len(raw)
    raw_counts.append(len(raw))
assert sum(raw_counts)==59
print('raw independent SU4 tableau counts',raw_counts,'total',sum(raw_counts))
