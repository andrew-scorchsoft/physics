"""D377 flag-bundle cohomology weight check and lower five-point sources.
All exterior/rank computations are exact. Geometry proof in SOFT.md."""
from itertools import product,permutations,combinations,combinations_with_replacement
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import sympy as s

def dimension(highest):
    return s.prod(s.Rational(highest[i]-highest[j]+j-i,j-i)
                  for i in range(len(highest)) for j in range(i+1,len(highest)))
def flag_bwb_6(a,b):
    # F=det L^4 Sym^4 E twisted by O_A(a) O_B(b)
    w=(a-4,a-4,0,-4,-b,-b); rho=(5,4,3,2,1,0)
    shifted=tuple(x+y for x,y in zip(w,rho))
    if len(set(shifted))<6:return w,None,0
    ind=sum(shifted[i]<shifted[j] for i in range(6) for j in range(i+1,6))
    dom=tuple(x-y for x,y in zip(sorted(shifted,reverse=True),rho))
    return w,ind,dimension(dom)
for d in (3,4,5):
    print('six-leg flag Ward weight, cohomology degree and dimension',d,flag_bwb_6(d,d))
assert flag_bwb_6(5,5)[1]==0
assert flag_bwb_6(4,4)[1]==0
assert flag_bwb_6(3,3)[1] is None
# Lower 5 pt theta-degree11 SU4 (spectator 3 on bulk3, empty bulk4),
# rank-one E=K/L: Sym^3 E and three epsilons with one dummy missing spectator index.
w5=(1,1,-3,-4,-4)
assert all(x>=y for x,y in zip(w5,w5[1:]))
print('five-leg lower-source flag weight/dimension',w5,dimension(w5))
legs=range(4); ons=range(5); brane=range(3)
perms5=[p+(3,4,5) for p in permutations(brane)]
def parity(word):return (-1)**sum(a>b for i,a in enumerate(word) for b in word[i+1:])
def bracket(z,i,j):return z[i][0]*z[j][1]-z[i][1]*z[j][0]
@lru_cache(None)
def permset(a):return tuple(set(permutations(a)))
def tensor3(rows):
    d=defaultdict(int)
    for aa,bb,cc in product(*(permset(r) for r in rows)):
        if any(len({aa[i],bb[i],cc[i]})<3 for i in legs):continue
        word=[(r,q) for row in (aa,bb,cc) for r,q in enumerate(row)]
        tr=tuple(tuple(sorted((aa[r],bb[r],cc[r]))) for r in legs)
        if 5 not in tr[0]:continue # dummy missing spectator I0
        key=(tuple(q for q in tr[0] if q!=5),)+tr[1:]
        d[key]+=parity(tuple(word))
    return {k:v for k,v in d.items() if v}
def sym3(an,rows):
    tens=tensor3(rows); d=defaultdict(int)
    for p in perms5:
        b1=tuple(p[i] for i in an); sg=parity(b1);bkey=tuple(sorted(b1))
        for tr,v in tens.items():
            t2=tuple(tuple(p[i] for i in row) for row in tr)
            key=tuple(tuple(sorted(row)) for row in t2)
            d[(bkey,key)]+=v*sg*s.prod(parity(row) for row in t2)
    return {k:v for k,v in d.items() if v}
def independent(candidates):
    piv={};basis=[]
    for item in candidates:
        vec={k:F(int(v)) for k,v in item[-1].items()}
        while vec:
            k=min(vec)
            if k not in piv:
                c=vec[k];piv[k]={j:v/c for j,v in vec.items()};basis.append(item);break
            f=vec[k]
            for j,v in piv[k].items():
                vv=vec.get(j,0)-f*v
                if vv:vec[j]=vv
                else:vec.pop(j,None)
    return basis
cands=[];rawcounts=[]
for an in combinations(ons,2):
    if an!=min(tuple(sorted(p[i] for i in an)) for p in perms5):continue
    ns=[(2 if i<3 else 3 if i==3 else 0)+int(i in an) for i in ons]+[1]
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
            raw.append((tensor3((arow,brow,crow)),));d=sym3(an,(arow,brow,crow))
            if d:cands.append((an,(arow,brow,crow),d))
    assert len(independent(raw))==len(raw)
    rawcounts.append(len(raw))
basis=independent(cands)
print('lower-five seed raw tableau counts',rawcounts,'nonzero sym class',len(cands),'rank',len(basis))
def block(inp,out,L,D):
    if len(inp)==2:
        assert len(out)==2
        return -bracket(D,*inp)*bracket(L,*out)
    val=0
    for idx,j in enumerate(inp):
        if j not in out:continue
        rem=[a for k,a in enumerate(inp) if k!=idx];r=[a for a in out if a!=j]
        val+=-(-1)**idx*bracket(D,*rem)*bracket(L,*r)*parity(tuple(r+[j]))
    return val
def evaluate(L,D,out):
    cache={}
    for rr in legs:
        for tr in combinations(ons,2 if rr==0 else 3):
            cache[(tr,out[rr])]=block(tr,out[rr],L,D)
    vals=[]
    for _,_,terms in basis:
        val=0
        for (an,trs),cf in terms.items():
            val+=cf*bracket(L,*an)*s.prod(cache[(tr,out[rr])] for rr,tr in enumerate(trs))
        vals.append(val)
    return vals
def complete(L,D):
    A=s.Matrix([[L[3][0],L[4][0]],[L[3][1],L[4][1]]])
    rhs=-sum((s.Matrix(L[i])*s.Matrix(D[i]).T for i in brane),s.zeros(2))
    DD=A.inv()*rhs
    ret=D+[tuple(DD[0,:]),tuple(DD[1,:])]
    assert sum((s.Matrix(p)*s.Matrix(q).T for p,q in zip(L,ret)),s.zeros(2))==s.zeros(2)
    return ret
# All hard output patterns with fixed spectator (active counts 2,3,3,3):
# R0 choices 2 from 5, others 3, sym under R1-R3 permutation.
outsets=[(a,)+b for a,b in product(combinations(ons,2),combinations_with_replacement(list(combinations(ons,3)),3))]
L=[(2,-1),(3,1),(-1,4),(1,0),(0,1)]
D=[(2,2),(-1,2),(3,-2)]
rows=[]
# one generic soft leg (S3) tests all flavor/occupancy patterns with both chiralities.
for deg in (1,3):
    if deg==1:
        LF=L.copy();LF[0]=(0,0);DF=complete(LF,D)
    else:
        LF=L;D0=D.copy();D0[0]=(0,0);DF=complete(LF,D0)
    for out in outsets:
        if sum(0 in q for q in out)!=deg:continue
        rows.append((deg,out,evaluate(LF,DF,out)))
S=s.Matrix([r[2] for r in rows])
print('lower-five homogeneous Goldstino soft matrix',S.shape,'rank',S.rank(),'kernel',len(S.nullspace()))
# D376 witness S0 and S1 hard outputs (remove original soft0 and relabel)
# lower output active hard brane pairs remaining plus bulk3 top.
r0=[(0,3),(0,1,3),(0,1,3),(0,1,3)]
r1=[(0,3),(0,1,3),(0,1,3),(0,2,3)]
T=s.Matrix([evaluate(L,complete(L,D),r) for r in (r0,r1)])
print('lower hard source rows',list(T.row(0)),list(T.row(1)))
print('source on soft-kernel',[list(T*v) for v in S.nullspace()])
print('joined source-row rank',S.col_join(T).rank())
# CPT of D376 witness row30 (soft degree3): remove soft0, complement each
# active index on the remaining five legs, exchange the two bulks to put
# spectator degree3 on bulk3, and relabel missing R3 as R0. Exchange angle/square.
DD=complete(L,D); LC=DD[:3]+[DD[4],DD[3]]; DC=L[:3]+[L[4],L[3]]
assert sum((s.Matrix(a)*s.Matrix(b).T for a,b in zip(LC,DC)),s.zeros(2))==s.zeros(2)
r30=[(2,3)]+[(1,2,3)]*3
T30=s.Matrix([evaluate(LC,DC,r30)])
print('lower hard source CPT row30',list(T30))
assert S.rank()==1
assert S.col_join(T).col_join(T30).rank()==1
rowpivot=S.T.rref()[1][0]
sp=S[rowpivot,:]
print('lower-five source pivot row',rowpivot,'soft degree/output',rows[rowpivot][:2], 'value',list(sp))
for i,R in enumerate([T.row(0),T.row(1),T30.row(0)]):
    z=next(j for j in range(len(sp)) if sp[j])
    C=R[z]/sp[z];assert C*sp==R
    print('exact source row multiple',i,C)
# Genuine lower-4-point p8 mixed seed δ8Q Qbar8(η_bulk^8 ε θ1² θ2²).
# On parallel-null bulk spectator top (4 on bulk2, empty bulk3) the active
# seed has two theta per R-index, so the bar contractions exhaust all.
LL=[(1,0),(0,1),(2,3),(4,5)]
DD=[(-14,-20),(-18,-26),(1,2),(3,4)]
A12=bracket(LL,0,1)
D13,D23=bracket(DD,0,2),bracket(DD,1,2)
# Exterior computation, grouping per R and using exact determinant contractions.
coeff=0
for subset in combinations(legs,2):
    word=[(0 if r in subset else 1,r) for r in legs]+[(2,r) for r in legs]
    sg=parity(tuple(r for _,r in word))
    coeff+=sg*s.prod(block([q for q,r0 in word if r0==r],(0,1),LL,DD) for r in legs)
assert coeff==6*A12**4*D13**2*D23**2
print('lower4 p8 physical-slice local seed photon component',coeff,'=6 <12>^4 [13]^2 [23]^2')
# Test the actual 10D lower-four D-term at a transverse, holomorphic
# Goldstino-soft point. Use a Gaussian-rational Clifford frame reduced mod1009;
# nonzero residue is an exact counterexample, not floating arithmetic.
P=1009
I=next(k for k in range(P) if k*k%P==P-1)
def mp(v):
    q=s.expand_complex(s.simplify(v))
    R=s.re(q);J=s.im(q)
    def f(r):return int(s.numer(r))*pow(int(s.denom(r)),-1,P)%P
    return (f(R)+I*f(J))%P
ep=s.Matrix([[0,1],[-1,0]])
Om=s.diag(ep,ep)
K=s.kronecker_product(ep,Om)
assert K*K==s.eye(8)
SQ=(s.eye(8)+K+s.I*(s.eye(8)-K))/2
assert (SQ*SQ.T-K).applyfunc(s.simplify)==s.zeros(8)
Q=s.zeros(8,24);B=s.zeros(8,24)
# open soft0 lambda=0, tilde=(1,2), hard1 lambda=(15,0), tilde=(1,0)
for j,(L0,D0) in enumerate([((0,0),(1,2)),((15,0),(1,0))]):
    for a,r in product(range(2),legs):
        Q[4*a+r,4*j+r]=L0[a]
        B[4*a+r,4*j+r]=D0[a]
for j,scale,par in ((2,1,s.diag(1,1)),(3,2,s.diag(-16,-1))):
    Xi=scale*SQ
    M=s.kronecker_product(par,s.eye(4))
    Ti=(Xi.inv()*M).T
    assert (Xi*Xi.T-scale**2*K).applyfunc(s.simplify)==s.zeros(8) and (Xi*Ti.T-M).applyfunc(s.simplify)==s.zeros(8) and (Ti*Ti.T-scale**2*K).applyfunc(s.simplify)==s.zeros(8)
    pos=8+8*(j-2)
    Q[:,pos:pos+8]=Xi;B[:,pos:pos+8]=Ti
assert (Q*B.T).applyfunc(s.simplify)==s.zeros(8)
qmat=[[mp(Q[i,j]) for j in range(24)] for i in range(8)]
bmat=[[mp(B[i,j]) for j in range(24)] for i in range(8)]
def detmod(mat,cols):
    a=[[row[j] for j in cols] for row in mat];d=1
    for i in range(8):
        t=next((k for k in range(i,8) if a[k][i]),None)
        if t is None:return 0
        if t!=i:a[t],a[i]=a[i],a[t];d=-d
        pivot=a[i][i];d=d*pivot%P;inv=pow(pivot,-1,P)
        for j in range(i+1,8):
            if a[j][i]:
                f=a[j][i]*inv%P
                for k in range(i+1,8):a[j][k]=(a[j][k]-f*a[i][k])%P
                a[j][i]=0
    return d%P
@lru_cache(None)
def dq(cols):return detmod(qmat,cols)
@lru_cache(None)
def db(cols):return detmod(bmat,cols)
seed=[]
for subset in combinations(legs,2):
    word=[r+(0 if r in subset else 4) for r in legs]
    for bo in (8,16):
        w=tuple(word)+tuple(range(bo,bo+8))
        seed.append((parity(w),tuple(sorted(w))))
def evaluate10(target):
    target=set(target);val=0
    for sg,w in seed:
        common=sorted(target&set(w))
        for surv in combinations(common,4):
            rem=tuple(x for x in w if x not in surv)
            # Qbar eight right-to-left contraction: common sign + for 8
            # move eliminated variables before four survivors.
            su=tuple(surv);sg1=parity(rem+su)
            cc=db(rem)
            if not cc:continue
            add=tuple(sorted(target-set(surv)))
            val+=sg*sg1*parity(add+su)*cc*dq(add)
    return val%P
hit=None
for rs in range(4):
    for miss in range(8):
        tar=(rs,)+tuple(range(4,8))+tuple(j for j in range(8,16) if j!=8+miss)
        ans=evaluate10(tar)
        if ans:
            hit=(tar,ans);break
    if hit:break
print('transverse lower4 D-term Goldstino-soft counterexample residue mod1009',hit)
assert hit is not None
