"""D378 transverse-soft power diagnostic in a regular 10D spinor frame.
All exterior computations mod prime (nonzero exact rational certificates).
"""
from itertools import product,combinations
from functools import lru_cache
P=1009
I=next(k for k in range(P) if k*k%P==P-1)
inv2=pow(2,-1,P)
R=range(4)
def parity(w):return (-1)**sum(x>y for j,x in enumerate(w) for y in w[j+1:])
def dot(u,v):return sum(a*b for a,b in zip(u,v))%P
def vec(i,a,b):
    v=[0]*8;v[2*i]=a;v[2*i+1]=b;return v
e=[vec(i,1,I) for i in R];f=[vec(i,inv2,-I*inv2) for i in R]
assert all(dot(e[i],e[j])==dot(f[i],f[j])==0 and dot(e[i],f[j])==(i==j) for i,j in product(R,repeat=2))
O=[[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]]
def bulk(l,d,r,s,m,O=O):
    # X=λe−mρΩf, Y=tildeλ f−m tildeρ Ωe.
    # <λρ>=[tildeλ tildeρ]=1; Ω^T Ω=I.
    X=[];Y=[]
    for a,i in product(range(2),R):
        X.append([(l[a]*e[i][j]-m*r[a]*sum(O[i][k]*f[k][j] for k in R))%P for j in range(8)])
        Y.append([(d[a]*f[i][j]-m*s[a]*sum(O[i][k]*e[k][j] for k in R))%P for j in range(8)])
    for a,b,i,j in product(range(2),range(2),R,R):
        eps=int((a,b)==(0,1))-int((a,b)==(1,0))
        assert dot(X[4*a+i],X[4*b+j])==m*eps*O[i][j]%P
        assert dot(Y[4*a+i],Y[4*b+j])==m*eps*O[i][j]%P
        assert dot(X[4*a+i],Y[4*b+j])==(l[a]*d[b]+m*m*r[a]*s[b])*(i==j)%P
    return X,Y
def mats(m,sign):
    Q=[[0]*24 for _ in range(8)];B=[[0]*24 for _ in range(8)]
    for j,(l,d) in enumerate([((0,0),(1,2)),((1,0),(0,-3))]):
        for a,i in product(range(2),R):
            Q[4*a+i][4*j+i]=l[a];B[4*a+i][4*j+i]=d[a]
    # total longitudinal p=0 for all m; total transverse either 0 or 2mΩ.
    for j,l,d,r,s,mm in ((2,(1,0),(1,0),(0,1),(0,1),m),
                           (3,(1,0),(-1,3),(0,1),(0,-1),sign*m)):
        X,Y=bulk(l,d,r,s,mm);off=8+8*(j-2)
        for i in range(8):Q[i][off:off+8]=X[i];B[i][off:off+8]=Y[i]
    assert all(dot(x,y)==0 for x in Q for y in B)
    return Q,B
def detmod(mat,cols):
    a=[[row[j]%P for j in cols] for row in mat];d=1
    for i in range(8):
        t=next((k for k in range(i,8) if a[k][i]),None)
        if t is None:return 0
        if t!=i:a[t],a[i]=a[i],a[t];d=-d
        p=a[i][i];d=d*p%P;ip=pow(p,-1,P)
        for j in range(i+1,8):
            if a[j][i]:
                z=a[j][i]*ip%P
                for k in range(i+1,8):a[j][k]=(a[j][k]-z*a[i][k])%P
                a[j][i]=0
    return d%P
seed=[]
for subset in combinations(R,2):
    word=[r+(0 if r in subset else 4) for r in R]
    for bo in (8,16):
        w=tuple(word)+tuple(range(bo,bo+8));seed.append((parity(w),tuple(sorted(w))))
def evaluator(m,sign,frame=None):
    Q,B=mats(m,sign) if frame is None else frame[:2]
    @lru_cache(None)
    def dq(cols):return detmod(Q,cols)
    @lru_cache(None)
    def db(cols):return detmod(B,cols)
    def eval10(tar):
        target=set(tar);val=0
        for sg,w in seed:
            common=sorted(target&set(w))
            for surv in combinations(common,4):
                rem=tuple(x for x in w if x not in surv);cc=db(rem)
                if not cc:continue
                add=tuple(sorted(target-set(surv)))
                val+=sg*parity(rem+surv)*parity(add+surv)*cc*dq(add)
        return val%P
    return eval10
def interpolate(values):
    n=len(values);co=[0]*n
    for i,yi in enumerate(values):
        poly=[1];den=1
        for j in range(n):
            if i==j:continue
            den=den*(i-j)%P
            new=[0]*(len(poly)+1)
            for k,q in enumerate(poly):new[k]=(new[k]-j*q)%P;new[k+1]=(new[k+1]+q)%P
            poly=new
        w=yi*pow(den,-1,P)%P
        for k,q in enumerate(poly):co[k]=(co[k]+w*q)%P
    return co
def polyat(co,m):return sum(q*pow(m,k,P) for k,q in enumerate(co))%P
# target brane soft fermion theta-degree1, hard top4, one bulk dilatino eta7
# (test any bulk distribution if these vanish).
for sign in (+1,-1):
    ev=evaluator(1,sign);targets=[]
    for i in R:
        for hard in (4,3,2): # scan selected hard brane occupancy
            for h in combinations(range(4,8),hard):
                for b in combinations(range(8,16),11-hard):
                    tar=(i,)+h+b
                    if ev(tar):targets.append(tar)
            if targets:break
        if targets:break
    if not targets:
        print('No nonzero selected eta-sector on small fixture, sign',sign);continue
    best=None
    for tar in targets[:8]:
        vals=[evaluator(m,sign)(tar) for m in range(17)]
        co=interpolate(vals)
        assert polyat(co,21)==evaluator(21,sign)(tar)
        lead=next(k for k,q in enumerate(co) if q)
        if best is None or lead<best[0]: best=(lead,tar,co)
    print('regular transverse expansion sign',sign,'leading m power',best[0],'target',best[1],'coefficients mod1009',best[2],flush=True)
# Scalar soft at P_perp,total=0: lambda soft zero, tilde nonzero,
# scalar has LG zero, so this tests its momentum-soft constant.
ev=evaluator(1,-1)
hits=[]
for soft in combinations(range(4),2):
    for nh in (4,3,2,1,0):
        for hard in combinations(range(4,8),nh):
            # selected one bulk only first, target total Grassmann 12
            if 10-nh>8:continue
            for bb in combinations(range(8,16),10-nh):
                tar=soft+hard+bb
                v=ev(tar)
                if v:hits.append((tar,v))
        if hits:break
    if hits:break
print('selected scalar-soft at total transverse zero',hits[:2])
# Full transverse polynomial exceptional F-type X forms, no denominator.
# X_{i;a}^I = [i,tilde q_a^I] + m_a Ω_IJ θ_i^J in our ε,Ω convention.
def xforms(m,sign,ds=((1,2),(0,-3)),frame=None):
    Q,B=mats(m,sign) if frame is None else frame[:2]
    if frame is not None:ds=frame[3]
    out={}
    for i,j,rr in product(range(2),(2,3),R):
        off=8+8*(j-2);normal=[[((m if j==2 else sign*m)*O[r][k])%P for k in R] for r in R] if frame is None else frame[2][j-2]
        d=ds[i];row={}
        for k in range(8):
            val=(d[0]*B[4+rr][off+k]-d[1]*B[rr][off+k])%P
            if val:row[off+k]=val
        for k in R:
            if normal[rr][k]:row[4*i+k]=normal[rr][k]%P
        assert all(sum(B[k][u]*v for u,v in row.items())%P==0 for k in range(8))
        out[i,j,rr]=row
    return Q,out
from collections import defaultdict
from itertools import permutations
def wedge1(poly,row):
    d=defaultdict(int)
    for u,c in poly.items():
        for i,v in row.items():
            if i in u:continue
            k=tuple(sorted(u+(i,)))
            d[k]=(d[k]+c*v*(-1)**sum(j>i for j in u))%P
    return {k:v for k,v in d.items() if v}
def Fpolys(m,sign,frame=None):
    Q,X=xforms(m,sign,frame=frame)
    orbits=(((2,2),(0,0)),((2,1),(1,2),(0,1),(1,0)),((2,0),(0,2)),((1,1),))
    vals=[]
    for orb in orbits:
        d=defaultdict(int)
        for n0,n1 in orb:
            sp=[(0,2)]*n0+[(0,3)]*(2-n0)+[(1,2)]*n1+[(1,3)]*(2-n1)
            for pp in permutations(R):
                pol={():parity(pp)}
                for (i,j),r in zip(sp,pp):pol=wedge1(pol,X[i,j,r])
                for k,v in pol.items():d[k]=(d[k]+v)%P
        vals.append({k:v for k,v in d.items() if v})
    return Q,vals
def feval(m,sign,frame=None):
    Q,polys=Fpolys(m,sign,frame=frame)
    @lru_cache(None)
    def dq(cols):return detmod(Q,cols)
    def eval_tar(tar):
        T=set(tar);out=[]
        for pol in polys:
            val=0
            for u,c in pol.items():
                if not set(u)<=T:continue
                add=tuple(sorted(T-set(u)))
                val=(val+c*parity(add+u)*dq(add))%P
            out.append(val)
        return out
    return eval_tar
# Soft-fixed polynomial X forms: all charges checked by contractions above.
# Test both scalar and Goldstino constants with total normal momentum zero.
evD=evaluator(1,-1);evF=feval(1,-1)
targets=[(0,4,5,6,7,8,10,11,12,13,14,15),(0,1,4,5,6,7,8,10,12,13,14,15)]
for tar in targets:print('D and X-orbit soft constants total-normal-zero',tar,[evD(tar)]+evF(tar))
# Full 5-generator class of polynomial X orbit reps plus the 0-momentum D-term.
# Apply exact finite-field rank: nonzero determinant certifies rational rank.
import random
def rankmod(rows):
    if not rows:return 0
    a=[list(r) for r in rows];nr=len(a);nc=len(a[0]);i=0
    for j in range(nc):
        t=next((t for t in range(i,nr) if a[t][j]%P),None)
        if t is None:continue
        a[i],a[t]=a[t],a[i];v=pow(a[i][j]%P,-1,P)
        a[i]=[x*v%P for x in a[i]]
        for k in range(nr):
            if k!=i:
                c=a[k][j]%P
                a[k]=[(x-c*y)%P for x,y in zip(a[k],a[i])]
        i+=1
        if i==nr:break
    return i
def matrows(sign):
    evD=evaluator(1,sign);evF=feval(1,sign);piv=[];labels=[]
    rng=random.Random(9173)
    targets=[]
    # targeted one-bulk spectator-like profiles
    for ns in (1,2):
        for soft in combinations(range(4),ns):
            for hard in (tuple(range(4,8)),(4,5,6),(4,5)):
                nb=12-ns-len(hard)
                if nb<=8:
                    for b in combinations(range(8,16),nb):targets.append(soft+hard+b)
    rng.shuffle(targets)
    # add generic two-bulk distributions spanning all hard occupancies
    for _ in range(500):
        ns=rng.choice([1,2]);soft=tuple(sorted(rng.sample(range(4),ns)))
        nh=rng.randint(0,4);hard=tuple(sorted(rng.sample(range(4,8),nh)))
        bb=tuple(sorted(rng.sample(range(8,24),12-ns-nh)))
        targets.append(soft+hard+bb)
    vtot=(0,1,2,1,4)
    total_test=True
    for tar in targets:
        row=[evD(tar)]+evF(tar)
        total_test=total_test and sum(a*b for a,b in zip(row,vtot))%P==0
        if rankmod(piv+[row])>len(piv):
            piv.append(row);labels.append(tar)
        if len(piv)==5:break
    return piv,labels,total_test
rows0,lab0,ok0=matrows(-1);rows1,lab1,ok1=matrows(1)
print('total-normal-zero soft matrix rank',len(rows0),'total combo vanishes all sampled',ok0)
print('nonzero-total soft matrix rank',len(rows1),'total combo vanishes all sampled',ok1)
allrows=rows0+rows1
print('joint soft rank',rankmod(allrows))
print('g40,g31 condition increases rank?',rankmod(allrows+[[6,24,-12,0,0]]))
print('g40 test rank',rankmod(allrows+[[6,24,0,0,0]]))
print('soft pivot rows (sign− then +)',list(zip(lab0,rows0)),list(zip(lab1,rows1)))
matched=allrows+[[6,24,-12,0,0]]
print('homogeneous + parallel matching rank',rankmod(matched),'plus g40 row',rankmod(matched+[[6,24,0,0,0]]))
# Unequal projected masses and non-collinear normal vectors, still exact null
# 10D spinor frames; new independent kinematics for soft constraints.
O2=[[0,0,1,0],[0,0,0,-1],[-1,0,0,0],[0,1,0,0]]
O3=[[(3*O[i][j]+4*O2[i][j])*pow(5,-1,P)%P for j in R] for i in R]
def generic_frame(n0,n1,Dsoft,orient):
    m3,m4=n0,n1
    a0=1;k=(m4*m4*pow(m3*m3,-1,P)-1)%P
    Q=[[0]*24 for _ in range(8)];B=[[0]*24 for _ in range(8)]
    ds=(Dsoft,(1,0))
    for j,(l,d) in enumerate([((0,0),Dsoft),((k,0),(1,0))]):
        for a,i in product(range(2),R):Q[4*a+i][4*j+i]=l[a];B[4*a+i][4*j+i]=d[a]
    ns=[]
    for j,mm,b0,om in ((2,m3,1,O),(3,m4,-1-k,orient)):
        X,Y=bulk((1,0),(b0,0),(0,1),(0,pow(b0%P,-1,P)),mm,om)
        for i in range(8):Q[i][8+8*(j-2):16+8*(j-2)]=X[i];B[i][8+8*(j-2):16+8*(j-2)]=Y[i]
        ns.append([[mm*om[x][y]%P for y in R] for x in R])
    assert all(dot(x,y)==0 for x in Q for y in B)
    return Q,B,ns,ds
for n0,n1,Ds,om in ((1,2,(1,2),O3),(2,3,(3,-1),O2),(3,1,(2,1),O)):
    frame=generic_frame(n0,n1,Ds,om)
    evD=evaluator(None,None,frame);evF=feval(None,None,frame)
    rng=random.Random(592)
    for z0 in range(600):
        ns=rng.choice([1,2]);soft=tuple(sorted(rng.sample(range(4),ns)))
        nh=rng.randint(0,4);hard=tuple(sorted(rng.sample(range(4,8),nh)))
        bb=tuple(sorted(rng.sample(range(8,24),12-ns-nh)))
        tar=soft+hard+bb
        row=[evD(tar)]+evF(tar)
        if rankmod(allrows+[row])>rankmod(allrows):
            allrows.append(row)
            print('new generic soft pivot',n0,n1,tar,row,flush=True)
        if rankmod(allrows)==5:break
    print('joint rank after generic fixture',n0,n1,rankmod(allrows),flush=True)
    if rankmod(allrows)==5:break
print('final rank of 5 generator soft matrix',rankmod(allrows))
print('final soft+matching rank',rankmod(allrows+[[6,24,-12,0,0]]),'plus g40',rankmod(allrows+[[6,24,-12,0,0],[6,24,0,0,0]]))
def kernelmod(rows):
    a=[list(r) for r in rows];i=0;pivs=[]
    for j in range(len(a[0])):
        t=next((t for t in range(i,len(a)) if a[t][j]%P),None)
        if t is None:continue
        a[i],a[t]=a[t],a[i];c=pow(a[i][j]%P,-1,P);a[i]=[x*c%P for x in a[i]]
        for k in range(len(a)):
            if k==i:continue
            c=a[k][j]%P;a[k]=[(x-c*y)%P for x,y in zip(a[k],a[i])]
        pivs.append(j);i+=1
        if i==len(a):break
    ret=[]
    for f in range(len(a[0])):
        if f in pivs:continue
        v=[0]*len(a[0]);v[f]=1
        for k,p in enumerate(pivs):v[p]=(-a[k][f])%P
        ret.append(v)
    return ret
print('modular soft kernel explicit',kernelmod(allrows))
# Additional polynomial F reps obtained as divided Qbar-closed spinor
# bilinears, with all divisions justified by 2x2 antisymmetry and momentum
# conservation as in COHOMOLOGY.md. In this soft fixture Δ=[12] is nonzero.
def wedgepoly(p,q):
    d=defaultdict(int)
    for u,c in p.items():
        for v,e0 in q.items():
            if set(u)&set(v):continue
            k=tuple(sorted(u+v))
            d[k]=(d[k]+c*e0*parity(u+v))%P
    return {k:v for k,v in d.items() if v}
def divided_polys(m,sign,frame=None):
    Q,B=mats(m,sign) if frame is None else frame[:2]
    ds=((1,2),(0,-3)) if frame is None else frame[3]
    r,s=ds
    def br(r,s):return (r[0]*s[1]-r[1]*s[0])%P
    Delta=br(r,s);inv=pow(Delta,-1,P)
    rows={}
    for ty,j,a,i in product(('Y','Z'),(2,3),range(2),R):
        off=8+8*(j-2)
        raw=(Q if ty=='Y' else B)[4*a+i]
        rr={off+k:Delta*raw[off+k]%P for k in range(8) if raw[off+k]}
        for J in R:
            # v_beta=Qbar_beta,J dot raw leg, solve r c1+s c2=-Δ v
            v=tuple(sum(B[4*b+J][off+k]*raw[off+k] for k in range(8))%P for b in range(2))
            c1=-br(v,s)%P;c2=-br(r,v)%P
            if c1:rr[J]=c1
            if c2:rr[4+J]=c2
        assert all(sum(v*B[k][u] for u,v in rr.items())%P==0 for k in range(8))
        rows[ty,j,a,i]=rr
    bilin={}
    for ty,a,b,i,j in product(('Y','Z'),(2,3),(2,3),R,R):
        p=wedge1({(k,):v for k,v in rows[ty,a,0,i].items()},rows[ty,b,1,j])
        q=wedge1({(k,):v for k,v in rows[ty,a,1,i].items()},rows[ty,b,0,j])
        co=defaultdict(int)
        for k,v in p.items():co[k]=(co[k]+v*inv)%P
        for k,v in q.items():co[k]=(co[k]-v*inv)%P
        bilin[ty,a,b,i,j]={k:v for k,v in co.items() if v}
    # All YY*ZZ pairings, two contracted R indices. Orbit under simultaneous
    # swap a↔b,c↔d (R dummy indices) and bulk exchange.
    vals=[];orb_labels=[]
    for abcd in product((2,3),repeat=4):
        a,b,c,d=abcd
        flip=lambda t:tuple(5-q for q in t)
        orb={abcd,(b,a,d,c),flip(abcd),flip((b,a,d,c))}
        if abcd!=min(orb):continue
        poly=defaultdict(int)
        for a,b,c,d in orb:
            for i,j in product(R,repeat=2):
                for k,v in wedgepoly(bilin['Y',a,b,i,j],bilin['Z',c,d,i,j]).items():poly[k]=(poly[k]+v)%P
        vals.append({k:v for k,v in poly.items() if v});orb_labels.append(abcd)
    # Four undotted Y's with antisymmetric SU4 pairing: only ab bilinear survives.
    poly=defaultdict(int)
    for i,j,k,l in permutations(R):
        for u,v in wedgepoly(bilin['Y',2,3,i,j],bilin['Y',2,3,k,l]).items():poly[u]=(poly[u]+parity((i,j,k,l))*v)%P
    vals.append({k:v for k,v in poly.items() if v});orb_labels.append('YYYY_ab')
    return Q,vals,orb_labels
def eval_div(m,sign,frame=None):
    Q,polys,labels=divided_polys(m,sign,frame)
    @lru_cache(None)
    def dq(cols):return detmod(Q,cols)
    def eval_tar(tar):
        T=set(tar);out=[]
        for pol in polys:
            val=0
            for u,c in pol.items():
                if not set(u)<=T:continue
                add=tuple(sorted(T-set(u)))
                val=(val+c*parity(add+u)*dq(add))%P
            out.append(val)
        return out
    return eval_tar,labels
# Expand the tested family, all new mixed/undotted structures have no
# contribution to target spectator-only F on the parallel-null slice.
expanded=[];labexp=[]
fixtures=[(1,-1,None),(1,1,None)]
fixtures += [(None,None,generic_frame(n0,n1,Ds,om)) for n0,n1,Ds,om in ((1,2,(1,2),O3),(2,3,(3,-1),O2),(3,1,(2,1),O))]
for fid,(m,sign,frame) in enumerate(fixtures):
    evD=evaluator(m,sign,frame);evF=feval(m,sign,frame);evE,elab=eval_div(m,sign,frame)
    rng=random.Random(1123+fid)
    # preserve previous nonzero pivot and all four-point fixture labels.
    targ=[x[0] for x in zip(lab0,rows0)]+[x[0] for x in zip(lab1,rows1)]
    for z0 in range(60):
        ns=rng.choice([1,2]);soft=tuple(sorted(rng.sample(range(4),ns)))
        nh=rng.randint(0,4);hard=tuple(sorted(rng.sample(range(4,8),nh)))
        bb=tuple(sorted(rng.sample(range(8,24),12-ns-nh)))
        targ.append(soft+hard+bb)
    for tar in targ:
        row=[evD(tar)]+evF(tar)+evE(tar)
        if rankmod(expanded+[row])>len(expanded):
            expanded.append(row);labexp.append((fid,tar))
            print('expanded new soft pivot',fid,tar,row,flush=True)
    print('expanded rank after fixture',fid,len(expanded),flush=True)
    g40=[6,24,0,0,0]+[0]*len(elab);g31=[0,0,6,0,0]+[0]*len(elab)
    match=[x-2*y for x,y in zip(g40,g31)]
    if rankmod(expanded+[match,g40])==len(expanded)+int(rankmod(expanded+[match])>len(expanded)):
        # target already annihilates finite field matched kernel
        pass
print('expanded additional labels',elab)
print('expanded final soft rank',rankmod(expanded),'match',rankmod(expanded+[match]),'plus g40',rankmod(expanded+[match,g40]))
print('expanded modular soft kernel',kernelmod(expanded))
assert rankmod(allrows)==4 and kernelmod(allrows)==[[P-4,1,0,0,0]]
assert rankmod(expanded)==6 and rankmod(expanded+[match,g40])==6
assert rows0[0]==[P-3,P-12,24,P-12,P-6]
assert rows1[0]==[P-3,P-12,P-24,P-12,P-6]
assert rankmod(expanded)==6 and rankmod(expanded+[match,g40])==6
