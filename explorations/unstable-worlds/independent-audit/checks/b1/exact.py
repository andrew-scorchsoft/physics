"""Exact symbolic linearised operator. Entries: polynomials in a1,a2,a3 (metric), i1,i2,i3 (=1/a), b1,b2,b3 (flux), over Q.
Output pickles: M (28x28), C (rows), K, names. Independent sparse implementation of same equations as kk.py but exact."""
import itertools, pickle, sys
from flint import fmpq_mpoly_ctx, fmpq, Ordering
ctx=fmpq_mpoly_ctx.get(('a1','a2','a3','i1','i2','i3','b1','b2','b3'),Ordering.lex)
g=ctx.gens(); a_=g[:3]; i_=g[3:6]; b_=g[6:9]
ONE=ctx.constant(1); ZERO=ctx.constant(0)
def red(p):
    d={}
    for e,c in p.to_dict().items():
        e=list(e)
        for k in range(3):
            t=min(e[k],e[3+k]); e[k]-=t; e[3+k]-=t
        e=tuple(e); d[e]=d.get(e,0)+c
    return ctx.from_dict({k:v for k,v in d.items() if v!=0})
import numpy as np
from kk import f as fnum, ad as adnum, eta as etanum, SH, S3
q=lambda x: fmpq(round(float(x)*12),12)
f={}
for k in range(8):
    for i in range(8):
        for j in range(8):
            if fnum[k,i,j]: f[k,i,j]=q(fnum[k,i,j])
gd=[a_[k//2] for k in range(6)]; gi=[i_[k//2] for k in range(6)]
Gam={}
for k in range(6):
    for i in range(6):
        for j in range(6):
            s=ZERO
            if (k,i,j) in f: s+=gd[k]*f[k,i,j]
            if (i,j,k) in f: s-=gd[i]*f[i,j,k]
            if (j,k,i) in f: s+=gd[j]*f[j,k,i]
            s=red(s*gi[k]/2)
            if s!=0: Gam[k,i,j]=s
GamByK={}
for (k,i,j),v in Gam.items(): GamByK.setdefault(k,[]).append((i,j,v))
rho={}  # rho[m][j] -> list (k,val): T_m T_j = f^k_mj T_k
for (k,i,j),v in f.items(): rho.setdefault((i,j),[]).append((k,v))
def add(o,k,v):
    if k in o: o[k]=o[k]+v
    else: o[k]=v
def clean(o):
    r={}
    for k,v in o.items():
        v=red(v)
        if v!=0: r[k]=v
    return r
def cov(t):
    o={}
    for ix,v in t.items():
        idx,r=ix[:-1],ix[-1]
        for m in range(6):
            for (k,c) in rho.get((m,r),()): add(o,(m,)+idx+(k,),v*c)
        for s in range(len(idx)):
            for (m,n,G) in GamByK.get(idx[s],()):
                add(o,(m,)+idx[:s]+(n,)+idx[s+1:]+(r,),-G*v)
    return clean(o)
def lin(*terms):
    o={}
    for c,t in terms:
        for k,v in t.items(): add(o,k,v*c)
    return clean(o)
def perm(t,p):
    """new[idx]=t[idx permuted]: new index tuple n with n[j]=old[p[j]]"""
    return {tuple(k[p[j]] for j in range(len(p)))+k[len(p):]:v for k,v in t.items()}
def alt4(D):
    # f_mnpq = D_m A_npq - D_n A_mpq + D_p A_mnq - D_q A_mnp
    return lin((1,D),(-1,perm(D,(1,0,2,3))),(1,perm(D,(1,2,0,3))),(-1,perm(D,(1,2,3,0))))
F={}
sg=lambda p: 1 if sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))%2==0 else -1
pl=[(0,1),(2,3),(4,5)]
for i in range(3):
    j,k=[z for z in range(3) if z!=i]
    idx=pl[j]+pl[k]; val=b_[i]*i_[i]*a_[j]*a_[k]
    for p in itertools.permutations(range(4)): F[tuple(idx[z] for z in p)]=val*sg(p)
def up(idx,skip=()):
    v=ONE
    for s,x in enumerate(idx):
        if s not in skip: v=v*gi[x]
    return v
FF={}
for k,v in F.items(): add(FF,(k[0],k[0]),v*v*up(k,(0,)))
FF=clean(FF); S=red(sum((v*gi[k[0]] for k,v in FF.items()),ZERO))
F_by_tail={}
def apply_M(H,A):
    trH={}
    for (m,n,r),v in H.items():
        if m==n: add(trH,(r,),v*gi[m])
    trH=clean(trH); h=lin((fmpq(-2,3),trH))
    DH=cov(H);DDH=cov(DH)
    lap={};t1={}
    for (x,y,m,n,r),v in DDH.items():
        if x==y: add(lap,(m,n,r),v*gi[x])
        if x==n: add(t1,(y,m,r),v*gi[x])      # D^p D_m H_{n p}: DDH[p,m,n',p'] with first==last => (m,n')
    lap=clean(lap);t1=clean(t1)
    # note DDH[x,y,m,n]=D_x D_y H_mn ; x==n contracted => D^p D_y H_mp -> index (y,m)
    Ddh=cov(cov(h))
    dR=lin((fmpq(1,2),t1),(fmpq(1,2),perm(t1,(1,0))),(fmpq(-1,2),lap),(fmpq(-1,2),Ddh))
    f4=alt4(cov(A))
    d1={}; dS={}
    byt={}
    for k,v in F.items(): byt.setdefault(k[1:],[]).append((k[0],v))
    for (m,p,q_,s,r),v in f4.items():
        for (n,w) in byt.get((p,q_,s),()):
            c=v*w*gi[p]*gi[q_]*gi[s]
            add(d1,(m,n,r),c);add(d1,(n,m,r),c)
            if m==n: add(dS,(r,),2*c*gi[m])
    d2={}
    Hp={}
    for (p,s,r),v in H.items(): Hp.setdefault(p,[]).append((s,r,v*gi[p]*gi[s]))
    for (m,p,x,y),v in F.items():
        for (s,r,hv) in Hp.get(p,()):
            for n in range(6):
                w=F.get((n,s,x,y))
                if w is not None: add(d2,(m,n,r),-3*v*w*gi[x]*gi[y]*hv)
    for (m,n,r),v in H.items():
        if (m,n) in FF: add(dS,(r,),-4*FF[m,n]*v*gi[m]*gi[n])
    gdS={(m,m,r):v*gd[m] for (r,),v in dS.items() for m in range(6)}
    HS={k:v*S for k,v in H.items()}
    dT=lin((fmpq(1,12),d1),(fmpq(1,12),d2),(fmpq(-1,144),HS),(fmpq(-1,144),gdS))
    ME=lin((2,dR),(-2,dT))
    hF={k+(r,):v*w for k,v in F.items() for (r,),w in h.items()}
    y={}
    byf={}
    for k,v in F.items(): byf.setdefault(k[0],[]).append((k[1:],v))
    for (m,k,r),v in H.items():
        for (tl,w) in byf.get(k,()): add(y,(m,)+tl+(r,),v*w*gi[k])
    X=lin((1,f4),(fmpq(1,2),hF),(-1,y),(1,perm(y,(1,0,2,3))),(-1,perm(y,(1,2,0,3))),(1,perm(y,(1,2,3,0))))
    MA={}
    for (x,m,n,p,q_,r),v in cov(X).items():
        if x==m: add(MA,(n,p,q_,r),-v*gi[m])
    MA=clean(MA)
    C1={};
    for (x,m,n,r),v in DH.items():
        if x==m: add(C1,(n,r),v*gi[m])
    for k,v in cov(trH).items(): add(C1,k,v/3)
    byl={}
    for k,v in F.items(): byl.setdefault(k[1:],[]).append((k[0],v))
    for (n,p,q_,r),v in A.items():
        for (m,w) in byl.get((n,p,q_),()): add(C1,(m,r),-v*w*gi[n]*gi[p]*gi[q_]/6)
    C1=clean(C1)
    C2={}
    for (x,m,n,p,r),v in cov(A).items():
        if x==m: add(C2,(n,p,r),v*gi[m])
    return ME,MA,C1,clean(C2)
def todict(t): return {tuple(int(z) for z in ix):ctx.constant(q(t[tuple(ix)])) for ix in np.argwhere(np.abs(t)>1e-9)}
Hb=[todict(x) for x in SH];Ab=[todict(x) for x in S3]
basis=[(x,{}) for x in Hb]+[({},x) for x in Ab]
piv=[('H',next(iter(x))) for x in Hb]+[('A',next(iter(x))) for x in Ab]
def coords(H,A):
    # rref basis: pivot entry of each basis element =1 and zero in others
    c=[]
    for (t,k) in piv: c.append((H if t=='H' else A).get(k,ZERO))
    # verify
    H2=lin((1,H),*[(-c[i],Hb[i]) for i in range(12)]);A2=lin((1,A),*[(-c[12+i],Ab[i]) for i in range(16)])
    assert not H2 and not A2
    return [red(x) for x in c]
if __name__=="__main__":
    n=28
    M=[[None]*n for _ in range(n)];C={}
    for j,(H,A) in enumerate(basis):
        ME,MA,C1,C2=apply_M(H,A)
        c=coords(ME,MA)
        for i in range(n): M[i][j]=c[i]
        for k,v in C1.items(): C.setdefault(('1',)+k,[ZERO]*n)[j]=v
        for k,v in C2.items(): C.setdefault(('2',)+k,[ZERO]*n)[j]=v
    et={(x,y):q(etanum[x,y]) for x in range(8) for y in range(8) if etanum[x,y]}
    K=[[ZERO]*n for _ in range(n)]
    def tr(H):
        o={}
        for (m,k,r),v in H.items():
            if m==k:add(o,r,v*gi[m])
        return o
    for i in range(n):
        for j in range(n):
            s=ZERO;(H1,A1),(H2,A2)=basis[i],basis[j]
            for k,v in H1.items():
                for y in range(8):
                    if (k[-1],y) in et and k[:-1]+(y,) in H2: s+=v*H2[k[:-1]+(y,)]*gi[k[0]]*gi[k[1]]*et[k[-1],y]/4
            t1,t2=tr(H1),tr(H2)
            for x,v in t1.items():
                for y,w in t2.items():
                    if (x,y) in et: s+=v*w*et[x,y]/12
            for k,v in A1.items():
                for y in range(8):
                    if (k[-1],y) in et and k[:-1]+(y,) in A2: s+=v*A2[k[:-1]+(y,)]*gi[k[0]]*gi[k[1]]*gi[k[2]]*et[k[-1],y]/12
            K[i][j]=red(s)
    # reduce C rows: unique up to scalar
    rows=[];seen=set()
    for k in sorted(C,key=str):
        r=C[k]
        s1=tuple(str(x) for x in r); s2=tuple(str(-x) for x in r)
        if s1 in seen or s2 in seen: continue
        seen.add(s1);rows.append((k,r))
    pickle.dump({'M':[[x.to_dict() for x in r] for r in M],'C':[(k,[x.to_dict() for x in r]) for k,r in rows],'K':[[x.to_dict() for x in r] for r in K],'S':S.to_dict()},open('exact.pkl','wb'))
    print('S',S);print(len(rows))
    for k,r in rows: print(k,{j:str(x) for j,x in enumerate(r) if x!=0})
