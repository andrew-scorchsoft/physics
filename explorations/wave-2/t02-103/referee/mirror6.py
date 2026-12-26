"""Order Tr D^12F^4 again, with reflection symmetry really imposed.
usage: mirror6.py AUTHOR_SCRIPTS K label out.npz   (label 0: sixteen supercharges)
The basis functions (zmat, dodd, five-point rows) are the author's; the supersymmetry relations
among the 12 rotated and mirrored images of Z1, and the mirrored twelve-supercharge terms, are mine."""
import sys,time
sys.path.insert(0,sys.argv[1])
import higher3 as H, numpy as np, random, itertools
from higher3 import *
import ref6s
from ref6s import leftnull,psign,Kin as MK
ref6s.rnd=random.Random(4)
PP=ref6s.P;assert PP==H.P
Zl=[(1,2),(1,3),(1,4),(2,3),(3,4),(2,4)]
I0=[tuple(i for i in range(6) if L in Zl[i]) for L in(1,2,3,4)]
DI=[[(i+r)%6 for i in range(6)] for r in range(6)]+[[(r-i)%6 for i in range(6)] for r in range(6)]
def img(g):
    s=1;I=[]
    for J in I0:
        m=[g[i] for i in J];s*=psign(m);I.append(tuple(sorted(m)))
    return I,s
IM=[img(g) for g in DI]
def basisV(K):
    B=K.b;v1=[0]*6;v2=[0]*6;p,q=0,1
    v1[p],v1[q],v1[2]=B[q][2],B[2][p],B[p][q];v2[p],v2[q],v2[3]=B[q][3],B[3][p],B[p][q];return v1,v2
def w(K,I,v):
    i,j,l=I;return (v[i]*K.a[j][l]-v[j]*K.a[i][l]+v[l]*K.a[i][j])%PP
def rel12(k,rng,ims):
    K=MK([list(x) for x in k.la],[list(x) for x in k.lt]);v1,v2=basisV(K);rows=[];cache={}
    for I,s in ims:
        pol=[s]
        for J in I:
            if J not in cache:cache[J]=(w(K,J,v1),w(K,J,v2))
            x,y=cache[J];n=[0]*(len(pol)+1)
            for i,c in enumerate(pol):n[i]=(n[i]+c*x)%PP;n[i+1]=(n[i+1]+c*y)%PP
            pol=n
        rows.append(pol)
    N,rk=leftnull(rows);c=[rng.randrange(1,PP) for _ in N]
    return [sum(a*n[t] for a,n in zip(c,N))%PP for t in range(len(ims))]
def perm(k,g):return Kin([k.la[g[i]] for i in range(6)],[k.lt[g[i]] for i in range(6)])
RHO=[2,1,0,5,4,3]
def dsym(K,k,m,dt):
    T,sing,Sm,sel,mir=dt;out=dodd(K,k,m,T,sing,Sm,sel)
    if mir:
        T2=tuple(tuple(sorted(RHO[i-1]+1 for i in J)) for J in T);assert tuple(sorted(RHO[i-1]+1 for i in Sm))==tuple(Sm)
        s=order_sign(tuple(T)+(tuple(Sm),))*order_sign(T2+(tuple(Sm),))
        for J in list(T)+[Sm]:s*=psign([RHO[i-1] for i in J])
        o2=dodd(K,perm(k,RHO),m,T2,sing,Sm,sel);out=[(a+s*b)%PP for a,b in zip(out,o2)]
    return out
def run(K,lab,save,mirror=True,seed=8):
    random.seed(seed);rng=random.Random(seed);t0=time.time();na=len(fbasis(K));S=Sys(K,True);n5=S.nV+S.nQ
    one=stackK([kin(6)]);nGe=len(geven(K,one,1));evn=len(monos(list(range(9)),K+1));dt=None;ns=0;sel=None
    if lab:
        T,Sm=drop(lab);sing=singlets(Sm);ks=[kin(6) for _ in range({2:20,3:60,4:280,5:1000}.get(K,3300))]
        mir=mirror and lab==1;dt=(T,sing,Sm,None,mir)
        D=np.stack(dsym(K,stackK(ks),len(ks),dt),axis=1).astype(np.float64);sel=set(big.echelon(D));del D
        ns=len(sel);dt=(T,sing,Sm,sel,mir)
    if K>=4:
        kk=stackK([kin(6) for _ in range(evn+5)]);E=np.stack(vmonos([kk.s(*I) for I in PLANAR],K+1,evn+5),axis=1).astype(np.float64);ce=big.echelon(E);del E
    else:ce=list(range(evn))
    keep=np.array(list(range(nGe))+[nGe+i for i in ce]+list(range(nGe+evn,nGe+evn+ns+na)));n=n5+len(keep)
    print(f'K={K} label {lab} mirror {mirror}: seeds {ns}, unknowns {n} [{time.time()-t0:.0f}s]',flush=True)
    S.nC=-15;E=S.eqs();po=E.shape[0];ao=S.off[3];ix=np.concatenate([np.arange(n5+5),np.arange(n5+5,n5+5+min(po-n5-5,2*(nGe+15)))]);E=E[ix];po=len(E)
    ims=IM if mirror else IM[:6];nw=len(keep)-nGe//3+60 if not mirror else len(keep)+60
    if not mirror:nw=int(len(keep)*1.9)
    M=np.zeros((po+nw,n));M[:po,:n5+nGe]=E[:,:n5+nGe];M[:po,n-na:]=E[:,ao:ao+na];del E
    for st in range(0,nw,128):
        cnt=min(128,nw-st);ks=[]
        for i in range(cnt):
            q=(st+i)%5
            ks.append(good(kin(6,par_b=(1,4)) if q==0 else kin(6,par_a=(1,4)) if q==1 else kin(6)))
        W=np.array([rel12(k,rng,ims) for k in ks]);k=stackK(ks);t=0
        for r in range(len(ims)):
            kg=perm(k,DI[r]);z=zm(K,kg,cnt,dt);t=(t+W[:,r:r+1]*z)%PP
        M[po+st:po+st+cnt,n5:]=t[:,keep]
    print('matrix',M.shape,f'[{time.time()-t0:.0f}s]',flush=True)
    piv=big.echelon(M);r0=sum(p<n-na for p in piv);R=M[r0:len(piv),n-na:].astype(np.int64);R=rref(R.astype(object))[0] if len(R) else []
    print('  rank on non-a unknowns',r0,'of',n-na,'rows',M.shape[0],'; free four-gluon numbers',na-len(R),'of',na,'; relations',[[str(rat(c)) for c in r] for r in R],f'[{time.time()-t0:.0f}s]',flush=True)
    if save and len(R)<na:
        free=[i for i in range(na) if i not in [next(j for j in range(na) if r[j]) for r in R]];x=np.zeros(n)
        for j,i in enumerate(free):x[n-na+i]=[3,5,11,2][j]
        x=backsub(M,piv,x);full=np.zeros(n5+nGe+evn,dtype=np.int32);idx=np.concatenate([np.arange(n5),n5+keep[:len(keep)-ns-na]]);full[idx]=x[:n-ns-na].astype(np.int32)
        np.savez_compressed(save,K=K,lab=lab,mir=int(bool(dt and dt[4])),main=full,sel=np.array(sorted(sel),dtype=np.int32) if lab else np.zeros(0,dtype=np.int32),seeds=x[n-ns-na:n-na].astype(np.int32),a=x[n-na:].astype(np.int32))
def zm(K,k,m,dt):
    z=zmat(K,k,m,None)
    if not dt:return z
    na=len(fbasis(K));d=np.stack(dsym(K,k,m,dt),axis=1);return np.concatenate([z[:,:-na],d,z[:,-na:]],axis=1)
if __name__=="__main__":
    run(int(sys.argv[2]),int(sys.argv[3]),sys.argv[4] if len(sys.argv)>4 and sys.argv[4]!='-' else None,mirror='nomirror' not in sys.argv,seed=99 if 'seed2' in sys.argv else 8)
