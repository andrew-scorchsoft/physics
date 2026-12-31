"""Random tree configurations for U(k): my own fermion pencil in the tree basis. Checks (a) every |M_ab|<=P w_a w_b, (b) |Pf|<=P prod w,
(c) worst total exponent. Block constants from map_newmc (c=(-1,-1,-2,-1,1,1)); phases irrelevant for bounds but this is the susy pencil."""
import numpy as np, sys, itertools
from model import pairs,eps4
import sys; sys.path.insert(0,'..'); from paths import SAMPLER as SRC
ns={}; exec(open(SRC).read().split('def split')[0],ns); S,sig,ep=ns['S'],ns['sig'],ns['ep']
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
cn=lambda *sh:(rng.normal(size=sh)+1j*rng.normal(size=sh))/2**.5
def pencil(a,h,w,Tth,Tl):
    """same tensor formula as sampler, arbitrary k and arbitrary ortho hermitian bases Tth (n), Tl (m)"""
    k=a.shape[1]; n,m=len(Tth),len(Tl); Nt,Nl=8*n,8*m; N=Nt+Nl+8*k; M=np.zeros((N,N),complex); kr=np.kron
    adj=lambda A,U,V:np.einsum('uij,jk,vki->uv',U,A,V)-np.einsum('uij,vjk,ki->uv',U,V,A)
    for i in range(6):
        M[:Nt,:Nt]-=kr(kr(ep,S[i]),adj(h[i],Tth,Tth)); M[Nt:Nt+Nl,Nt:Nt+Nl]+=kr(kr(ep,S[i].conj()),adj(h[i],Tl,Tl))
        M[Nt+Nl:Nt+Nl+4*k,Nt+Nl+4*k:]-=2*kr(S[i],h[i])
    for i in range(4): M[:Nt,Nt:Nt+Nl]-=kr(kr(sig[i],np.eye(4)),adj(a[i],Tth,Tl))
    for j in range(4):
        for i in range(2):
            r=slice(Nt+(4*i+j)*m,Nt+(4*i+j+1)*m); o=Nt+Nl
            M[r,o+k*j:o+k*(j+1)]=np.einsum('tkl,l->tk',Tl,w[i]); M[r,o+4*k+k*j:o+4*k+k*(j+1)]=np.einsum('k,tkj->tj',(ep@w.conj())[i],Tl)
    return M-M.T
class Conf:
    def __init__(s,k):
        s.k=k; s.a=np.zeros((4,k,k),complex); s.h=np.zeros((6,k,k),complex); s.w=np.zeros((2,k),complex)
        s.th=[]; s.la=[]; s.wmu=np.ones(k); s.exp=0; s.logvol=0; s.desc=''
    def ind(s,A): d=np.zeros(s.k); d[list(A)]=1; return d
    def shift(s,A,x): s.a[:]+=x[:4,None,None]*np.diag(s.ind(A)); s.h[:]+=x[4:,None,None]*np.diag(s.ind(A))
    def off(s,cl,sc):
        for A,B in itertools.combinations(cl,2):
            for i in A:
                for j in B:
                    y=cn(10)/sc
                    for m in range(10):
                        X=s.a[m] if m<4 else s.h[m-4]; X[i,j]+=y[m]; X[j,i]+=np.conj(y[m])
                    for t in (1,1j):
                        E=np.zeros((s.k,s.k),complex); E[i,j]=t/2**.5; E[j,i]=np.conj(t)/2**.5
                        s.th.append((E,sc**.5)); s.la.append((E,sc**.5))
    def rel(s,cl,sc,lam):   # orthonormal relative traces
        q,_=np.linalg.qr(np.array([s.ind(A)/len(A)**.5 for A in cl]).T); V=np.array([s.ind(A) for A in cl]).T; one=V.sum(1)
        P=V@np.linalg.pinv(V)-np.outer(one,one)/one.sum(); w_,U=np.linalg.eigh(P); 
        for u in U[:,w_>.5].T:
            s.th.append((np.diag(u).astype(complex),sc**-1.5)); 
            if lam: s.la.append((np.diag(u).astype(complex),sc**-1.5))
    def far(s,A,scs):   # 10-dim block
        if len(A)==1: return
        q=rng.integers(2,len(A)+1); cl=part(A,q); sc=scs[0]; s.desc+=f'T{q}@{sc:g}'
        for B in cl: s.shift(B,sc*rng.normal(size=10))
        s.off(cl,sc); s.rel(cl,sc,True); s.exp+=0; s.lw(-14*(q-1),sc)
        for B in cl: s.desc+='('; s.far(B,scs[1:]); s.desc+=')'
    def lw(s,e,sc): s.logvol+=e*np.log(sc)
    def near(s,A,scs):
        if len(A)==1 and (rng.random()<.5 or not len(scs)):
            i=A[0]; s.w[:,i]+=cn(2); s.shift(A,np.r_[np.zeros(4),rng.normal(size=6)]); E=np.zeros((s.k,)*2,complex);E[i,i]=1; s.la.append((E,1.)); s.desc+='n'; return
        while True:
            c=rng.integers(1,len(A)+1); q=rng.integers(0,c+1); p=c-q
            if (p,q)!=(1,0): break
        cl=part(A,c); sc=scs[0]; s.desc+=f'N{p}{q}@{sc:g}'
        for j,B in enumerate(cl):
            x=sc*rng.normal(size=10); 
            if j<p: x[4:]=0
            s.shift(B,x)
        s.off(cl,sc); s.rel(cl,sc,False); s.lw(-8*(p+q-1)-6*q,sc)
        for j,B in enumerate(cl):
            s.desc+='('
            if j<p: s.near(B,scs[1:])
            else:
                s.w[:,B]+=cn(2,len(B))/sc; s.wmu[B]=sc**.5; s.la.append((np.diag(s.ind(B)/len(B)**.5).astype(complex),sc**-1.5)); s.desc+='f'; s.far(B,scs[1:])
            s.desc+=')'
def part(A,c):
    A=list(rng.permutation(A)); cut=sorted(rng.choice(np.arange(1,len(A)),c-1,replace=False)) if c>1 else []
    return [sorted(map(int,z)) for z in np.split(np.array(A),cut)]
if __name__=="__main__":
    k=int(sys.argv[1]); N=int(sys.argv[3]); worst=[]
    for t in range(N):
        L=rng.choice([3,10,30,100,1000]); f=np.r_[1,rng.choice([3,10,100],2*k)]
        scs=np.sort(3*np.cumprod(rng.choice([2,3,6] if k>2 else [3,10],2*k)))[::-1].astype(float); scs=scs[rng.integers(k,2*k):] if rng.random()<.7 else scs[-k-1:]
        
        while len(scs)<k+1: scs=np.r_[scs[0]*rng.choice([5,20]),scs]
        c=Conf(k); c.near(list(range(k)),scs)
        Tt,wt=zip(*c.th) if c.th else ((),()); Tl,wl=zip(*c.la)
        assert len(Tt)==k*k-1 and len(Tl)==k*k,(len(Tt),len(Tl),c.desc)
        M=pencil(c.a,c.h,c.w,np.array(Tt).reshape(-1,k,k),np.array(Tl)); W=np.r_[np.tile(wt,8),np.tile(wl,8),np.tile(c.wmu,8)]
        M=np.where(abs(M)<1e-13*abs(M).max(),0,M); R=M/np.outer(W,W); sg,ld=np.linalg.slogdet(R)
        P=max(np.abs(R).max(),1); iv=np.abs(np.linalg.inv(R)).max() if ld>-600 else np.nan
        worst.append((np.abs(R).max(),ld/2,ld/2+np.log(iv),scs[0],c.desc))
    m=sorted(worst,key=lambda z:-z[0])
    print(f'k={k} configs {N}: max|M_ab|/(w_a w_b) =',round(m[0][0],2),m[0][4]); 
    lp=np.array([z[1] for z in worst]); sc=np.log10([z[3] for z in worst]); mn=np.array([z[2] for z in worst])
    for lo,hi in ((0,2),(2,3.5),(3.5,5),(5,20)):
        u=(sc>=lo)&(sc<hi)
        if u.sum(): print(f'  root scale 1e{lo}-1e{hi}: n={u.sum()} max ratio {max(z[0] for z,b in zip(worst,u) if b):.2f}; log|Pf|/prod w: max {lp[u].max():.1f} median {np.median(lp[u]):.1f} min {lp[u].min():.1f}; log max 2-deleted minor/prod w(all but 2): max {np.nanmax(mn[u]):.1f}')
    for z in worst[:6]: print('  e.g.',z[4],round(z[0],2),round(z[1],1))
