"""Most general quartic potential + general non-minimal delta(fermion) : null space at fixed (rephased) cubic couplings.
Bosonic derivatives done by exact-ish complex step (central difference on quartics via polynomial interpolation is exact up to rounding)."""
import numpy as np
from zm import *
from verifyA import coeffs,susy
tr=np.trace
def Eop(a):
    out=[]
    for c in range(3):
        E=0
        for m in range(4):
            for n in range(4):
                sb=(sigb[m]@sig[n]-sigb[n]@sig[m])/2; E=E+.5*tr(tau[c].T@sb)*comm(a[m],a[n])
        out.append(E)
    return np.array(out)
def bos(B):
    chi,a,w,wb=B; k=len(chi[0]); X2=sum(x@x for x in chi); W=moment(a,w,wb,0); W0=np.einsum('xj,xi->ij',wb,w); E=Eop(a)
    d={}
    d['chi4:Tr aabb']=tr(X2@X2); d['chi4:Tr abab']=sum(tr(x@y@x@y) for x in chi for y in chi)
    d['[chi,a]^2']=sum(tr(comm(x,y)@comm(x,y)) for x in chi for y in a)
    d['[a,a]^2']=sum(tr(comm(x,y)@comm(x,y)) for x in a for y in a)
    d['W[a,a]']=sum(tr(W[c]@E[c]) for c in range(3))
    d['wb chi chi w']=tr(W0@X2)
    d['tr B^2=TrW0^2']=tr(W0@W0); d['(tr B)^2=(TrW0)^2']=tr(W0)**2
    return d
def bos_multi(B):   # extra-boundary structures, optional
    chi,a,w,wb=B; X2=sum(x@x for x in chi); W0=np.einsum('xj,xi->ij',wb,w); t=np.array([tr(x) for x in chi])
    return {'(Tr chi^2)^2':tr(X2)**2,'(Tr chi_a chi_b)^2':sum(tr(x@y)**2 for x in chi for y in chi),'Trchi^2 TrW0':tr(X2)*tr(W0),
     '(Trchi)^2 TrW0':(t@t)*tr(W0),'Trchi_a Tr chi_a W0':sum(u*tr(x@W0) for u,x in zip(t,chi)),'(Trchi_a)^2 Trchi^2':(t@t)*tr(X2),
     'Trchi_a Tr chi_a chi^2':sum(u*tr(x@X2) for u,x in zip(t,chi)),'(Trchi)^4':(t@t)**2,'TrchiaTrchibTrchiachib':sum(u*s*tr(x@y) for u,x in zip(t,chi) for s,y in zip(t,chi))}
def grad(fun,B):
    base=[np.array(b,complex) for b in B]; G=None; names=list(fun(B))
    # quartic polynomial in one entry: derivative exact from 5-pt stencil
    st=[(-2,1/12),(-1,-8/12),(1,8/12),(2,-1/12)]; out={n:[np.zeros(b.shape,complex) for b in base] for n in names}
    for q,b in enumerate(base):
        for i in range(b.size):
            old=b.flat[i]
            for h,cf in st:
                b.flat[i]=old+h; d=fun(base)
                for n in names: out[n][q].flat[i]+=cf*d[n]
            b.flat[i]=old
    return out
def ferm(ix,B,multi):
    chi,a,w,wb=B;k=ix.k; I=np.eye(k); I4=np.eye(4); X2=sum(x@x for x in chi); W=moment(a,w,wb,0); W0=np.einsum('xj,xi->ij',wb,w); E=Eop(a)
    F={}
    def L(name,T): X=np.zeros((8,ix.n),complex); X[:,ix.sl('lam')]=T.reshape(8,-1); F['dlam '+name]=X
    cc=sum(np.einsum('AB,ij->ABij',Sig[p]@Sib[q],comm(chi[p],chi[q])) for p in range(6) for q in range(6))
    sing=lambda M:np.einsum('ij,xy,AB->xAyBij',M,np.eye(2),I4); trip=lambda M:np.einsum('cij,cyx,AB->xAyBij',M,tau,I4)
    L('[chi,chi]',np.einsum('BAij,xy->xAyBij',cc,np.eye(2))); L('chi^2',sing(X2)); L('[a,a]',trip(E)); L('W^c',trip(W)); L('W0',sing(W0))
    L('TrW^c 1',trip(np.array([tr(x)*I for x in W]))); L('TrW0 1',sing(tr(W0)*I))
    def P(nm,name,T): X=np.zeros((8,ix.n),complex); X[:,ix.sl(nm)]=T.reshape(8,-1); F['d'+nm+' '+name]=X
    a2=np.einsum('mxy,mij->xyij',sig,a)
    P('th','[chi,a]',np.einsum('aBA,yx,abyij->xAbBij',Sib,eh,np.array([[[comm(c,a2[b,y]) for y in range(2)] for b in range(2)] for c in chi])))
    P('mu','chi w',np.einsum('aBA,yx,aij,yj->xABi',Sib,eh,chi,w)); P('mub','wb chi',np.einsum('aBA,xj,aji->xABi',Sib,wb,chi))
    if multi:
        t=np.array([tr(x) for x in chi]); L('Tr chi^2 1',sing(tr(X2)*I)); L('(Trchi)^2',sing((t@t)*I)); L('Trchi_a chi_a',sing(sum(u*x for u,x in zip(t,chi))))
        AS=sum(np.einsum('AB,ij->ABij',(Sig[p]@Sib[q]-Sig[q]@Sib[p])/2*t[p],chi[q]) for p in range(6) for q in range(6)); L('Trchi_[a chi_b]',np.einsum('BAij,xy->xAyBij',AS,np.eye(2)))
        P('mu','Trchi w',np.einsum('aBA,yx,a,yi->xABi',Sib,eh,t,w)); P('mub','wb Trchi',np.einsum('aBA,xi,a->xABi',Sib,wb,t))
    return F
def run(k,c,C,multi=False,seed=3,ns=4,verbose=True):
    rng=np.random.default_rng(seed); ix=Idx(k); r,_=susy(c,C); rows=[]
    for _ in range(ns if k>1 else 4):
        B=rnd(k,rng,2); g=grad(bos,B)
        if multi: g.update(grad(bos_multi,B))
        D=variations(ix,r); K=structures(ix,*B); A=sum(c[n]*anti(K[n]) for n in K); cols=[]
        for n,G in g.items(): cols.append(sum(np.einsum('i,xiI->xI',G[q].reshape(-1),D[nm]) for q,nm in enumerate(['chi','a','w','wb'])).ravel())
        F=ferm(ix,B,multi)
        for n in F: cols.append((F[n]@A).ravel())
        rows.append(np.array(cols).T)
    M=np.concatenate(rows); names=list(g)+list(F); sc=np.linalg.norm(M,axis=0); sc[sc==0]=1; U,s,V=np.linalg.svd(M/sc,full_matrices=False)
    N=(V[s<1e-9*s[0]].conj()/sc)
    # order columns so that pivots are w^4 entries last
    if len(N):
        R=rref(N)
    else: R=N
    if verbose:
        print(f'k={k} C={C} multi={multi} singular tail',np.sort(s)[:len(N)+2]/s[0],' null dim',len(N))
        for row in R: print('   ',{n:complex(np.round(x,5)) for n,x in zip(names,row) if abs(x)>1e-7})
    return names,R
if __name__=='__main__':
    C=2.0
    print('SUSY fermion phases'); 
    for k in (2,3): run(k,coeffs(C,'susy'),C)
    run(1,coeffs(C,'susy'),C)
    print('allowing extra-boundary (multi-trace) chi structures'); run(2,coeffs(C,'susy'),C,multi=True); run(3,coeffs(C,'susy'),C,multi=True,ns=3)
    print('PRINTED phases (c_m=-2i,c1=c2=i-type)'); run(2,coeffs(C,'printed'),C)
    print('I1 -> -I1'); run(2,coeffs(C,'flipI1'),C)
