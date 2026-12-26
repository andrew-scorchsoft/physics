"""Theorem I: hunt for a violation. E lower bound is certified: for any local q=A r,
E >= F(q) - log max_lam sum mu p/q(lam). Hill climbing over states and measurements."""
import numpy as np, sys, itertools, time
from scipy.linalg import expm
mode=sys.argv[1]; seed=int(sys.argv[2]); T=float(sys.argv[3])
rng=np.random.default_rng(seed)
def strat(m,k):
    S=np.array(list(itertools.product(range(k),repeat=m))); return np.eye(k)[S] # n,m,k
def ev(p,mu,SA,SB,it):  # p[x,y,a,b]
    nA,nB=len(SA),len(SB); m,k=SA.shape[1:]; n,l=SB.shape[1:]
    r=np.full((nA,nB),1/(nA*nB)); FA=SA.reshape(nA,-1); FB=SB.reshape(nB,-1)
    P=p.transpose(0,2,1,3).reshape(m*k,n*l); M=np.repeat(np.repeat(mu,k,0),l,1); W=M*P
    for i in range(it):
        q=FA.T@r@FB; G=FA@np.where(W>0,W/np.maximum(q,1e-300),0)@FB.T; r=r*G**1.6; r/=r.sum()
    q=FA.T@r@FB; G=FA@np.where(W>0,W/np.maximum(q,1e-300),0)@FB.T
    k_=W>0; F=(W[k_]*np.log2(P[k_]/q[k_])).sum(); return F-np.log2(G.max()),F
def gin(a,b): return rng.normal(size=(a,b))+1j*rng.normal(size=(a,b))
def isq(H):
    w,V=np.linalg.eigh(H); return (V/np.sqrt(w))@V.conj().T
def ent(r):
    w=np.linalg.eigvalsh(r); w=w[w>1e-14]; return -(w*np.log2(w)).sum()
cfg={'q2':(2,3,2,1),'q2m4':(2,4,2,1),'povm':(2,3,3,1),'q3':(3,3,3,1),'mix':(2,3,2,2),'q4':(4,3,4,1)}[mode]
d,m,k,rk=cfg; SA=strat(m,k); it=60 if d<4 else 40
def decode(v):
    s,A,B,lx,ly=v
    rho=s@s.conj().T; rho=rho/np.trace(rho).real
    def ms(A): return [ (lambda V:V)(X@isq(X.conj().T@X)) for X in A]  # k x d isometries, rank-one POVM
    VA,VB=ms(A),ms(B); mA=np.exp(lx-lx.max()); mB=np.exp(ly-ly.max()); return rho,VA,VB,np.outer(mA/mA.sum(),mB/mB.sum())
def val(v,it):
    rho,VA,VB,mu=decode(v); w,U=np.linalg.eigh(rho); p=np.zeros((m,m,k,k)); 
    psi=[(np.sqrt(max(w[i],0))*U[:,i]).reshape(d,d) for i in range(d*d) if w[i]>1e-13]
    for x in range(m):
        for y in range(m):
            for z in psi: p[x,y]+=abs(VA[x]@z@VB[y].T)**2
    R=rho.reshape(d,d,d,d); rB=np.einsum('iaib->ab',R); rA=np.einsum('aibi->ab',R)
    if len(psi)==1: chiB=chiA=ent(rB)
    else:
        def chi(R,V,r):
            s=0
            for e in V:
                b=np.einsum('i,iajb,j->ab',e,R,e.conj()); t=np.trace(b).real
                if t>1e-13: s+=t*ent(b/t)
            return ent(r)-s
        chiB=mu.sum(1)@[chi(R,V,rB) for V in VA]; chiA=mu.sum(0)@[chi(R.transpose(1,0,3,2),V,rA) for V in VB]
    lo,F=ev(p,mu,SA,SA,it); return lo/(.5*min(chiA,chiB)+1e-9),lo,F,min(chiA,chiB)
t0=time.time(); best=None; glob=(-1,)
while time.time()-t0<T:
    s=gin(d*d,rk) if rng.random()<.5 or rk>1 else (np.diag(np.exp(rng.normal(size=d)*.7)).reshape(d*d,1)+0j)
    if mode=='povm':
        s=(np.eye(2).reshape(4,1)+.1*gin(4,1)); an=lambda t:np.array([[np.cos(t),np.sin(t)],[-np.sin(t),np.cos(t)],[.05,.05]])+0j
    v=[s,[gin(k,d) for _ in range(m)],[gin(k,d) for _ in range(m)],rng.normal(size=m)*.3,rng.normal(size=m)*.3]
    if mode=='povm': v[1]=[an(t)+.05*gin(3,2) for t in (0,.785,.39)]; v[2]=[an(t)+.05*gin(3,2) for t in (.39,-.39,1.1)]
    if mode=='q4' and seed>=10:  # start at the magic square: rows and columns of Pauli products, noise .02*(seed-10)
        from msq import RA,RB
        e=.02*(seed-10); v=[np.eye(4).reshape(16,1)+e*gin(16,1),[X+e*gin(4,4) for X in RA],[X+e*gin(4,4) for X in RB],np.zeros(3),np.zeros(3)]
    c=val(v,it); h=.5 if seed<10 else .05; t1=time.time(); fail=0
    while time.time()-t0<T and h>1e-3 and time.time()-t1<T/3:
        u=[v[0]+h*gin(*v[0].shape)*rng.integers(0,2)*abs(v[0]).max(),[X+h*gin(k,d)*rng.integers(0,2) for X in v[1]],[X+h*gin(k,d)*rng.integers(0,2) for X in v[2]],v[3]+h*rng.normal(size=m)*rng.integers(0,2),v[4]+h*rng.normal(size=m)*rng.integers(0,2)]
        e=val(u,it)
        if e[0]>c[0]: v,c=u,e; h*=1.3; fail=0
        else:
            fail+=1
            if fail>12: h*=.7; fail=0
    if c[0]>glob[0]: glob=c; best=v
g=val(best,3000 if d<4 else 1000)
print(mode,seed,"best E/(cap)=%.4f certified E in [%.5f, %.5f], min chi=%.4f"%g)
