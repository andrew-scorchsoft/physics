"""Congruence between the pinned sampler (newmc.py, C=1) and my own integer model; reads off invariants (I1,I2) and V."""
import numpy as np, itertools, sys
from model import *
src=open(__import__('runpy').run_path('../paths.py')['SAMPLER']).read().split('eye = np.eye(44)')[0]
ns={}; exec(src,ns); lin,quad,S,T,sig,ep,split=[ns[k] for k in ('linear','quad','S','T','sig','ep','split')]
# duality phase: 1/2 eps S_i = e * conj(S_i)?
E4=np.zeros((4,)*4); 
for q,s in eps4.items(): E4[q]=s
for i in range(6): 
    d=.5*np.einsum('abcd,cd->ab',E4,S[i]); r=[z for z in (1,-1) if np.allclose(d,z*S[i].conj())]; print('S',i,'dual sign',r,end='; ')
print()
def boson(x):
    """my complex bosons as linear function of sampler x"""
    a,h,w=split(np.asarray(x,float)); z=np.zeros(nb,complex)
    X=np.einsum('iab,it,tkl->abkl',S,h,T)
    for P,(A,Bb) in enumerate(pairs):
        for g,(i,j) in enumerate(gl): z[B['X',P,g]]=X[A,Bb,i,j]
    aa=np.einsum('mst,mu,ukl->stkl',sig,a,T[:3]); e_=np.array([[0,1],[-1,0]]); aa=np.einsum('sb,btkl,tc->sckl',e_.T,aa,e_.T)
    for al in range(2):
        for ad in range(2):
            m=aa[al,ad]; z[B['a',al,ad,0]],z[B['a',al,ad,1]],z[B['a',al,ad,2]]=m[0,1],m[1,0],m[0,0]
    wt_=ep@w.conj()
    # lambda^i T w_i U ; my w-type (row) and wb-type(col)
    for ad in range(2):
        for i in range(2): z[B['wb',ad,i]]=(e_@w)[ad,i]; z[B['w',ad,i]]=(e_@wt_)[ad,i]
    return z
# fermion map: psi_sampler rows -> my rows : theta^{s A t}, lambda^{s A t}, U^{A k}, V^{A k}
def fermion():
    L=np.zeros((nf,72),complex)  # my = L * sampler
    for s in range(2):
        for A in range(4):
            for t in range(4):
                for g,(i,j) in enumerate(gl): L[F['l',s,A,g],24+16*s+4*A+t]=T[t][i,j]
            for t in range(3):
                m=T[t]; 
                for g,v in enumerate((m[0,1],m[1,0],m[0,0])): L[F['t',s,A,g],12*s+3*A+t]=v
    for A in range(4):
        for k in range(2): L[F['m',A,k],56+2*A+k]=1; L[F['mb',A,k],64+2*A+k]=1
    return L
L=fermion()
# sampler contraction: my blocks need eps rotations on spin index: solve for block coefs after spin twist
eps=np.array([[0,1],[-1,0]])
def twist(sp_t,sp_l):
    R=np.eye(nf,dtype=complex)
    for A in range(4):
        for g in range(4):
            idx=[F['l',s,A,g] for s in range(2)]; R[np.ix_(idx,idx)]=sp_l
        for g in range(3):
            idx=[F['t',s,A,g] for s in range(2)]; R[np.ix_(idx,idx)]=sp_t
    return R
def Mb(z,b):
    M=np.zeros((nf,nf),complex)
    for (i,f,g),v in b.items(): M[f,g]+=v*z[i]
    return M
E=np.eye(44)
best=None
for sp_t,sp_l,swap in [(np.eye(2),np.eye(2),0)]:
    R=twist(sp_t,sp_l)@L
    if swap:
        P=np.eye(nf)[[F[('mb' if f[0]=='m' else 'm' if f[0]=='mb' else f[0]),*f[1:]] for f in fer]]; R=P@R
    AtA=0;Atb=0;bb=0
    for x in E:
        z=boson(x); cols=np.stack([(R.T@Mb(z,b)@R).ravel() for b in BL],1); y=lin(x).ravel()
        AtA=AtA+cols.conj().T@cols; Atb=Atb+cols.conj().T@y; bb+=np.vdot(y,y).real
    c=np.linalg.lstsq(AtA,Atb,rcond=None)[0]; res=bb-np.vdot(Atb,c).real
    print('twist',sp_t[0,0],sp_l[0,0],swap,'residual',round(res,9),'c',np.round(c,6))
    if best is None or res<best[0]: best=(res,c,R)
res,c,R=best; c1,c2,c3,c4,c5,c6=c
print('RESIDUAL',res,'c=',c); I1=c1*c2/c4**2; I2=c1*c3/(c5*c6); print('I1',I1,'I2',I2,'|det R|',abs(np.linalg.det(R)),'det',np.linalg.det(R))
# potential prediction: V = k*(16 I1^2 V1 -8 I1 V2 +32 I1^2/I2 V3 +4 I1^2/I2^2 V4 -4 I1/I2 V5 + V6)
ev=lambda P,z:sum(v*np.prod([z[i] for i in m]) for m,v in P.items())
rng=np.random.default_rng(0); y=np.array([16*I1**2,-8*I1,32*I1**2/I2,4*I1**2/I2**2,-4*I1/I2,1])
A=[];b=[]
for _ in range(30):
    x=rng.normal(size=44); z=boson(x); A.append([ev(P,z) for P in VV]); b.append((quad(x)**2).sum())
A=np.array(A);b=np.array(b); fit=np.linalg.lstsq(A,b.astype(complex),rcond=None)[0]
print('fitted V coefs from sampler quad:',np.round(fit,10),'residual',abs(A@fit-b).max()); print('ratio to susy prediction:',np.round(fit/y,10))
