"""Tests of the power-counting lemmas.
A: on M=mu^{-1}(zeta), two-scale configurations of k=3: decay of L^{-1/2}C(e_a,.) and of curvature.
B: full D(-1)/D3 fermion matrix (k=2,3): log-slope of |Pf| along every escape channel vs predicted bound."""
import os
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v]='1'
import numpy as np
from geom import *
rng=np.random.default_rng(5)
def Cnorm(s,y,ea):
    L,G,H,lm,D=s.geometry(y);w,U=np.linalg.eigh(L);Lm=U@np.diag(w**-.5)@U.T
    e=H.T@(H@ea);e/=np.linalg.norm(e);out=0
    A=[]
    for f in H:
        A.append([2*np.einsum('aij,ji->a',s.T,m).real for m in s.bil(e,f)]+[np.array([f@s.l(e,t) for t in s.T])])
    A=np.array(A)@Lm
    return np.linalg.norm(A,axis=2).max(),np.linalg.norm(H.T@(H@ea)-ea)
s=Sp(3)
print('A: outer s, inner r : max|L^-1/2 C(e_a,.)|*s_a^2 , |T-PT|*s_a^2')
for S,r in ((10,1),(30,1),(100,1),(100,10),(300,10),(1000,30)):
    d=np.array([.6,.8j]);y=point(s,[r*np.array([.5,0]),-r*np.array([.5,0]),S*d])
    def rel(v,D):
        y0=s.pack(np.diag(np.array(D)*v[0]),np.diag(np.array(D)*v[1]),np.zeros(3),np.zeros(3));return y0/np.linalg.norm(y0)
    v=np.array([.3+.1j,-.5+.7j])
    a1=Cnorm(s,y,rel(v,[1,1,-2]));a2=Cnorm(s,y,rel(v,[1,-1,0]))
    print(S,r,'outer',a1[0]*S**2,a1[1]*S**2,' inner',a2[0]*r**2,a2[1]*r**2)
# B
sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1.,-1]).astype(complex);I2=np.eye(2)
sig=[I2.astype(complex),1j*sx,1j*sy,1j*sz]
eps=np.array([[0,1],[-1,0]],complex)
# Sigma^a_{AB}: antisymmetric 4x4 with  phi_{12}=z1,phi_34=z1*,phi_13=z2,phi_42=z2*,phi_14=z3,phi_23=z3*
def Sg(ch):
    z=[ch[0]+1j*ch[1],ch[2]+1j*ch[3],ch[4]+1j*ch[5]];p=np.zeros((4,4),complex)
    for (i,j),v in {(0,1):z[0],(2,3):z[0].conjugate(),(0,2):z[1],(3,1):z[1].conjugate(),(0,3):z[2],(1,2):z[2].conjugate()}.items(): p[i,j]=v;p[j,i]=-v
    return p
SA=[Sg(np.eye(6)[a]) for a in range(6)]
SB=[np.linalg.inv(m).T for m in SA]           # conjugate matrices (up to sign), couple lambda
def fermi(k,a,ch,w):    # a:4 x k x k, ch:6 x k x k, w:2 x k complex  -> antisymmetric matrix
    T=herm_basis(k);Kk=k*k
    ad=lambda M: np.einsum('aij,jk,bki->ab',T,M,T)-np.einsum('aij,bjk,ki->ab',T,T,M)   # Tr t_a [M,t_b]
    adT=lambda M: ad(M)
    nth=8*(Kk-1);nl=8*Kk;nm=4*k
    N=nth+nl+2*nm;F=np.zeros((N,N),complex)
    th=lambda al,A,c:(al*4+A)*(Kk-1)+c
    A_=[ad(M) for M in ch];Q=np.zeros((N,N),complex)
    n1=Kk-1
    big=sum(np.kron(np.kron(eps,SA[a_]),A_[a_][:n1,:n1]) for a_ in range(6));Q[:nth,:nth]+=big/2
    big=sum(np.kron(np.kron(eps,SB[a_]),A_[a_]) for a_ in range(6));Q[nth:nth+nl,nth:nth+nl]+=big/2
    amat=sum(np.kron(np.kron(eps@sig[m],np.eye(4)),ad(a[m])[:n1,:]) for m in range(4));Q[:nth,nth:nth+nl]+=amat
    o=nth+nl
    Q[o:o+nm,o+nm:]+=sum(np.kron(SA[a_],ch[a_]) for a_ in range(6))       # mubar_A,i chi_ij mu_B,j
    for al in range(2):
        for A in range(4):
            for c in range(Kk):
                j=nth+(al*4+A)*Kk+c
                Q[o+A*k:o+A*k+k,j]+= T[c]@w[al]*1.0           # mubar^A lambda w
                wb=(eps@w.conj())[al]
                Q[o+nm+A*k:o+nm+A*k+k,j]+= (wb@T[c])
    return Q-Q.T
def gl(k,rad): 
    m=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k));return rad*(m+m.conj().T)/2
def sample(k,s_,mode):
    a=np.zeros((4,k,k),complex);ch=np.zeros((6,k,k),complex);w=(rng.normal(size=(2,k))+1j*rng.normal(size=(2,k)))
    off=np.ones((k,k))-np.eye(k)
    for m in range(4): a[m]=gl(k,1.)*(off/s_)
    for m in range(6): ch[m]=gl(k,1.)*(off/s_)+np.diag(rng.normal(size=k))
    pos=rng.normal(size=(k,10));pos/=np.linalg.norm(pos,axis=1)[:,None]
    if mode=='near':  # separated along the brane
        for m in range(4): a[m]+=np.diag(s_*pos[:,m]*1.5)
    if mode=='far':   # all off the brane, separated
        for m in range(4): a[m]+=np.diag(s_*pos[:,m])
        for m in range(6): ch[m]=gl(k,1.)*(off/s_)+np.diag(s_*pos[:,4+m]); 
        w/=s_
    if mode=='onefar': # first on brane, rest far
        far=np.arange(k)>0
        for m in range(4): a[m]+=np.diag(s_*pos[:,m])
        for m in range(6): ch[m]+=np.diag(s_*pos[:,4+m]*far)
        w=w/np.where(far,s_,1.)
    for m in range(4): a[m]-=np.trace(a[m])/k*np.eye(k)
    return a,ch,w
print('B: slope of log|Pf| ; bound = 16*pairs+4*far - (3/2)*zero modes')
for k in (1,2,3):
    pairs=k*(k-1)//2
    for mode,b in (('near',16*pairs-12*(k-1)),('onefar',16*pairs+4*(k-1)-12*(k-1)-12*(k-1)),('far',16*pairs+4*k-12*(k-1)-12*k)):
        if k==1 and mode!='far': continue
        L=[]
        for s_ in (1e2,1e3,1e4):
            v=[]
            for sd in range(12):
                rng=np.random.default_rng(sd);v.append(np.linalg.slogdet(fermi(k,*sample(k,s_,mode)))[1]/2)
            L.append(np.mean(v))
        print(k,mode,'measured',np.diff(L)/np.log(10),'bound',b)
