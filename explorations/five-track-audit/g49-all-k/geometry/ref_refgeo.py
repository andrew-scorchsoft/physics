"""Referee's own code. Centred ADHM quotient, N=1. Curvature by the MONAD formula (complex linear algebra),
TM = horizontal subbundle H of P x_{U(k)} V;  R = P rho(F) P + II_u^* II_v - II_v^* II_u.   Not copied from agentK."""
import os
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v]='1'
import numpy as np, ctypes, itertools
def mats(k):
    # orthonormal basis (complex) of gl(k): elementary matrices
    return np.eye(k*k).reshape(k*k,k,k).astype(complex)
def solve(q,t=1.):
    """q: k x 2 complex positions (centred). returns A,B,x with [A,A+]+[B,B+]+xx+=t, y=0. Newton on h Hermitian. start from Newton-type basis"""
    k=len(q);A=np.diag(q[:,0]).astype(complex);B=np.diag(q[:,1]).astype(complex);x=np.ones(k,complex)*np.sqrt(t)
    E=mats(k);c=lambda a,b:a@b-b@a
    for it in range(500):
        m=c(A,A.conj().T)+c(B,B.conj().T)+np.outer(x,x.conj())-t*np.eye(k)
        if np.abs(m).max()<1e-12+3e-15*(np.abs(q)**2).max(): break
        # derivative wrt z->z+l_z(h): L h (h Hermitian), d m = 2 * l^* l h
        cols=np.array([np.concatenate([c(e,A).ravel(),c(e,B).ravel(),e@x]) for e in E]).T
        L=cols.conj().T@cols
        h=np.linalg.solve(L,-m.ravel()/2).reshape(k,k);h=(h+h.conj().T)/2
        n=np.abs(np.linalg.eigvalsh(h)).max();st=min(1,.8/n if n>0 else 1)
        w,U=np.linalg.eigh(h*st);g=(U*np.exp(w))@U.conj().T;gi=(U*np.exp(-w))@U.conj().T
        A=g@A@gi;B=g@B@gi;x=g@x
    else: raise RuntimeError('nc')
    A=A-np.trace(A)/k*np.eye(k);B=B-np.trace(B)/k*np.eye(k)
    return A,B,x
def lin(k,z):
    """l_z: gl(k)->V=(A,B,x,y) and beta_z=d mu_C : V->gl(k), complex linear, V coords orthonormal"""
    A,B,x,y=z;E=mats(k);c=lambda a,b:a@b-b@a
    l=np.array([np.concatenate([c(e,A).ravel(),c(e,B).ravel(),e@x,-y@e]) for e in E]).T
    n=2*k*k+2*k;b=np.zeros((k*k,n),complex);I=np.eye(k)
    for j,e in enumerate(E):
        b[:,j]=c(e,B).ravel();b[:,k*k+j]=c(A,e).ravel()
    for i in range(k):
        b[:,2*k*k+i]=np.outer(I[i],y).ravel();b[:,2*k*k+k+i]=np.outer(x,I[i]).ravel()
    return l,b
def un(k,v): 
    kk=k*k;return v[:kk].reshape(k,k),v[kk:2*kk].reshape(k,k),v[2*kk:2*kk+k],v[2*kk+k:]
def rho(k,h):   # action of h in gl(k) on V
    I=np.eye(k);n=2*k*k+2*k;M=np.zeros((n,n),complex);ad=np.kron(h,I)-np.kron(I,h.T);kk=k*k
    M[:kk,:kk]=ad;M[kk:2*kk,kk:2*kk]=ad;M[2*kk:2*kk+k,2*kk:2*kk+k]=h;M[2*kk+k:,2*kk+k:]=-h.T
    return M
def curv(z):
    """returns R[i,j,p,q] = <R(e_p, ebar_q) e_i, e_j> with e unitary basis of T^{1,0} (dim 2(k-1)); and basis H (columns), L"""
    A,B,x=z;k=len(x);y=np.zeros(k,complex);l,b=lin(k,(A,B,x,y));n=l.shape[0]
    tr=np.zeros((2,n),complex);tr[0,:k*k]=np.eye(k).ravel();tr[1,k*k:2*k*k]=np.eye(k).ravel()
    C=np.vstack([l.conj().T,b,tr]);u,s,vh=np.linalg.svd(C);r=2*k*k+2;H=vh[r:].conj().T   # n x 2(k-1)
    L=l.conj().T@l;Lb=b@b.conj().T;Li=np.linalg.inv(L);m=H.shape[1]
    ls=[];bs=[]
    for p in range(m):
        lp,bp=lin(k,un(k,H[:,p]));ls.append(lp);bs.append(bp)
    # (1,0) direction e_p: dz=H_p, d zbar=0.  II_{(1,0)p} s = -beta^+ Lb^-1 beta_p s   (beta holomorphic)
    #                      II_{(0,1)q} s = -l L^-1 (l_q)^+ s
    b1=np.array([bs[p]@H for p in range(m)])            # p, gl, i
    l1=np.array([ls[q].conj().T@H for q in range(m)])   # q, gl, i   [antilinear in q-direction]
    Lbi=np.linalg.inv(Lb)
    # R(u,v)=P R^V P + II_u^+... <R(u,v)s,t> = <F> + <II_v s, II_{ubar} t> - <II_u s, II_{vbar} t>,  u=e_p (1,0), v=ebar_q
    # <II_vbar.. >: II_{(0,1)q}s in im l, II_{(0,1)p} t in im l ; II_{(1,0)p}s, II_{(1,0)q} t in im beta^+
    T1=np.einsum('qai,ab,pbj->ijpq',l1,Li.T,l1.conj())   # <II_qbar s_i, II_pbar s_j>
    T2=np.einsum('pai,ab,qbj->ijpq',b1,Lbi.T,b1.conj())
    # curvature F of U(k)-connection: horizontal lift derivative; theta = L^-1 l^*(dz) antiherm part.
    F=np.zeros((m,m,m,m),complex)
    for p in range(m):
        for q in range(m):
            # f_{pq}=l_q^+ e_p  (gl(k) vector); F(e_p,ebar_q) = -c * L^-1 f, sign fixed in calling test by Bianchi symmetry
            f=(Li@(ls[q].conj().T@H[:,p])).reshape(k,k)
            F[:,:,p,q]=(H.conj().T@rho(k,f)@H).T
    return F,T1,T2,H,L
def Rfull(z,cF=None):
    F,T1,T2,H,L=curv(z)
    return F,T1,T2
