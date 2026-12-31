"""Exact-formula geometry of the centred ADHM quotient mu^{-1}(zeta)/U(k), N=1.
Real coordinates y in V = su-part of 4 Hermitian matrices X_mu (Tr metric) + (I,J) in C^{2k}.
Everything is computed from l_z (orbit map), complex structures and the quadratic moment maps."""
import numpy as np
from itertools import permutations
def herm_basis(k):
    b=[]
    for i in range(k):
        for j in range(i+1,k):
            m=np.zeros((k,k),complex);m[i,j]=m[j,i]=1/np.sqrt(2);b.append(m)
            m=np.zeros((k,k),complex);m[i,j]=-1j/np.sqrt(2);m[j,i]=1j/np.sqrt(2);b.append(m)
    for d in range(1,k):
        m=np.diag([1.]*d+[-d]+[0.]*(k-d-1)).astype(complex);b.append(m/np.linalg.norm(m))
    b.append(np.eye(k,dtype=complex)/np.sqrt(k))
    return np.array(b)          # last one is U(1)
class Sp:
    def __init__(s,k):
        s.k=k;s.T=herm_basis(k);s.na=k*k-1
        s.dim=4*s.na+4*k
    def pack(s,B1,B2,I,J):       # B=X1+iX2 ; real vector in orthonormal coords (|dB|^2=|dX1|^2+|dX2|^2)
        out=[]
        for B in (B1,B2):
            X=(B+B.conj().T)/2;Y=(B-B.conj().T)/2j
            for M in (X,Y): out.append(np.einsum('aij,ji->a',s.T[:-1],M).real)
        out+= [I.real,I.imag,J.real,J.imag]
        return np.concatenate(out)
    def unpack(s,y):
        n=s.na;k=s.k
        X=[np.tensordot(y[m*n:(m+1)*n],s.T[:-1],1) for m in range(4)]
        r=y[4*n:]
        return X[0]+1j*X[1],X[2]+1j*X[3],r[:k]+1j*r[k:2*k],r[2*k:3*k]+1j*r[3*k:]
    def mu(s,y):
        B1,B2,I,J=s.unpack(y)
        c=lambda a,b:a@b-b@a
        R=.5*(c(B1,B1.conj().T)+c(B2,B2.conj().T)+np.outer(I,I.conj())-np.outer(J.conj(),J))
        C=c(B1,B2)+np.outer(I,J)
        return R,C
    def bil(s,x,y):              # polarised quadratic moment maps b_c(x,y), c=1..3 as Hermitian matrices, D mu.v = 2 b
        R0,C0=s.mu(x+y);R1,C1=s.mu(x-y)
        R=(R0-R1)/4;C=(C0-C1)/4
        return R,(C+C.conj().T)/2,(C-C.conj().T)/2j
    def l(s,y,h):                # infinitesimal unitary action i h
        B1,B2,I,J=s.unpack(y)
        c=lambda a,b:a@b-b@a
        return s.pack(1j*c(h,B1),1j*c(h,B2),1j*h@I,-1j*J@h)
    def geometry(s,y):
        k=s.k;K=k*k;T=s.T;N=s.dim
        E=np.eye(N)
        lm=np.array([s.l(y,t) for t in T]).T             # N x K
        # Dmu_c as K x N matrices
        D=np.zeros((3,K,N))
        for j in range(N):
            for c,m in enumerate(s.bil(y,E[j])): D[c,:,j]=2*np.einsum('aij,ji->a',T,m).real
        L=lm.T@lm
        full=np.vstack([lm.T]+[D[c] for c in range(3)])   # 4K x N
        G=full@full.T
        u,sv,vt=np.linalg.svd(full)
        H=vt[4*K:]                                        # horizontal orthonormal, 4(k-1) x N
        return L,G,H,lm,D
    def curv(s,y):
        L,G,H,lm,D=s.geometry(y);k=s.k;T=s.T;n=len(H)
        Li=np.linalg.inv(L)
        b=np.zeros((4,n,n,k*k))
        for i in range(n):
            for j in range(n):
                if j>=i:
                    for c,m in enumerate(s.bil(H[i],H[j])):
                        v=2*np.einsum('aij,ji->a',T,m).real   # d^2 mu_c(e_i,e_j)
                        b[c+1,i,j]=b[c+1,j,i]=v
            # vertical part: 1/2[X,Y]^v = -A ; <l(h),[X,Y]> = -2<l_X(h)... >: use a(X,Y)_h = <l_X(h),Y> (antisymmetric on horizontals)
            for a,t in enumerate(T):
                b[0,i,:,a]=H@s.l(H[i],t)
        # R(X,Y,Z,W) sectional convention R(X,Y,Y,X)>0 : Gauss + O'Neill
        I=lambda c,p,q:None
        R=np.zeros((n,)*4)
        for c in range(1,4):
            m=np.einsum('ija,ab,klb->ijkl',b[c],Li,b[c])
            R+=np.einsum('ilJk->iJkl',m.transpose(0,1,2,3))-np.einsum('ikjl->ijkl',m)
        m=np.einsum('ija,ab,klb->ijkl',b[0],Li,b[0])
        # O'Neill: R(X,Y,Z,W)= 0 -2<AXY,AZW> ... in convention R(X,Y,Y,X)=3|A_XY|^2
        R+= -2*m + np.einsum('iljk->ijkl',m)-np.einsum('ikjl->ijkl',m) if False else 0
        S=-2*m-np.einsum('ikjl->ijkl',m)+np.einsum('iljk->ijkl',m)
        R+=S
        return R,L,H,b,Li
def solve(s,B1,B2,I,zeta,it=200):
    """J=0 stable data -> real moment map mu_R = zeta*1 by Newton on Hermitian k: z->e^{h}z"""
    from scipy.linalg import expm
    J=np.zeros(s.k,complex)
    for _ in range(it):
        y=s.pack(B1,B2,I,J);R,C=s.mu(y);res=R-zeta*np.eye(s.k)
        v=np.einsum('aij,ji->a',s.T,res).real
        if np.linalg.norm(v)<1e-13: break
        lm=np.array([s.l(y,t) for t in s.T]).T;L=lm.T@lm
        h=np.linalg.solve(L,-v);step=min(1,.7/np.abs(h).max())
        g=expm(np.tensordot(h*step,s.T,1));gi=np.linalg.inv(g)
        B1=g@B1@gi;B2=g@B2@gi;I=g@I;J=J@gi
        B1-=np.trace(B1)/s.k*np.eye(s.k);B2-=np.trace(B2)/s.k*np.eye(s.k)
    return s.pack(B1,B2,I,J)
def point(s,pts,zeta=1.):
    k=s.k;pts=np.array(pts,complex);pts=pts-pts.mean(0)
    return solve(s,np.diag(pts[:,0]),np.diag(pts[:,1]),np.ones(k,complex),zeta)
def matchings(L):
    if not L: yield [];return
    a=L[0]
    for i in range(1,len(L)):
        for m in matchings(L[1:i]+L[i+1:]): yield [(a,L[i])]+m
def euler(R):
    """(2pi)^{-n/2} Pf(Omega) density."""
    n=len(R);out=0.
    ms=[]
    for m in matchings(list(range(n))):
        p=[x for q in m for x in q];ms.append((m,round(np.linalg.det(np.eye(n)[p]))))
    for m,s1 in ms:
        # wedge of 2-forms Omega_ab = 1/2 R_ab,cd e^c e^d : coefficient = sum over matchings of forms
        for q in ms:
            pass
    return None
