"""Referee 3. Free-fermion single-particle tools, written from the claim alone."""
import numpy as np
def evo(h,s):
    w,V=np.linalg.eigh(h); return (V*np.exp(-1j*w*s))@V.conj().T
class Chain:
    """h: one-particle matrix; ell: sites per block; cut j keeps sites >= j*ell."""
    def __init__(s,h,ell):
        s.h=h; s.N=len(h); s.ell=ell; s.M=s.N//ell; s.eig=[]
        for j in range(s.M):
            w,V=np.linalg.eigh(h[j*ell:,j*ell:]); s.eig.append((w,V))
    def E(s,j,t):
        """evolve only sites right of cut j (j=0: everything)"""
        U=np.eye(s.N,dtype=complex); w,V=s.eig[j]; U[j*s.ell:,j*s.ell:]=(V*np.exp(-1j*w*t))@V.conj().T; return U
    def restr(s,j):
        g=np.zeros_like(s.h)
        if j<s.M: g[j*s.ell:,j*s.ell:]=s.h[j*s.ell:,j*s.ell:]
        return g
    def U(s,T):
        U=s.E(0,T[0])
        for j in range(1,s.M): U=s.E(j,T[j]-T[j-1])@U
        return U
    def advance(s,T,x):
        """h_x = W (H_{>=x}-H_{>=x+1}) W^dag, W = E_{M-1}...E_{x+1}, 0-based blocks"""
        k=(s.restr(x)-s.restr(x+1)).astype(complex)
        for j in range(x+1,s.M):
            e=s.E(j,T[j]-T[j-1]); k=e@k@e.conj().T
        return k
    def tails(s,a,x):
        """norm of the part of a touching block x+n or beyond"""
        out=[]
        for n in range(0,s.M-x):
            c=(x+n)*s.ell; b=a.copy(); b[:c,:c]=0; out.append(np.linalg.norm(b,2))
        return np.array(out)
def hop(N,J=0.5):
    return np.diag(np.full(N-1,J),1)+np.diag(np.full(N-1,J),-1)
