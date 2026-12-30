"""Referee 1's own implementation, coded from the text of the paper only (not from check.py)."""
import numpy as np
F = np.array([[0,0,0,-1],[0,0,1,0],[0,1,0,0],[-1,0,0,0]])/2.
def T(G,K,f=F): return G.T@f@K
def sy(G,K,f=F): t=T(G,K,f); return 2*(t[0,1]-t[1,0])
def Mat(G,h,X,f=F):
    n=len(G); M=np.zeros((2*n,2*n)); err=0
    for a in range(n):
        Ha=h+sum(G[b]/np.linalg.norm(X[a]-X[b]) for b in range(n) if b!=a)
        t=2*T(G[a],Ha,f); err=max(err,abs(t[0,1]-t[1,0])/(np.abs(t).max()+1e-300)); M[2*a:2*a+2,2*a:2*a+2]=t
        for b in range(n):
            if b!=a: M[2*a:2*a+2,2*b:2*b+2]=-2*T(G[a],G[b],f)/np.linalg.norm(X[a]-X[b])
    return M,err
def omega(G,X,p,f=F):
    w=np.zeros(p.shape); d=[p-x for x in X]; r=[np.linalg.norm(v,axis=-1) for v in d]
    for a in range(len(G)):
        for b in range(a+1,len(G)):
            R=np.linalg.norm(X[a]-X[b]); w+=(sy(G[a],G[b],f)/(r[a]*r[b]*R*(r[a]+r[b]+R)))[...,None]*np.cross(d[a],d[b])
    return w
def fieldH(G,h,X,p): return h+sum(g/np.linalg.norm(p-x,axis=-1)[...,None,None] for g,x in zip(G,X))
def Smat(H,f=F): return np.einsum('...ai,ab,...bj->...ij',H,f,H)
def K0perp(G):
    """orthonormal basis of the complement of the trivial directions"""
    B=[]
    for a,g in enumerate(G):
        u,s,v=np.linalg.svd(g)
        for k in range(2):
            if s[k]>1e-9*s[0]: e=np.zeros(2*len(G)); e[2*a:2*a+2]=v[k]; B.append(e)
    return np.array(B).T
def least(G,M): B=K0perp(G); e=np.linalg.eigvalsh(B.T@(M+M.T)@B/2); return e[0]/np.abs(e).max()
def bps(rng,s=.6):
    z=rng.normal(size=3)*s+1j*np.exp(rng.normal(size=3)*s); c=np.exp(rng.normal()+2j*np.pi*rng.random())
    x2=np.array([1,z[2]]); a=np.array([1,z[1],z[0],z[0]*z[1]])       # coefficients of x0x1, x0, x1, 1
    return (c*np.outer(a,x2)).real
def probe(X,rng,N,lo=-5,hi=3):
    d=rng.normal(size=(N,3)); d/=np.linalg.norm(d,axis=1)[:,None]; return X[rng.integers(len(X),size=N)]+d*10**rng.uniform(lo,hi,N)[:,None]
def causal(G,h,X,p,f=F):
    S=Smat(fieldH(G,h,X,p),f); I=S[:,0,0]*S[:,1,1]-S[:,0,1]**2; w2=(omega(G,X,p,f)**2).sum(1)
    ok=np.abs(S[:,0,0]*S[:,1,1])*1e-11<np.abs(I)
    return not (((I<=w2)&ok).any() or (S[:,0,0]<=0).any()), S, I, w2
