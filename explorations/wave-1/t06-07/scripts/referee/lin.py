"""Matrix elements, corrected background, exponent shifts and logarithm coefficients."""
import numpy as np
from ring import *
NODES=20; X0,W0=Lg.leggauss(NODES); W0=W0/np.sqrt(1-X0**2)   # vol already holds sin(theta)
def norm(l): return (2*l+1)/2.
def quad(vals,n1,n2):  # vals (NODES*n1*n2)
    return np.einsum('xij,x->ij',vals.reshape(NODES,n1,n2),W0)
def setup(l,al,g,n,eps,idx,u=None):
    R=Ring(eps); k=len(idx); B=NODES*k*k; x=np.repeat(X0,k*k); F=Fields(R,x,B); background(F,al)
    I=np.tile(np.repeat(np.arange(k),k),NODES); J=np.tile(np.arange(k),k*NODES)
    b=basis(l,x)
    for q in range(k):
        for (kd,a,c,p,Th) in b[idx[q]]:
            F.add(kd,a,c,p+g,Th,1.0*(I==q),(1,0,0,0)); F.add(kd,a,c,p-1-g-n,Th,1.0*(J==q),(0,1,0,0))
    if u is not None:
        b0=basis(0,x)
        for m,um in enumerate(u):
            for q,j in enumerate(IDX0):
                for (kd,a,c,p,Th) in b0[j]: F.add(kd,a,c,p+m,Th,um[q],(0,0,1,m))
    return F
IDX0=[0,1,3,6]
def idxs(l): return IDX0 if l==0 else ([0,1,2,3,5,6,7] if l==1 else list(range(8)))
def M0(l,al,g,n):
    idx=idxs(l); F=setup(l,al,g,n,False,idx); v=L0(F)[IX[(1,1,0,n)]]
    return norm(l)*quad(v,len(idx),len(idx)).T      # row = test, column = mode
def M1back(l,al,g,n,u):
    idx=idxs(l); F=setup(l,al,g,n,True,idx,u); v=L0(F)[IX[(1,1,1,n)]]
    return norm(l)*quad(v,len(idx),len(idx)).T
def M1op(l,al,g,n,want):
    idx=idxs(l); F=setup(l,al,g,n,False,idx); o=ops(F,want)
    return {k:norm(l)*quad(v[IX[(1,1,0,n)]],len(idx),len(idx)).T for k,v in o.items()}
def source(al,want):
    """first variation of each operator in the l=0 sector, orders lam^0..2"""
    res={k:[] for k in want}
    for n in range(3):
        R=Ring(False); k=4; x=np.repeat(X0,k); F=Fields(R,x,NODES*k); background(F,al); J=np.tile(np.arange(k),NODES)
        b=basis(0,x)
        for q,j in enumerate(IDX0):
            for (kd,a,c,p,Th) in b[j]: F.add(kd,a,c,p-1-n,Th,1.0*(J==q),(0,1,0,0))
        o=ops(F,want)
        for kk,v in o.items(): res[kk].append(0.5*np.einsum('xj,x->j',v[IX[(0,1,0,n)]].reshape(NODES,k),W0))
    return res
def solve(A,b,tag,tol=1e-7):
    x=np.linalg.lstsq(A,b,rcond=1e-10)[0]; r=np.abs(A@x-b).max()/(1e-30+max(1,np.abs(b).max()))
    return x,r
def corrected_background(al,want):
    s=source(al,want); m={(n,k):M0(0,al,k,n-k) for n in range(3) for k in range(n+1)}
    out={}
    for op in want:
        u=[]; res=0
        for n in range(3):
            rhs=-s[op][n]-sum(m[(n,k)]@u[k] for k in range(n)) if n else -s[op][0].astype(complex)
            x,r=solve(m[(n,n)],rhs,'bg'); u.append(x); res=max(res,r)
        out[op]=(u,res)
    return out
def null(A,k,tol=1e-8):
    U,s,V=np.linalg.svd(A); 
    assert s[-k]<tol and s[-k-1]>tol,(s,k)
    return V[-k:].conj().T
def gauge(l,g):
    """rho-rho and theta diffeo at leading order: xi^rho=rho^{1+g} P, xi^th = rho^g P'"""
    L=l*(l+1); idx=idxs(l)
    # xi^rho: dg_tt=-2, g_rr: 2 g/..., computed from Lie derivative on AdS2xS2 (electric angle handled outside)
    return idx
