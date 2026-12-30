"""Wick contractions from the Pfaffian log determinant, applied on 16×16 blocks."""
import numpy as np
from pathlib import Path
import sys
from scipy.linalg import lu_factor,lu_solve
# load trace_reduce definitions without running its test loop
import types
src=Path(__file__).with_name('trace_reduce.py')
tmod=types.ModuleType('trace_reduce')
tmod.__file__=str(src)
exec(src.read_text().split('# ordinary generic fields;')[0],tmod.__dict__)
m=tmod.m
inds=tmod.inds
base=np.stack([m.linear(u)[56:,56:] for u in np.eye(44)[inds]])
def coefficients(xx,sig,force_cubature=False):
    P=m.linear(xx)
    p0=m.pf(P)
    # select fundamental columns, and invert only the needed sub-block
    rcond=np.linalg.cond(P)
    if not force_cubature and np.isfinite(rcond) and rcond<1e8:
        Q=np.linalg.solve(P,np.eye(72,dtype=complex)[:,56:])[56:]
        K=sig*(Q@base)
        tr=np.trace(K,axis1=-2,axis2=-1)
        prod=K[:,None,:,:]@K[None,:,:,:]
        Tij=np.trace(prod,axis1=-2,axis2=-1)
        sq=prod[np.arange(6),np.arange(6)]
        sumsq=np.sum(sq,axis=0)
        # Wick: sum_ij tr(K_i^2 K_j^2); sum_ij tr(K_i K_j K_i K_j)
        A=np.trace(sumsq@sumsq)
        B=np.einsum('ijab,ijba->',prod,prod)
        C=np.dot(tr,np.trace(K@sumsq,axis1=-2,axis2=-1))
        T=np.trace(Tij); t2=np.dot(tr,tr)
        # algebraic squares, not absolute squares
        v2=-T/4+t2/8
        terms=np.array([-(2*A+B)/8,C/4,(T*T+2*np.sum(Tij*Tij))/32,-(t2*T+2*np.dot(tr,Tij@tr))/32,t2*t2/128])
        v4=terms.sum()
        cs=np.array([p0,p0*v2,p0*v4])
        # conservative guard against catastrophic cancellation *inside* Wick expressions
        if np.isfinite(cs).all() and np.sum(abs(terms))<1e6*max(abs(v4),1e-100) and abs(T/4)+abs(t2/8)<1e6*max(abs(v2),1e-100):
            return cs,False
    a1,_=tmod.average(xx,sig,1.);a2,_=tmod.average(xx,sig,2.)
    a4=(a2-2*a1+p0)/2
    return np.array([p0,a1-p0-a4,a4]),True
def test():
    rng=np.random.default_rng(49501400)
    v=np.array([.52]*12+([.063]*3+[.34])*6+[.85]*8)
    for i,x in enumerate(rng.normal(size=(5,44))*np.sqrt(v)):
        xx,sig,S,W2=tmod.center(x)
        a,fb=coefficients(xx,sig)
        b,_=coefficients(xx,sig,True)
        err=max(abs(a-b))/max(max(abs(a)),max(abs(b)))
        print('case',i,'rel error',err,'fallback',fb,'W2',W2,'Smin',S)
        assert err<1e-8 and not fb
if __name__=='__main__':test()
