"""Neck faces r->0 of the sewn cell: integral of beta over (upper chain) x (propagator parameter lambda)."""
import numpy as np, sys
import cell_boundary as cb
from cell_boundary import form,chain,gl,al
def neck(name,word,n,nl,r,R=.4,rho=1/6):
    lam,wl=gl(0,1,nl); tf=tc=0
    for z,b,x,u,dz,db,dx,w,att in chain(n,R,rho):
        S=[k[:,None] for k in (z,b,x,u)]; Lm=lam[None,:]
        # derivative along log lambda (scaling every local coordinate) keeps small-lambda accuracy
        f=form(name,np.full((1,1),r),word,S,((0,dz[:,None],db[:,None],dx[:,None],0),(0,0,0,0,Lm)),lam=Lm,attached=att)/Lm
        val=np.sum(w[:,None]*wl[None,:]*f)
        if att: tf+=val
        else: tc+=val
    return tf,tc
if __name__=='__main__':
    r0=1/(4*al*al)
    for name in 'LR':
        for word in (1,2):
            for k in (1e-3,1e-4,1e-5):
                t=neck(name,word,10,12,k*r0); print(name,'word',word,'r/r0=%g'%k,'fill %.9fi collar %.9fi'%(t[0].imag,t[1].imag),' re %.1e'%abs(sum(t).real),flush=True)
    for n,nl in ((16,20),): print('converged R word2',neck('R',2,n,nl,1e-5*r0),' L',neck('L',1,n,nl,1e-5*r0))
