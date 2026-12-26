"""L2 for three cutoff shapes: each leg's frame spread evenly over a rapidity ball R. Uses leak.py only.
For light-like p the pair tensor is P/2 (a+b)^2 + N/2 (a-b)^2, so two collinear pairs with the same w give P and N."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import polynomial as Po
from leak import *
c=dict(a=.5,bs=.5); Y0=X('gauss',0,0,**c); K=.5/(X('mix',0,0,**c)-Y0)
Xn=lambda kd,a,b: 2+K*(X(kd,a,b,**c)-Y0)
def row(C,D,w): return np.array([2/3*(C+D)**2-(1+w)/3, 2/3*(C-D)**2-(1-w)/3])
r=np.array([.08,.2,.35,.5,.65,.8,1.]); ch=np.cosh
for kd,rest in (('gauss',2.),('power',1+8/9),('mix',2.5)):
    PN=[]
    for q_ in r:
        w=ch(2*q_); M=np.array([row(ch(q_),ch(q_),w),row(ch(2*q_),1,w)]); PN.append(np.linalg.solve(M,[Xn(kd,q_,-q_),Xn(kd,2*q_,0)]))
    PN=np.array(PN); p0=rest/2      # at w=1, X=2P
    P=np.poly1d(np.polyfit(np.r_[0,r],np.r_[p0,PN[:,0]],5)); 
    nz=PN[:,1]*np.sinh(r)*np.cosh(r); Nn=np.poly1d(np.polyfit(r,nz,4))
    for R in (.25,.5,1.):
        g,wg=leggauss(16); e=(g+1)*R/2; we=wg*np.sinh(e)**2; we/=we.sum(); u,wu=leggauss(24); out=0
        for a,wa in zip(e,we):
            for b,wb in zip(e,we):
                w=ch(a)*ch(b)-np.sinh(a)*np.sinh(b)*u; q_=np.arccosh(w)/2; A=row(ch(a),ch(b),w)
                out+=wa*wb*(wu/2*(A[0]*P(q_)+(2/3*(ch(a)-ch(b))**2-(1-w)/3)*Nn(q_)/(np.sinh(q_)*ch(q_)))).sum()
        print('%-6s R=%.2f  X=%s   at rest %.4f'%(kd,R,np.round(out,3),rest),flush=True)
