# Reconstruct U(phi) from a chosen u(t) profile (neutral), then compute cs^2 by finite differences by shooting in that FIXED potential.
import numpy as np
from flow import *
from scipy.interpolate import make_interp_spline
from scipy.integrate import solve_ivp
from ident import cs_ident
def recon(n,T,w,p,tail,s,uend):
    """u=(n+1)*p*sig((t+T)/..)*sig((-tail-t)/w)+uend, multiplied by UV factor; horizon at t=0"""
    d=n+1
    def e(t):
        up=1/(1+np.exp(-2*s*(t+T)));dn=1/(1+np.exp((t+tail)/w))
        return np.sqrt(2*n*d*p)*np.sqrt(up)*np.sqrt(dn+uend) if False else np.sqrt(2*n*d*p)*np.exp(s*(t+T))/(1+np.exp(2*s*(t+T)))**.5*(dn+uend)
    # R_t=(d-u)R, x_t=R, x(0)=1, x(-inf)=0 -> normalise.  phi_t=e
    tm=-T-12/s
    rhs=lambda t,y:[y[0]*0+d-e(t)**2/(2*n),e(t),e(t)**2/(2*n)]
    S=solve_ivp(rhs,[tm,0],[0.,e(tm)/s,e(tm)**2/(4*n*s)],rtol=1e-12,atol=1e-14,dense_output=True,max_step=.05)
    # denser output beyond horizon for smooth continuation
    S2=solve_ivp(rhs,[0,1.5],S.y[:,-1],rtol=1e-12,atol=1e-14,dense_output=True,max_step=.05)
    t=np.linspace(tm,1.5,60001);Y=np.where(t<=0,S.sol(t),S2.sol(np.maximum(t,0)));Rl=Y[0]-Y[0].max()
    Rr=np.exp(Rl);from scipy.integrate import cumulative_simpson
    x=cumulative_simpson(Rr,x=t,initial=0)+Rr[0]/d
    i0=np.interp(0,t,x);x/=i0;Rr/=i0
    q2=np.exp(2*Y[2]);u=e(t)**2/(2*n);f=1-x;U=n*q2*((u-d)*f-Rr)
    return t,Y[1],U,u,Rr
def model(n,s,ph,U):
    ok=np.flatnonzero(ph>1e-3)[::12]
    # spline of log(-U) in phi (graded grid)
    sp=make_interp_spline(ph[ok],np.log(-U[ok]),k=5);d1=sp.derivative();d2=sp.derivative(2)
    c=s*(n+1-s)/2;m=2e-2
    def wrap(p):
        q=abs(p);return q
    def F(p):
        q=abs(p)
        return -n*(n+1)-c*q*q if q<m else -np.exp(float(sp(q)))
    def F1(p):
        q=abs(p);return -2*c*p if q<m else np.sign(p)*-np.exp(float(sp(q)))*float(d1(q))
    def F2(p):
        q=abs(p);return -2*c if q<m else -np.exp(float(sp(q)))*(float(d2(q))+float(d1(q))**2)
    return dict(n=n,s=s,U=(F,F1,F2),K=one)
if __name__=='__main__':
    import sys
    for n,s in ((2,1.),(3,1.)):
        for T,tail,w,p,ue in [(1.5,.5,.1,.9,.02),(3,.5,.1,.98,.02),(3,.2,.05,.98,.02),(4,1.,.1,.99,.01),(6,.7,.05,.995,.01),(6,.3,.05,.995,.01)]:
            t,ph,U,u,R=recon(n,T,w,p,tail,s,ue);M=model(n,s,ph,U);ph0=np.interp(0,t,ph)
            o=row(M,ph0,0.,1e-3)
            if o is None:print('fail');continue
            v=np.interp(0,t,R)/(2*n)
            print('n%d T%.1f tail%.1f p%.3f phih %.2f | vB2 shoot %.5f recon %.5f | cs2 FD %.5f ident %.5f | U %.5f ratio %.4f neg %d'%(n,T,tail,p,ph0,o['vB2'],v,o['cs2'],cs_ident(M,ph0)['cs2'],o['U'],o['ratio'],o['neg']),flush=True)
