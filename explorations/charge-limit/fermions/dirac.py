# Single charged spin-half particle on the exact no-matter 1/r solution (no fluid, no backreaction).
# metric rho^2 ds2(AdS2)+drho^2/f+f dphi^2, f=rho^2-1-2Mb/rho-Q^2/rho^2, A=Q dt/zeta, a=Q. psi=chi/(rho f^{1/4}).
# Separation gives  (sqrt f d + k/sqrt f)p2=(m-M/rho)p1, (sqrt f d - k/sqrt f)p1=(m+M/rho)p2, k=1/2; M = Dirac mass felt on AdS2 (radius 1).
# Fermions fill (complex AdS2 exponent) when q a > |M|. Scalars: q a > sqrt(M0^2+1/4). Both checked in empty AdS.
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def bg(lam):
    r0=1/lam; Q2=r0**2*(1+2*r0-3*r0**2); return r0,Q2,r0**3-r0-Q2/r0
def shoot(M,m,lam,k=.5):
    r0,Q2,TM=bg(lam)
    def F(s): # rho=r0+s^2 ; f=s^2 G ; f=(rho-r0)*(rho+r0+TM/(rho r0)... ) exact division
        r=r0+s*s; G=(r+r0)+TM/(r*r0)+Q2*(r+r0)/(r*r*r0*r0); return r,G
    # d/dx=sqrt f d/drho ; drho=2s ds ; sqrt f=s sqrtG -> dx=2 ds/sqrtG
    def rhs(t,v):
        s=np.sinh(t); r,G=F(s); g=2*np.cosh(t)/np.sqrt(G); w=k/(s*np.sqrt(G)); u=v[0]
        # u=p2/p1 : u'=(m-M/r)-k/sqrtf u -(k/sqrtf u+(m+M/r)u^2)
        return [g*((m-M/r)-2*w*u-(m+M/r)*u*u)]
    # use linear system with rescaling through angle: tan(th)=p2/p1
    def ang(t,v):
        s=np.sinh(t); r,G=F(s); g=2*np.cosh(t)/np.sqrt(G); w=k/(s*np.sqrt(G)); c,sn=np.cos(v[0]),np.sin(v[0])
        d1=w*c+(m+M/r)*sn; d2=(m-M/r)*c-w*sn; return [g*(c*d2-sn*d1)]
    t0=1e-6; r,G=F(t0); x=2*t0/np.sqrt(G); th0=(m-M/r0)*x/(1+2*k)
    s=solve_ivp(ang,(t0,7.),[th0],rtol=1e-10,atol=1e-12,method='LSODA'); return s.y[0,-1]
def levels(m,lam,Ms):
    # decaying: p1=-p2, theta=-pi/4 mod pi ; growing attractor theta=pi/4 mod pi. eigenvalues: jumps of round((th-pi/4)/pi)
    n=[round((shoot(M,m,lam)-np.pi/4)/np.pi) for M in Ms]; out=[]
    for i in range(len(Ms)-1):
        if n[i]!=n[i+1]:
            lo,hi,nl=Ms[i],Ms[i+1],n[i]
            for _ in range(45):
                c=(lo+hi)/2
                if round((shoot(c,m,lam)-np.pi/4)/np.pi)==nl: lo=c
                else: hi=c
            out.append((lo+hi)/2)
    return out
if __name__=="__main__":
    Lm=(33**.5-3)/2
    print('empty AdS check, expect M=m+1:',[(m,[round(x,6) for x in levels(m,1+1e-12,np.linspace(-m-1.7,m+1.7,18))]) for m in (.0,.5,3.)])
    for lam,n in ((Lm,'a_max'),(1.15,''),(2.,''),(3.,'')):
        a=(lam-1)**.5*(lam+3)**.5/lam**2; print('lambda %.4f a %.5f %s'%(lam,a,n))
        for m in (0.,.5,1.5,2.5,4.5,6.5,18.5,58.5):
            l=levels(m,lam,np.linspace(-1.3*(m+1.2),1.3*(m+1.2),40)); M0=min(map(abs,l)); print('   m %.1f Delta %.1f |M| %.6f  q/(Delta) at threshold %.4f  q/m %.4f'%(m,m+1.5,M0,M0/a/(m+1.5),M0/a/m if m else np.inf),flush=True)
