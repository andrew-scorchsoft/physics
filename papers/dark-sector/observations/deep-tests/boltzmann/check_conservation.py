"""Independent finite-difference check of summed energy and momentum conservation.

Units M_Pl=H0=1. Random instantaneous non-adiabatic field/fluid configurations
and metric source terms prevent cancellation by use of the special growing IC.
"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

O_c=.265/.999; O_b=.049; O_r=.000092; O_l=1-O_b-O_c-O_r
b=.999*64
def bg(n):
    a=np.exp(n);H=np.sqrt((O_b+O_c)/a**3+O_r/a**4+O_l)
    s=trajectory.sol(n)[0]; x=b*(1+s*s); rho=3*O_c/(a**3*(1+s*s))
    p=-np.sqrt(rho)*s; acc=(rho/x-3*H*p)/2
    dh=-1.5*(O_b+O_c)/a**3-2*O_r/a**4
    Uxx=(rho/x*(-3*H-2*p/x)-3*dh*p-3*H*acc)/(2*p)
    return a,a*H,x,rho,p,acc,Uxx+2*rho/x**2
def rhs_s(n,s):
    a=np.exp(n)
    return -np.sqrt(3*O_c*a/(O_r+(O_b+O_c)*a+O_l*a**4))/(2*b*np.sqrt(1+s*s))
trajectory=solve_ivp(rhs_s,(0.,-18.),[np.sqrt(1/.999-1)],rtol=1e-12,
                     atol=2e-14,dense_output=True,method='DOP853')
def stress(n,y,k):
    a,L,x,r,p,A,_=bg(n); dn,t,q,P=y
    return np.array([r*(dn-q/x)+p*P/a+A*q,p*P/a-A*q,r*t+k*k*p*q/a,r+p*p])
def verify():
    rng=np.random.default_rng(4751);err=[]
    for n in np.linspace(-15.,-.001,25):
        a,L,x,r,p,A,me=bg(n)
        for kl in (.05,1.,20.,300.):
            k=kl*L
            psi=rng.normal();phip=.1*L*rng.normal()
            dn,t,q,P=rng.normal(size=4)*[1.,L,abs(a*p/L),abs(a*p)]
            y=np.array([dn,t,q,P]);dr,dp,J,rp=stress(n,y,k)
            dy=np.array([-t+3*phip,-(L-a*p/x)*t+k*k*(psi-q/x),
                         P+a*p*psi,-2*L*P-(k*k+a*a*me)*q+3*a*p*phip
                         -a*a*(A-r/x)*psi+a*a*r*dn/x])/L
            e=1e-6
            derivative=L*(stress(n+e,y+e*dy,k)-stress(n-e,y-e*dy,k))/(2*e)
            energy=[derivative[0],3*L*(dr+dp),J,-3*rp*phip]
            momentum=[derivative[2],4*L*J,-k*k*dp,-k*k*rp*psi]
            err.append([abs(sum(v))/sum(abs(t) for t in v) for v in (energy,momentum)])
    return dict(zip(('energy','momentum'),np.max(err,axis=0)))
if __name__=='__main__':
    r=verify()
    assert max(r.values())<1e-6
    print(json.dumps(r,indent=2))
