"""Referee 5. Mean number of past links in a big-bang universe at finite density, by quadrature with the exact interval volume (two balls' overlap at each time)."""
import numpy as np
from math import pi
gx,gw=np.polynomial.legendre.leggauss(60)
def lens(A,B,d):  # overlap volume of balls radius A,B, centres d apart
    v=np.where(d<=abs(A-B),4*pi/3*np.minimum(A,B)**3,pi*np.clip(A+B-d,0,None)**2*(d*d+2*d*(A+B)-3*(A-B)**2)/(12*np.maximum(d,1e-300))); return np.where(d>=A+B,0,v)
def count(n,q):
    rho=q*(n+1)**4; tot=0
    for e,we in zip((gx+1)/2,gw/2):              # conformal time of the earlier point
        u=1-e; m=np.linspace(-14,0,281); s=u*u*np.exp(m); s=np.concatenate([[0],s]); r=np.sqrt(np.clip(u*u-s,0,None)); V=np.zeros_like(s)
        # split time integral where the balls start to cut each other
        b1=(u-r)/2; 
        for lo,hi in ((0*b1,b1),(b1,u-b1),(u-b1,u+0*b1)):
            x=lo[:,None]+(hi-lo)[:,None]*(gx+1)/2; V+=(lens(x,u-x,r[:,None])*(e+x)**(4*n)*gw/2).sum(1)*(hi-lo)
        f=2*pi*r*rho*e**(4*n)*np.exp(-rho*V); tot+=we*((f[1:]+f[:-1])/2*np.diff(s)).sum()
    return tot/np.sqrt(q)
for n,nm in((1,"radiation"),(2,"matter")): print(nm,{f"{q:.0e}":float(round(count(n,q),3)) for q in (1e3,1e4,1e5,1e6,1e8,1e10)})
