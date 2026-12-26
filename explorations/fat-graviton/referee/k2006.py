# which form reproduces the published 98 um? thick-plate, long-pattern limit at closest 2006 gap 55 um vs alpha=1 Yukawa limit 56 um
import numpy as np
from scipy.optimize import brentq
def pull(force,s,rmax):
    # deltaV(r)=int_r^inf g(r')/r'^2 dr'; W=int_s (z-s) int_z V r dr dz = int_s^inf V r (r-s)^2/2 dr
    r=np.geomspace(s,rmax,40001); g=force(r)/r**2
    c=np.concatenate([[0],np.cumsum((g[1:]+g[:-1])/2*np.diff(r))]); V=c[-1]-c
    return np.trapezoid(V*r*(r-s)**2/2,r)
A=lambda L:(lambda r:1-(1-np.exp(-.914*r/L))**3)
B=lambda L:(lambda r:np.exp(-(.914*r/L)**3))
C=lambda L:(lambda r:np.exp(-3*.914*r/L))
for s,lam in ((55,56),(55,44*1.0),(52,38.6),(60,38.6)):
    y=lam**3*np.exp(-s/lam)
    print("gap",s,"Yukawa",lam,{n:round(brentq(lambda L:pull(f(L),s,60*max(L,s))-y,8,400),1) for n,f in (("[1-e^-x]^3",A),("1-exp(-x^3)",B),("1-exp(-3x)",C))})
