"""Mean-square growth rate from sprinkling noise.
WN: density noise only, n(x,y)->rho V: S=S0+eps a^2 int G_reg(x-y)^2 S(y): root of 1=eps a^2 (4pi/s) int t^2 G^2 K1(s t)dt.
IND: treat phi(y) as independent of the layer counts (sharp): a^2=(4pi/s) int t^2 (sum b_n^2 P_n) K1."""
import numpy as np
from green import *; from scipy.optimize import brentq
def wn(b,a,z=None):
    tau=np.linspace(.01,60 if z is None else 40,6000); g=green(tau,b,a,z); I=trap(tau*g*g,tau)
    f=lambda s,e:e*a*a*4*np.pi/s*trap(tau**2*g*g*k1(s*tau),tau)-1
    lo=.76 if z else 1e-4
    return I,lambda e:brentq(f,lo,30,args=(e,)) if f(lo,e)>0 else np.nan
if __name__=="__main__":
    for L,free,z in ((3,{},-25.384+3.795j),(5,{4:230,5:-80},None)):
        b,a=data(L,free); I,r=wn(b,a,z); print("L",L,"b",np.round(b,3),"a",round(a,4),"sum b^2",round((b*b).sum(),1),"int tau G^2",I)
        s,w=nodes(L); P=polys(L,s); q=(b*b)@P
        ind=brentq(lambda x:4*np.pi/x*np.sum(w*s*s*q*k1(x*s))-a*a,1e-3,60); print("  IND sharp rate of rms:",ind/2)
        for e in (1,.3,.1,.05,.03,.01,1e-3,1e-4,1e-6): x=r(e); print("  eps %g: rms rate (nonlocal units) %.4f  asymptotic sqrt %.4f | per discreteness length %.4f"%(e,x/2,abs(a)*np.sqrt(4*np.pi*e*I)/2,x/2*e**.25))
