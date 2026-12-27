"""exact <phi^2>(t) for the volume-only model, homogeneous start: S=1+int_0^t kappa(t-t')S(t')dt', kappa(t)=eps a^2 4pi int_0^t tau sqrt(t^2-tau^2) G^2 dtau  (lk units)"""
import numpy as np
from r6_green import G,L5,pi
from scipy.interpolate import CubicSpline
a=L5[0]; tg=np.concatenate([[1e-3],np.linspace(.02,12,1200)]); g2=CubicSpline(tg,G(tg,L5)**2)
xg,wg=np.polynomial.legendre.leggauss(80)
def S(eps,tmax,h=.02):
    t=np.arange(0,tmax+h,h); k=np.zeros(len(t))
    for i,tt in enumerate(t[1:],1):
        for lo,hi in ((0,min(1.5,tt)),(1.5,min(5,tt)),(5,min(12,tt))):
            if hi<=lo: continue
            A,B=np.arcsin(lo/tt),np.arcsin(hi/tt); th=(xg+1)*(B-A)/2+A; ta=tt*np.sin(th); k[i]+=4*pi*np.sum(wg*(B-A)/2*(tt*np.cos(th))**2*ta*g2(ta))
    k*=eps*a*a; s=np.ones(len(t))
    for i in range(1,len(t)): # trapezoid
        s[i]=1+h*(np.dot(k[i:0:-1],s[:i])-.5*k[i]*s[0]); 
    return t,s
if __name__=="__main__":
    for eps in (1,.3,.1,.03):
        lk=eps**-.25; t,s=S(eps,14.5/lk)
        print("eps",eps,"rms(t in l units):"," ".join("%.2f:%.3g"%(x,np.interp(x/lk,t,s)**.5) for x in (1.05,2.45,3.85,5.25,6.65,8.05,9.45,10.85,12.25,13.65)))
