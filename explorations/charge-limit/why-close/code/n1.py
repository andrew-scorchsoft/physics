# n=1: exact scale-free edge a/r. ds2=p^2 AdS2+dp2/F+F dphi2, A=a dt/R, P=a/p. P=1 at p0=2/3=a. threshold mode R^-1/2
import numpy as np
from scipy.integrate import solve_ivp
sph={2:1.122112,4:1.033534,5:1.022851,6:1.016930,7:1.013271,8:1.010827,10:1.007823}
def end(q,p0,D):
    a2=p0**2*(1-p0)*(1+3*p0);M=(p0**3-p0-a2/p0)/2;m2=D*(D-3)
    F=lambda p:p*p-1-2*M/p-a2/p**2
    k=q*q*a2-.25
    # near p0: 2 f' = (m2-k/p0^2) f
    e=1e-7
    def rhs(p,y):return [y[1]/(p*p*F(p)),p*p*(m2-k/p**2)*y[0]]
    z=lambda p,y:y[0];z.terminal=True
    f1=(m2-k/p0**2)/2
    s=solve_ivp(rhs,[p0+e,80],[1+f1*e,p0*p0*2*e*f1],rtol=1e-11,atol=1e-14,events=z,method='LSODA')
    if len(s.t_events[0]):return -1
    p=s.t[-1];return s.y[1,-1]/(p**3)+D*s.y[0,-1]
for D in sph:
    r=[]
    for p0 in (2/3,):
        qs=np.linspace(.5*D,1.3*D,60);prev=None
        for q in qs:
            if end(q,p0,D)<0:break
            prev=q
        lo,hi=prev,q
        for _ in range(45):
            c=(lo+hi)/2
            if end(c,p0,D)<0:hi=c
            else:lo=c
        r.append(lo/D)
    print('Delta=%g n=1 D=%.5f  E=%.5f'%(D,r[0],r[0]*sph[D]))
