# independent IVP check in areal r, compact y; AdS5 massless. variables phi,phi',A(e absorbed),A',M,  h; printed action
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def src(e2,p0,w0,De=4.,d=4,R=60.):
    m2=De*(De-d);n=d-1;e=np.sqrt(e2)
    def f(r,y):
        p,dp,w,E,M=y   # w=eA/h, E=A'/h
        F=1+r*r-M/r**(d-2)
        H=2/n*r*(dp*dp+w*w*p*p/F**2)
        rho=.5*E*E+F*dp*dp+w*w*p*p/F+m2*p*p
        dM=2/n*r**n*rho
        dF=2*r-dM/r**(d-2)+(d-2)*M/r**(d-1)
        return [dp,-(n/r+dF/F+H)*dp-(w*w/F**2-m2/F)*p,e*E-w*H,-n/r*E+2*e*p*p*w/F,dM]
    r0=1e-3
    p2=-(w0**2-m2)*p0/(2*d);E1=2*e*p0*p0*w0/d;rho0=(w0**2+m2)*p0**2
    H1=2/n*w0**2*p0**2
    y0=[p0+p2*r0**2,2*p2*r0,w0+(e*E1-w0*H1)*r0**2/2,E1*r0,2/n*rho0*r0**d/d]
    s=solve_ivp(f,(r0,R),y0,method="DOP853",rtol=1e-13,atol=1e-16)
    p,dp=s.y[0,-1],s.y[1,-1]
    return p+R*dp/De*(1)   # kills r^-De, leaves constant source
for (d,De,p0,w0,e2) in ((4,4.,1.21928909,7.16766094,10.531308862725),(3,3.,1.21751844,5.88834936,5.0213483844)):
    g=lambda a,b:brentq(lambda x:src(x,a,b,De,d),e2*.985,e2*1.015,xtol=1e-13)
    c=g(p0,w0);h=.02
    print(d,De,"e2 by shooting %.9f"%c,"grads",(g(p0+h,w0)-g(p0-h,w0))/2/h,(g(p0,w0+5*h)-g(p0,w0-5*h))/10/h,"second",(g(p0+h,w0)+g(p0-h,w0)-2*c)/h**2,(g(p0,w0+5*h)+g(p0,w0-5*h)-2*c)/(25*h*h))
