"""Exact Kasner (2/3,2/3,-1/3) diamond, tips at t0=1 -+ R on a comoving geodesic. B=0, E^2=8/27 at t=1. V4 and A by exact null cones."""
import numpy as np
from scipy.optimize import fsolve
p1,p3=2/3,-1/3; gx,gw=np.polynomial.legendre.leggauss(24)
def cone(t0,t,th):   # point reached at t from tip t0, covector angle th; returns rho,z and theta-, t-derivs
    s=t0+(t-t0)*(gx+1)/2; W=gw*(t-t0)/2; k,q=np.sin(th),np.cos(th); kt,qt=q,-k
    a,b=s**(-2*p1),s**(-2*p3); D=k*k*a+q*q*b; Dt=2*(k*kt*a+q*qt*b); sg=np.sign(t-t0)
    f=lambda c,m,mt:(np.sum(W*c*m*D**-.5),np.sum(W*c*(mt*D**-.5-.5*m*D**-1.5*Dt)))
    (r,rt),(z,zt)=f(a,k,kt),f(b,q,qt)
    Dn=k*k*t**(-2*p1)+q*q*t**(-2*p3)
    return sg*r,sg*z,sg*rt,sg*zt,sg*t**(-2*p1)*k*Dn**-.5,sg*t**(-2*p3)*q*Dn**-.5
def run(R):
    t1,t2=1-R,1+R; A=0;V=0
    for x,wt in zip(gx,gw):
        th=np.pi*(x+1)/2; wth=wt*np.pi/2
        for (ta,tb,sgn) in ((t1,t2,-1),(t2,t1,1)):
            def eq(u):
                a=cone(ta,u[0],th); b=cone(tb,u[0],u[1]); return [(a[0]-b[0])/R,(a[1]-b[1])/R]
            te,_=fsolve(eq,[1.,th],xtol=1e-14)
            if sgn==-1:
                r,z,rt,zt,_,_=cone(ta,te,th); A+=wth*2*np.pi*te**p1*r*np.sqrt(te**(2*p1)*rt**2+te**(2*p3)*zt**2)
            for y,wy in zip(gx,gw):
                t=ta+(te-ta)*(y+1)/2; r,z,rt,zt,rd,zd=cone(ta,t,th)
                J=abs(rd*zt-zd*rt)
                V+=sgn*wth*wy*abs(te-ta)/2*2*np.pi*r*J*(t*t-1)/2
    return A,V
Rs=np.array([.08,.16,.24,.32]); E2=8/27; a=[];v=[]
for R in Rs:
    A,V=run(R); a.append((A-4*np.pi*R**2)/(R**6*E2)/np.pi); v.append((V-2*np.pi*R**4/3)/(R**8*E2)/np.pi)
print(a,v); M=np.vander(Rs**2,4,increasing=True)
print('dA/(pi R^6E^2) ->',np.linalg.solve(M,a)[0],' predicted',8/135,'; dV4/(pi R^8 E^2) ->',np.linalg.solve(M,v)[0],'predicted',17/945)
