# static nodeless charged scalar stars in global AdS4, units of 1709.07880 (weak gravity charge q=Delta)
import numpy as np
from scipy.integrate import solve_ivp
def rhs(r,y,q,mu2):
    m,h,A,E,P,Pp = y    # E = r^2 A'/sqrt(h); h: g_tt=-g h
    g=1+r*r-2*m/r; sh=np.sqrt(h); Ap=E*sh/r**2
    a2=q*q*A*A*P*P/(g*h)
    rho=E*E/r**4+2*(a2+g*Pp**2+mu2*P*P)
    dm=r*r*rho/2
    dlh=r*(4*a2+4*g*Pp**2)/g
    dE=2*q*q*r*r*A*P*P/(g*sh)
    gp=2*r-2*dm/r+2*m/r**2
    dPp=((mu2-q*q*A*A/(g*h))*P-(2*g/r+g*dlh/2+gp)*Pp)/g
    return [dm,h*dlh,Ap,dE,Pp,dPp]
def shoot(P0,A0,q,D,R=30.,tol=1e-11,full=False):
    mu2=D*(D-3); r0=1e-4
    # series
    c=(mu2-q*q*A0*A0)*P0/6
    rho0=2*(q*q*A0*A0*P0*P0+mu2*P0*P0)
    y0=[rho0*r0**3/6,1.,A0+q*q*A0*P0*P0*r0**2/3,2*q*q*A0*P0*P0*r0**3/3,P0+c*r0**2,2*c*r0]
    ev1=lambda r,y,*a: 1+r*r-2*y[0]/r-1e-6
    ev1.terminal=True
    ev2=lambda r,y,*a: y[4]+0.02*P0          # crossed zero
    ev2.terminal=True
    ev3=lambda r,y,*a: y[4]-3*P0-1  # blow up
    ev3.terminal=True
    ev4=lambda r,y,*a: (y[5] if r>1e-2 else -1)
    ev4.terminal=True; ev4.direction=1
    s=solve_ivp(rhs,(r0,R),y0,args=(q,mu2),method='LSODA',rtol=tol,atol=tol*1e-3,events=[ev1,ev2,ev3],dense_output=False)
    return s
def endval(P0,A0,q,D,**k):
    """growing-mode sign/size: + means diverges up, - crosses zero"""
    s=shoot(P0,A0,q,D,**k); 
    return s
