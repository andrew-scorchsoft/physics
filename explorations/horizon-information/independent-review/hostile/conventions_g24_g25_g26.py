"""Convention tests: G26 rate normalisation, G24 slice choice, G25 integration constant."""
# G26: cost in m_v (paper) and in dm/dtau with the final static observer's clock (dv=dtau/sqrt(fmax)).
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq,minimize_scalar
Lam=3.
def rec(yb):
    R=lambda y:quad(lambda u:1/np.sqrt(1+u**3),0,y,epsabs=1e-13,epsrel=1e-13)[0]/y
    Rb=R(yb);p=yb*(np.sqrt(1+yb**3)*Rb-1)
    J=quad(lambda y:(1-3*R(y)**2)/(y*y*np.sqrt(1+y**3)),yb,8,epsabs=1e-12,epsrel=1e-12)[0]
    return Rb,np.sqrt(Lam)*J*p,1-Lam*Rb**2,3*J*J*yb**5/8
def Yend(F,A2,xb,xf):  # integrate from xb down with Y(xb)=A2; return Y(xf)
    e=lambda t,z:[-(4*F-(xb-t)*np.sqrt(max(z[0],0))/np.sqrt(1-(xb-t)))]
    return solve_ivp(e,(0,xb-xf),[A2],rtol=1e-11,atol=1e-14).y[0,-1]
def Fstop(A2,xb,xf): # constant rate stopping exactly at xf
    f=lambda F:Yend(F,A2,xb,xf)
    lo=A2/4/(xb-xf)*.5;hi=A2/4/(xb-xf)*3+3
    return brentq(f,lo,hi,xtol=1e-12)
def sq(xf):
    Rf=np.sqrt((1-xf)/Lam);tm=Rf-Lam*Rf**3/3
    r0=(tm/2*3/Lam)**(1/3); return np.sqrt(1-tm/r0-Lam*r0**2/3)
print(' y_b     x_b        A      F_*(m_v)   x_b*F_*/A^2   Fmin(tau)   x_b^2*Fmin/A^2  at x_f/x_b')
for yb in (3,2.8,2.791,2.7902):
    Rb,A,xb,Fb=rec(yb)
    Fs=Fstop(A*A,xb,0.)
    o=minimize_scalar(lambda s:Fstop(A*A,xb,s*xb)/sq(s*xb),bounds=(.02,.98),method='bounded',options=dict(xatol=1e-6))
    print(yb,'%.4e %.6f %.8g %.5f %.6g %.5f %.3f'%(xb,A,Fs,xb*Fs/A**2,o.fun,xb**2*o.fun/A**2,o.x))

from scipy.integrate import quad
# G24: same trapped family B=0: HR=1/a - a x^2. Curve t=const of the static patch of X_c: x=xi*..., proper length.
# static patch of comoving observer x=0: rho=a*x=Z in (-1,1), slice length int dZ/sqrt(1-Z^2)
print('flat-slice sup width',2,' static-slice sup width',2*quad(lambda s:1/np.sqrt(1-s*s),0,1)[0])
# G25: same law and charge, integration constant m>0
b=.5;Rh=1/3*(1-1e-3);al=b-Rh
for m in (0,1e-4,1e-6,1e-8):
    g=lambda r:np.sqrt((b-r)**2+2*m/r)
    ri=Rh-1e-6 
    print('m',m,[(rf,round(g(rf)/g(ri),3)) for rf in (1e-2,1e-4,1e-6,1e-8)])
