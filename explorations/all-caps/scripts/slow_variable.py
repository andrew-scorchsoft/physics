"""s = 1: is the slow-conversion variable b = w psi/zeta of a softer star (softness k) below the linear star's b_L at the same (v,y)?
Prints (b-b_L)/(rho Delta), rho = 4 pi r^2 eps_c. As k -> 1 and rho -> 0 the series in PROOF.md section 5 gives (32/15)/7 = 0.3048."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
s=1.;k0=1/s
def rhs(k):
    def f(x,U):
        v,y,z,X=U;E=1/(1-2*v);w=y+z;g=(v+y)*E;G=g*g+(4*v+2*y)*E
        return [z-v,2*y-w*g,2*z-k*w*g,-G+X*(3-g-w*E)+k*g*X-k0*X*X]
    return f
def star(th,k,x1,dense=True):
    r0=1e-4;x0=np.log(r0);R=r0*r0
    return solve_ivp(rhs(k),[x0,x1],[R/3,th*R,R,3*s],rtol=1e-11,atol=1e-22,method='LSODA',dense_output=True)
def bL(v,y,th0,x0):
    def F(p):
        U=star(p[0],k0,p[1]).y[:,-1]; return [U[0]/v-1,U[1]/y-1]
    p=fsolve(F,[th0,x0],xtol=1e-11);U=star(p[0],k0,p[1]).y[:,-1];return U,p
for k in (1.01,1.05,1.5,3.):
  sol=star(.3,k,0.)
  for r in (.05,.1,.2,.3):
    U=sol.sol(np.log(r));UL,p=bL(U[0],U[1],.3,np.log(r))
    print('k',k,'rho',r*r,'Delta',UL[2]-U[2],'(b-bL)/(rho*Delta)',((U[1]+U[2])*U[3]-(UL[1]+UL[2])*UL[3])/(UL[2]-U[2])/r**2)
