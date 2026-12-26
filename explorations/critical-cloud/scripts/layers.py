"""How far a heavier outer layer, or gas that can't shed heat, goes past 2.4345. Follows the zero mode to its first zero. About 5 seconds."""
# units G=kT/mbar_inner=1. ratio M = outer particle mass / inner; response c^2 = gamma*kT/mbar. zero mode: dDP/dx = 4 f rho m/r, DP=-rho c^2 (f'+3f)
import numpy as np
from scipy.integrate import solve_ivp
def cloud(M,gam,xi):
    r0=1e-3
    def rhs(mu):
        def F(x,s):
            r=np.exp(x); lP,m,f,D=s; rho=np.exp(lP)*mu
            return [-m*mu/r, 4*np.pi*r**3*rho, -3*f-D/(rho*gam/mu), 4*f*rho*m/r]
        return F
    e=lambda x,s:s[3]; e.terminal=True; e.direction=1
    s0=[0,4*np.pi/3*r0**3,1,-3*gam]
    a=solve_ivp(rhs(1),(np.log(r0),np.log(xi)),s0,events=e,rtol=1e-10,atol=1e-14,max_step=.05)
    va=(a.y[1]/np.exp(a.t))
    if a.status==1: return va.max(), va[-1]
    b=solve_ivp(rhs(M),(np.log(xi),np.log(xi)+12),a.y[:,-1],events=e,rtol=1e-10,atol=1e-14,max_step=.05)
    vb=b.y[1]/np.exp(b.t); return max(va.max(),vb.max()), vb[-1]
print("uniform, gamma=1  :",cloud(1,1,1.0),"expect onset 2.4345")
print("uniform, gamma=5/3: max stable GM/R",cloud(1,5/3,1.0))
for M in (1.2,2,50): print("outer",M,"x heavier: best stable GM/R",max(cloud(M,1,xi)[0] for xi in np.geomspace(.3,3,60)))
