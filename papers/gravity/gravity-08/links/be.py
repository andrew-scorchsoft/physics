"""Small-s limit: is the critical linear star the Bonnor-Ebert sphere? Also the light-ring crossing."""
import sys; sys.path.insert(0,'..'); import numpy as np
from stars import cstar
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
# Newtonian isothermal sphere: psi''+2psi'/xi=exp(-psi). GM/(R c^2)=xi psi'. Stability at fixed outside pressure is lost at the first max of M sqrt(P)
f=lambda x,u:[u[1],np.exp(-u[0])-2*u[1]/x]
sol=solve_ivp(f,(1e-4,40),[1e-8/6,1e-4/3],rtol=1e-12,atol=1e-14,dense_output=True).sol
u=lambda x:x*sol(x)[1]
mp=lambda x:(lambda p,d:(x*x*d)*np.exp(-p/2))(*sol(x))
h=1e-4; dm=lambda x:(mp(x+h)-mp(x-h))/(2*h); xc=brentq(dm,5,8); print('Bonnor-Ebert xi %.4f contrast %.3f GM/(R cs^2) %.5f'%(xc,np.exp(sol(xc)[0]),u(xc)))
xm=brentq(lambda x:u(x+h)-u(x-h),7,12); print('largest xi psi_prime %.5f (no stability)'%u(xm))
for s in (.0005,.001,.003,.01,.03,.1,1/3,.6,1.):
    c,q=cstar(s); print('s %.4f C* %.7f C*/s %.5f  centre/surface density %.4f redshift %.5f'%(s,c,c/s,1/(1-q/s),(1-2*c)**-.5-1))
print('C*(s)=1/3 at s=%.6f'%brentq(lambda s:cstar(s)[0]-1/3,.68,.75,xtol=1e-7))
