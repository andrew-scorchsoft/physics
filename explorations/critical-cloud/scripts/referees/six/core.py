# tiny core (v->0) of density ratio lam: does n reach 0 just outside it? t'=-K(u,t), u'=u(3-u)
import numpy as np
from scipy.integrate import solve_ivp
t0=-np.arctan(3)
for lam in (1.3,1.45,1.499,1.501,1.55,2):
    s=solve_ivp(lambda x,Y:[Y[0]*(3-Y[0]),-(np.sin(Y[1])**2+(1+2*Y[0])*np.sin(Y[1])*np.cos(Y[1])+4*Y[0]*np.cos(Y[1])**2)],[0,40],[3/lam,t0],rtol=1e-11,atol=1e-13)
    print(lam,'final t/pi',s.y[1,-1]/np.pi,'(t0/pi',t0/np.pi,')')
