import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
f=lambda x,y:[y[0]*(y[1]-1),y[1]*(3-y[0]-y[1])]
v0=1e-8
s=solve_ivp(f,[0,14],[v0,3-.6*v0],rtol=1e-12,atol=1e-14,dense_output=True)
g=lambda x:2*s.sol(x)[1]-s.sol(x)[0]
xs=np.linspace(0,14,5000);i=np.argmax(np.array([g(x) for x in xs])<0)
x=brentq(g,xs[i-1],xs[i]);V,U=s.sol(x);print(V,U,np.sqrt(V**3*U/4/np.pi))
