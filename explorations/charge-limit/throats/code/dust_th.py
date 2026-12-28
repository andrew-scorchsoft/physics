import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def amp(x,S=34):
    e=x*x-1;K=np.sqrt(3*x*x/e);sg=lambda k:1.5/e-k*k/(2*x*x)
    f=lambda s,y:[y[1],y[2]*y[1]-2*y[0]*sg(y[2]),2*x*x*sg(y[2])-2*y[1]*y[2]/y[0]]
    s0=1e-4;k1=2*x*x*sg(0)/3
    z=solve_ivp(f,(s0,S/K),[s0,1-sg(0)*s0**2,k1*s0],rtol=2.3e-14,atol=1e-16,method='DOP853').y[:,-1]
    s=np.sqrt(1-8*(2/x**2-1));return sg(z[2])*np.exp((1-s)/2*S)
xs=np.linspace(1.336,1.37,8);print([(round(x,4),round(amp(x),5)) for x in xs])
a=brentq(amp,1.336,1.36,xtol=1e-10);print('threshold x=',a,'x^2=',a*a,'r^2=',(a*a-1)/(6-3*a*a))
D=np.array([71.938,98.452,134.738,184.398]);x=np.array([1.31297529,1.32073225,1.32638285,1.33050245]);print('extrap x_max',np.polyfit(1/D,x,2)[-1],np.polyfit(1/D,x,3)[-1],np.sqrt(1.8))
