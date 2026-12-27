"""Beyond the paper: near-optimal profiles at FIXED incident energy I~1 (r_h=1, hole mass 1/2)
as d grows; is the excess over the linear infimum O(I/d)?  Linear optimum fed to the tube code."""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from g27_linear_norm import kernel_table,k2fun,norm
from g27_nonlinear import tube
K2=k2fun(kernel_table(N=300,beta=11.,rtol=1e-9)); n=4096
for I0 in (.1,1.):
    for d in (10.,30.,100.,300.):
        w,v,_=norm(K2,d,n,vec=True); a=CubicSpline((np.arange(n)+.5)/n,v*np.sqrt(n/d)*np.sign(v[0]))
        run=lambda M,N=100:tube(lambda t:np.array([np.sqrt(2*M)*a(t)]),d,N=N,nt=int(8*d)+100)
        m=I0/w**2
        for _ in range(4): r=run(m); m*=(I0/r['I'][0])
        r=run(m); dd=r['d'][0]; rr=norm(K2,dd,n)**-2; q=r['M'][0]/r['I'][0]/rr
        print('I=%.4f d=%.3f (M/I)/rho(d)=%.5f  excess*d/I=%.3f  d^2 M/I=%.4f  resid %.0e'%(r['I'][0],dd,q,(q-1)*dd/r['I'][0],dd*dd*r['M'][0]/r['I'][0],r['Iflux'][0]/r['I'][0]-1),flush=True)
