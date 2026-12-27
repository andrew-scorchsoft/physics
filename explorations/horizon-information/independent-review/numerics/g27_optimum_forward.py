"""Send the numerically optimal incident news (top singular vector of K_d) forward through
the double-null and Bondi codes: does the absorbed fraction equal ||K_d||^-2, and what
happens when the amplitude is raised to order-one energy?"""
import numpy as np
from scipy.interpolate import CubicSpline
from g27_linear_norm import kernel_table,k2fun,norm
from g27_nonlinear import dn_auto,bondi_auto
K2=k2fun(kernel_table(N=300,beta=11.,rtol=1e-9)); n=4096
for zero in (False,True):
    for d in (3.,10.,20.):
        w,a,Pn=norm(K2,d,n,zero,vec=True); s=CubicSpline(np.r_[0,(np.arange(n)+.5)/n,1],np.r_[1.5*Pn[0]-.5*Pn[1],Pn,1.5*Pn[-1]-.5*Pn[-2]]*np.sqrt(n/d))
        for I0 in (1e-6,1e-2,.3):
            f=lambda v:np.array([np.sqrt(2*I0)*s(v/d)]); I,M=dn_auto(f,d,N=110); I2,M2=bondi_auto(f,d,N=110,nt=1500)
            print('zero-end' if zero else 'free-end','d=%g I=%.3g rho=%.8f  (M/I)/rho: double-null %.7f  bondi %.7f'%(d,I[0],w**-2,(M/I)[0]*w*w,(M2/I2)[0]*w*w),flush=True)
