import numpy as np
from scipy.integrate import trapezoid as tz
s0,gam=8.,1.8                      # galaxy correlation length and slope (assumed, CMASS-like)
xi=lambda s:(s/s0)**-gam
Hz=100*np.sqrt(.3*1.57**3+.7)/1.57 # comoving km/s per Mpc/h at z=0.57
th=np.linspace(0,np.pi,4001)
def zsh(s,dv):                     # dv: relative velocity error, km/s; returns estimator in the paper's units (H=100)
    d=dv/Hz; mu=np.cos(th); r=np.sqrt(s*s-2*s*d*mu+d*d)
    return tz(100*s*mu*(1+xi(r)),th)/tz(1+xi(r),th)
s=np.array([3.5,4.5,6,8,10.3,13.5,18])  # central bins read from Fig. 6
k=np.array([zsh(x,1.) for x in s]); print('estimator shift per 1 km/s',dict(zip(s,k.round(2))))
sig=np.array([1.2,1.2,1.2,1.3,1.4,1.5,1.5])          # errors read by eye, i band
mod=np.array([-.6,-.95,-1.45,-1.85,-2.1,-2.2,-1.95]) # best-fit i-band curve read by eye (db=0.47)
w=1/sig**2
A=(w*mod*k).sum()/(w*mod*mod).sum(); print('shift in db per km/s',.47*A,' km/s needed to fake db=0.44: %.1f'%(.44/(.47*A)),' one sigma (0.16): %.1f'%(.16/(.47*A)))
print('paired error',2*51/np.sqrt(190277))
