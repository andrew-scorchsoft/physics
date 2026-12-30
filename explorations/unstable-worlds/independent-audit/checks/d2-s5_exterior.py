# exterior shell [rho_w,rho_c], Dirichlet both ends: g'' = ((lam+1)(lam+2)/sinh^2 - nu^2) g
import numpy as np
from scipy.linalg import eigh_tridiagonal
from s1_thresholds import xnu, theta
def shell(rw,rc,nu,k=3,N=8000):
    h=(rc-rw)/N; r=rw+h*np.arange(1,N); s=np.sinh(r)/np.sinh(rc)
    w=eigh_tridiagonal((2/h**2-nu**2)*s**2,-(1/h**2)*s[:-1]*s[1:],select='i',select_range=(0,k-1),eigvals_only=True)
    return -w  # C/sinh(rc)^2
for m in (-4.45,-5.955,-6.25,-6.77,-7.20):
    nu=np.sqrt(-4-m); p=np.pi/nu; x=float(xnu(nu)); rw=10.
    print(f'm2={m}: Gamma L in WALL units for shell width f*pi/nu:',{f:float(f'{np.sqrt(max(shell(rw,rw+f*p,nu,1)[0],0))*np.sinh(rw+f*p)/np.sinh(rw):.4g}') for f in (0.99,1.05,1.5,2.,3.)},
     f' cutoff units, wide: {np.sqrt(shell(rw,rw+4.5*p,nu,1)[0]):.5f} (x={x:.5f}); tower ratio M2_0/M2_1={shell(rw,rw+4.5*p,nu,2)[0]/shell(rw,rw+4.5*p,nu,2)[1]:.1f} vs e^(2pi/nu)={np.exp(2*p):.1f}')
