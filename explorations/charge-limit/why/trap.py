# zero-point check: scalar threshold on exact point-charge background versus R(m + 1/2 sum omega)
import numpy as np
from scipy.linalg import eig
from sph import cheb
def qth(Del,y0,N=120):
    a2=y0**2*(1+2*y0-3*y0**2);c1=y0*(1-y0**2+a2/y0**2);m2=Del*(Del-3)
    D,z=cheb(N);t=(1+z)/2;D=2*D  # t=y0/y in [0,1]; t=1 axis
    t=np.maximum(t,0);n=N+1
    y=lambda t:y0/t
    # psi=t^Del f ; eq in t: y=y0/t, d/dy=-(t^2/y0)d/dt. y^2F = y^4-y^2+c1 y-a2 ; let H=t^4*(y^2F)/y0^4
    H=1-t**2/y0**2+c1*t**3/y0**3-a2*t**4/y0**4
    # (1/y^2) d/dy(y^2F dpsi/dy)= t^2/y0^2 * t^2/y0 * d/dt( H y0^4/t^4 * t^2/y0 psi_t )= t^4 d/dt(H t^-2 psi_t)
    # psi=t^D f: psi_t=t^(D-1)(D f+t f'); 
    H1=-2*t/y0**2+3*c1*t**2/y0**3-4*a2*t**3/y0**4
    # t^4[H t^-2 psi_tt+(H1 t^-2-2H t^-3)psi_t]/t^D
    D2=D@D;I=np.eye(n);T=np.diag(t)
    f0=I;pt=Del*I+T@D;ptt=Del*(Del-1)*I+2*Del*T@D+T@T@D2
    L=np.diag(H)@ptt+np.diag(H1*t-2*H)@pt-m2*I
    B=-np.diag(t**2/y0**2)  # q^2 a^2 /y^2
    # divide by t: leading order at t=0 cancels -> row gives trivial 0=0 at t=0; use f'(0)=0
    L[-1]=D[-1] if t[-1]==0 else L[-1];B[-1]=0
    w=eig(L,B,right=False);w=w[np.isfinite(w)];w=w[(abs(w.imag)<1e-6*abs(w))&(w.real>0)&(w.real<1e6)].real
    return np.sqrt(w.min()/a2),np.sqrt(a2)
for y0 in (0.95,.7287,.6):
    for Del in (4,8,16,32,64):
        q,a=qth(Del,y0,140);m=np.sqrt(Del*(Del-3));R=y0/a;v=a/y0;tr=3-(1-v*v)/y0**2;om=np.sqrt(tr/2)
        print('y0 %.4f a %.4f Del %d q/Del %.5f  zero-point (q/R-m) %.4f  trap formula %.4f  bound 1.5'%(y0,a,Del,q/Del,q/R-m,om))
