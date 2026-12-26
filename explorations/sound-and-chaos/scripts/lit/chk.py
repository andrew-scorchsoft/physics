# (*) at Q=0 versus Folkestad 2209.00013 eq (12), planar k=0, phi_ours=sqrt2 phi_F, L=1
import numpy as np
from scipy.integrate import quad
from math import sqrt,exp
for d in (3,4,5):
    n=d-1; r0=1.3
    pF=lambda r:0.4*r**-(d-0.4)-0.2*r**-(d+1.)        # phi_F
    dF=lambda r:-0.4*(d-0.4)*r**-(d+0.6)+0.2*(d+1)*r**-(d+2.)
    V=lambda p:-0.7*p**2+0.3*p**3-0.5*p**4             # subtracted: 2V_F, no c.c.
    m2=0
    h=lambda r:quad(lambda x:x*dF(x)**2/(d-1),r0,r,epsabs=1e-13)[0]
    hi=quad(lambda x:x*dF(x)**2/(d-1),r0,np.inf,epsabs=1e-13)[0]
    I=quad(lambda r:exp(h(r))*r**(d-1)*(r*r*dF(r)**2+2*V(pF(r)))/(d-1),r0,np.inf,epsabs=1e-12,limit=200)[0]
    w=exp(-hi)*(r0**d+I)
    # ours: b=1/r, q=exp int_0^b b phi_b^2/(2n); U=-n d+2V ; phi=sqrt2 phi_F
    q=lambda r:exp(hi-h(r))
    J=quad(lambda r:((-n*d+2*V(pF(r)))/(n*q(r))+d)*r**(d-1),r0,np.inf,epsabs=1e-12,limit=200)[0]
    print(d,w,r0**d+J)
