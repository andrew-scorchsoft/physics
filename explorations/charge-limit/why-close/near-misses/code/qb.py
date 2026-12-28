# charge at which the leading (two-body) binding energy of the lightest scalar in global AdS4 vanishes
import numpy as np
from scipy.integrate import quad, cumulative_simpson
def qb(D,n=400001):
    mu2=D*(D-3)
    x=np.linspace(0,np.pi/2,n)[1:-1]; r=np.tan(x); J=1/np.cos(x)**2
    g=1+r*r; ph=g**(-D/2); dp=-D*r*ph/g
    I=lambda f: np.concatenate([[0],cumulative_simpson(f*J,x=x)])
    T=lambda f: (lambda c:c-c[-1])(I(f))
    m=I(r*r*(D*D*ph**2/g+g*dp**2+mu2*ph**2))
    h=T(r*(4*D*D*ph**2/g+4*g*dp**2)/g)
    E=I(2*D*r*r*ph**2/g); a=T(E/r**2)      # per unit q
    dg=-2*m/r
    grav=I(-r*r*dp**2*(g*h/2+dg)-mu2*r*r*ph**2*h/2+r*r*ph**2*(-D*D*dg/g**2-D*D*h/2/g))[-1]
    el=I(r*r*ph**2*2*D*a/g)[-1]            # times q^2
    nrm=I(r*r*ph**2*2*D/g)[-1]
    # nrm*w2 + q^2*el + grav = 0
    return np.sqrt(-grav/el), -grav/nrm, -el/nrm
if __name__=="__main__":
    for D in [2,3,4,5,5.449,6,7,8,11.61,20,50,100,200]:
        q,gr,el=qb(D); print(D,'q_b/D=%.6f'%(q/D),' (1-q_b/D)*D=%.5f'%((1-q/D)*D), 'w2(q=D)/D=%.5f'%((gr+D*D*el)/D))
