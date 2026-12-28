"""Mean number of past links of a point 'today' with the exact interval volume, no near-light-cone approximation.
rho*Int 4 pi r^2 a^4 exp(-rho V) deta dr, V = Int a^4 * vol(overlap of two balls) deta. Compared with the leading formula in links.py."""
import numpy as np, links as K
from math import pi
def lens(R1,R2,d):   # overlap volume of balls R1,R2, centres d apart
    R1=np.maximum(R1,0); R2=np.maximum(R2,0); m=np.minimum(R1,R2)
    v=pi*(R1+R2-d)**2*(d*d+2*d*(R1+R2)-3*(R1-R2)**2)/(12*np.maximum(d,1e-300))
    return np.where(d>=R1+R2,0,np.where(d<=abs(R1-R2),4/3*pi*m**3,v))
def V(u,ey,e0,r,n=16):   # split at the kinks: ey+(D-r)/2, ey+(D+r)/2
    D=e0-ey; pts=[ey,ey+(D-r)/2,ey+(D+r)/2,e0]; l,w=np.polynomial.legendre.leggauss(n); out=0
    for p,q in zip(pts[:-1],pts[1:]):
        for li,wi in zip((l+1)/2,w/2):
            e=p+(q-p)*li; out=out+wi*(q-p)*u.a(e)**4*lens(e-ey,e0-e,r)
    return out
def count(u,rho,n1=160,n2=240):
    e0=u.eta0; l,w=np.polynomial.legendre.leggauss(n1); D=e0*((l+1)/2)**2; wD=w/2*e0*2*(l+1)/2   # denser near today
    l2,w2=np.polynomial.legendre.leggauss(n2); D=D[:,None]; ey=e0-D
    A=u.A(ey,np.full_like(ey,e0)); smax=np.minimum(D*D,np.sqrt(45/(rho*pi/24*A)))         # s = D^2-r^2, cut where rho V ~ 45
    s=smax*((l2+1)/2); ws=smax*w2/2; r=np.sqrt(np.maximum(D*D-s,0))
    return rho*(wD[:,None]*ws*2*pi*r*u.a(ey)**4*np.exp(-rho*V(u,ey,e0,r))).sum()
if __name__=="__main__":
    print("flat, rho T^4 = 1e4: exact/leading %.4f"%(count(K.U(0,0,0,flat=True),1e4)/(pi*6**.5*100)))
    for nm,u in [("radiation",K.U(0,1,0)),("matter",K.U(1,0,0)),("ours",K.U(K.Om,K.Or,K.OL))]:
        J=u.J(u.eta0,0,u.eta0,'plain')[0]
        for x in (1e3,1e4,1e6,1e8,1e10):
            rho=x/u.t0**4; print("%-9s rho t^4=%.0e  exact %.4g   leading %.4g   ratio %.4f"%(nm,x,count(u,rho),2*pi*6**.5*rho**.5*J,count(u,rho)/(2*pi*6**.5*rho**.5*J)))
