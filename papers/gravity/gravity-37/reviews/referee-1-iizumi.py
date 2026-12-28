"""(1) Iizumi's gap, 2 pi (kappa/R) <P,(-Lap)^-1 P> over all space, against Theorem 1's, mode by mode. Radial Green functions in closed form.
(2) How far the edge jitters, per mode and summed over l, in transverse-traceless gauge."""
import sympy as sp, numpy as np
from scipy.special import spherical_jn
r,x,R=sp.symbols('r x R',positive=True)
print('units: 4G(Q-K) per mode, R=1')
def cmp_(l,src,name):
    """src: HP, supported in 0<r<1. P is the solution regular at 0 and decaying at infinity (what the full-space inverse gives)."""
    lam=l*(l+1); mu=lam-2; n=sp.Integer(2*l+1)
    Pin=(r**(-l)*sp.integrate(sp.expand(x**(l+1)*src.subs(r,x)),(x,0,r))+r**(l+1)*sp.integrate(sp.expand(x**(-l)*src.subs(r,x)),(x,r,1)))/n
    Pin=sp.expand(Pin); assert sp.simplify(-sp.diff(Pin,r,2)+lam*Pin/r**2-src)==0
    PR=Pin.subs(r,1)
    # theirs: 4G*2pi*kappa/R * <P,(-Lap)^-1 P>, 2pi*4G*kappa = 1/2
    th_el=sp.integrate(sp.expand(src*Pin),(r,0,1))/(lam*mu)
    our_el=sp.integrate(sp.expand(src*(Pin-PR*r**(l+1))),(r,0,1))/(lam*mu)
    print(f'  electric, l={l}, {name}: theirs {th_el}, ours {our_el}, P(R)={PR}, theirs-ours-P(R)^2(2l+1)/(lam mu) =',sp.simplify(th_el-our_el-PR**2*n/(lam*mu)))
for l in (2,3):
    lam=l*(l+1)
    f=r**(l+1)*(1-r**2)**3                              # P itself vanishes at the edge
    cmp_(l,sp.expand(-sp.diff(f,r,2)+lam*f/r**2),'P zero at R')
    cmp_(l,sp.expand(r**(l+1)*(1-r**2)**2),'P not zero at R')
print('  magnetic: theirs (lam/mu)(1/R) int_0^infinity P^2, ours the same integrand up to R: equal for data inside the ball')
print('edge shift, TT gauge, units of 4 pi G per mode; X=-(p\'+p/R)/(2 mu R), time shift T=-P(R)/(l(l-1)R)')
def var(l,kmax):
    k=np.linspace(1e-3,kmax,int(400*kmax)); lam=l*(l+1); mu=lam-2
    j=spherical_jn(l,k); jp=spherical_jn(l,k,derivative=True); c=np.sqrt(2/np.pi)
    u=c*k*j; up=c*k*(j+k*jp)                            # u_k(1), d/dr u_k(1)
    X2=lam*mu*((2/k**2)*(up+u)/(2*mu))**2/(2*k)          # F=r^3E=sqrt(lam mu) phi, p=2F/k^2
    T2=lam*mu*(u/k**2/(l*(l-1)))**2*k/2
    d=k[1]-k[0]; return X2.sum()*d,T2.sum()*d
for l in (2,3,8): print('  l=%d'%l,[tuple(round(v,6) for v in var(l,K)) for K in (50,200,800)])
L=np.array([4,8,16,32,64,128]); s=np.array([(l*l*np.array(var(l,40*l))) for l in L]); print('  l^2 x variance for l=',L.tolist(),np.round(s,4).tolist())
