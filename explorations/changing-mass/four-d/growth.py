"""How fast does the step-by-step (Johnston link) rule grow in D=4, before any run?
Averaged response: G^ = L/(1+mu L), L(p)=int a e^{-V} e^{-p.x} d^4x, a=1/(2 pi sqrt6), rho=1.
Pole at p>0 (real or complex) => averaged field grows.  L(p)= (4 pi/p) int s^2 a e^{-c s^4} K1(p s) ds."""
import numpy as np, scipy.special as sp
from scipy.optimize import root
c=np.pi/24; a=1/(2*np.pi*np.sqrt(6))
x,w=np.polynomial.legendre.leggauss(400); s=(x+1)*2.6; w=w*2.6
def L(p): return 4*np.pi/p*np.sum(w*s*s*a*np.exp(-c*s**4)*sp.kv(1,p*s))
print("  mu   m*l   rate of mean (pole Re p)  Im p   small-m formula sqrt6/4 m^3")
for mu in (0.1,0.25,0.5,0.75,1.0,1.5,2.0):
    m=mu**.5; g=.612*m**3
    f=lambda z:[(1+mu*L(z[0]+1j*z[1])).real,(1+mu*L(z[0]+1j*z[1])).imag]
    best=None
    for g0 in (.2,.5,1): 
        r=root(f,[g*g0,m])
        if r.success and r.x[0]>0: best=r.x
    print(f"{mu:5.2f} {m:5.2f}  {best}   {g:.3f}")
