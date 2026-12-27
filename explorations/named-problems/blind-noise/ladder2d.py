"""Weak-noise ladder for Sorkin's smeared 2D rule. A field element of null momentum p is scattered to null momentum k by an
added element with amplitude W(r), r=pk/(eps rho). Predicted growth of E phi^2: rate = eps^1.5 sqrt(rho) I/(sqrt2 pi)."""
import numpy as np
from scipy.special import k0,hankel1,exp1
from scipy.integrate import quad
# e(xi)=int_xi^inf (1-2x+x^2/2)e^-x/x dx = E1 -2e^-xi + (1+xi)e^-xi/2
x,w=np.polynomial.legendre.leggauss(4000); t=(x+1)/2; xi=45*t**4; wt=w/2*45*4*t**3
e=exp1(xi)-2*np.exp(-xi)+(1+xi)*np.exp(-xi)/2
def W(r):
    z=2*np.sqrt(abs(r)*xi)
    return 1-2*np.sum(wt*e*(2*k0(z) if r<0 else 1j*np.pi*hankel1(0,z)))
print("sum rule W(0):",W(1e-9))
for r in (.01,.1,1,10,100): print(r,abs(W(r))**2,abs(W(-r))**2)
f=lambda s:np.exp(-s/2)*(abs(W(np.exp(s)))**2+abs(W(-np.exp(s)))**2)
I=quad(f,-16,9.5,limit=400)[0]; I+=2*2*np.exp(-9.5/2)
print("I=",I," rate/(eps^1.5 sqrt rho)=",I/np.sqrt(2)/np.pi)
