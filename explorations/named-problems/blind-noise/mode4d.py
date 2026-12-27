"""Mean modes of phi=c*sum over links, D=4, density 1: solve c*chi(s)=1, chi=int e^{-pi t^4/24} e^{-s t0} d^4y (at rest), Re s>0 is unstable."""
import numpy as np
from scipy.special import kv
from scipy.optimize import root
x,w=np.polynomial.legendre.leggauss(600);t=(x+1)/2*5.5;wt=w/2*5.5
def chi(s): return 4*np.pi*np.sum(wt*t**2*np.exp(-np.pi*t**4/24)*kv(1,s*t))/s   # int over H^3 of e^{-s t cosh} = 4 pi K1(st)/(st)
print("check  s^2 chi at small s vs 2 pi sqrt6:",0.02**2*chi(.02),2*np.pi*6**.5)
for c in (-.3,-.1,-.03,-.01,-.003,-.001):
    m=np.sqrt(-c*2*np.pi*6**.5);best=None
    for re in (.3,.1,.01,.001,-.001):
        r=root(lambda z:[(c*chi(complex(*z))-1).real,(c*chi(complex(*z))-1).imag],[re*m,m],tol=1e-12)
        if r.success and r.x[1]>0 and (best is None or r.x[0]>best[0]): best=r.x
    print("c",c,"mass from Johnston",m,"mode s=",best)
