"""Apply Gamma_A Gamma_B >= J^2+c^2 to the Diosi-Penrose model, Trillo-Navascues smearing f(z)=erf(z/2)/z (sigma=1; arXiv 2411.02287 eq 14).
k = noise strength / Diosi-Penrose strength.  Half-difference energies: a.a=(f(0)-f(L))/2 ; a.b from second differences.
Entangles at short times iff k^2 (a.a)^2 < (1+k^2)(a.b)^2.  Closed-form derivatives for L->0, plain double precision elsewhere."""
import numpy as np
from math import erf,exp,pi,sqrt
from scipy.optimize import brentq
f=lambda z:1/sqrt(pi) if z==0 else erf(z/2)/z
def f2(z):  # second derivative of erf(z/2)/z
    g=exp(-z*z/4)/sqrt(pi);return -g/2-2*g/z**2+2*erf(z/2)/z**3
f20=-1/(6*sqrt(pi))
def last(F,hi=2000.):
    d=np.geomspace(.05,hi,40000);v=np.array([F(x) for x in d]);i=np.where(v<0)[0]
    return None if len(i)==0 else brentq(F,d[i[-1]],d[i[-1]+1])
lon=lambda k:last(lambda d:k*abs(f20)-sqrt(1+k*k)*abs(f2(d)))
fin=lambda L,k:last(lambda d:k*(f(0)-f(L))/2-sqrt(1+k*k)*abs(f(d)+f(d+2*L)-2*f(d+L))/4)
tra=lambda k:last(lambda d:k*f(0)/2-sqrt(1+k*k)*f(d)/2)     # transversal, L -> infinity
print("k=1: longitudinal L->0 d_c/sigma = %.6f ; finite L: "%lon(1),[(L,fin(L,1)) for L in (.1,.3,1.,3.)],"; transversal L->inf %.5f"%tra(1))
print("TN quote 0.850872 (longitudinal) and 2.21093 (transversal). f2(d)/f2(0)*sqrt2 at 0.850872 = %.5f"%(f2(.850872)/f20*sqrt(2)))
h=.01;print("finite-difference check of f2(0.85): %.8f vs %.8f"%((f(.85+h)+f(.85-h)-2*f(.85))/h**2,f2(.85)))
for k in (3,1,.3,.1,.03,.01): print("  k=%-5g longitudinal d_c %s   transversal d_c %s"%(k,lon(k),tra(k)))
