"""Referee 1. A matching LOWER bound for the links' scatter in flat space (Theorem C only gives an upper one), and a
counterexample to step 3's bound on cosh(eta).
First-order (one point at a time) part of the variance, units pi rho/24 = 1, S = s^2, along one direction of the cone:
  D(L,S) = J(L) exp(-S^2) - 12 int_1^inf dx (x-1) J(xL) [exp(-x^2S^2)/(2x) - S sqrt(pi)/2 erfc(xS)]
and Var(field) >= (1/24 pi^2)(1/2) sqrt(24/(pi rho)) int dOmega L dL int_0^inf dS |D|^2.
It commutes with stretching L, so J = L^(-1+i om) diagonalises it: lower bound = int |h^(om)|^2 m1(om), h = sqrt(L) J."""
import numpy as np
from scipy.special import erfc
g,w=np.polynomial.legendre.leggauss(12)
def grid(a,b,n): e=np.linspace(a,b,n+1); h=(e[1]-e[0])/2; return (e[:-1,None]+h*(1+g)).ravel(),np.tile(w*h,n)
y,wy=grid(0,16,1600)              # y=ln x
l,wl=grid(-12,1.6,120)            # ln S
S=np.exp(l); x=np.exp(y)
def m1(om):
    K=np.empty(len(S),complex)
    osc=np.exp(1j*om*y)*(x-1)*wy           # dx x^-1 = dy
    for i,s in enumerate(S): K[i]=np.sum(osc*(np.exp(-(x*s)**2)/(2*x)-s*np.sqrt(np.pi)/2*erfc(x*s)))
    return np.sum(wl*S*abs(np.exp(-S*S)-12*K)**2)
if __name__=="__main__":
    oms=[0,.25,.5,.75,1,1.25,1.5,1.75,2,2.25,2.5,2.75,3,3.5,4,5,6,8,12,20,40]
    v=[m1(o) for o in oms]; print('om : m1',' '.join('%g:%.4f'%z for z in zip(oms,v)))
    f=np.linspace(0,10,401); print('minimum over 0<=om<=10: %.4f'%min(m1(o) for o in f),' limit at large om: sqrt(pi/8) = %.4f'%np.sqrt(np.pi/8))
    print('at S->0 the defect vanishes only if i om(1-i om) = -6, impossible for real om')
    # cosh(eta) for x=(t,r)=(sqrt(r^2+s^2),r): claimed cosh eta >= c * L L'(s^2/L^2+s'^2/L'^2)/(s s') with L=r
    for r in(1,.1,.01,.001):
        s=sp=1.;r2=1.; t,t2=np.hypot(r,s),np.hypot(r2,sp); ce=(t*t2-r*r2)/(s*sp)
        print("  r=%g s=1, r'=s'=1, theta=0: cosh eta %.3f, bound with L=distance %.3f, bound with L=time %.3f"%(r,ce,r*r2*(s*s/r**2+sp*sp/r2**2)/(s*sp),t*t2*(s*s/t**2+sp*sp/t2**2)/(2*s*sp)))
