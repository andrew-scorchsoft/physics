"""Check 2, item 2. The one-point part of the links' scatter, by a different route from the referee: a second Mellin transform, in S.
For J = L^(-1+i om) the transform of D(S) over S is exact:
   Dhat(p) = 1/2 Gamma(p/2) * [1 - 6/((p+1)(p-i om)(p+1-i om))],  Re p > 0,
and Plancherel gives m1(om) = (1/2 pi) int |Dhat(1/2+i tau)|^2 d tau. The bracket isn't identically zero, so m1 > 0 for every real om."""
import numpy as np
from scipy.special import loggamma
from scipy.integrate import quad
def m1(om):
    def f(t):
        p=.5+1j*t; return abs(.5*np.exp(loggamma(p/2))*(1-6/((p+1)*(p-1j*om)*(p+1-1j*om))))**2
    return quad(f,-60,60,points=sorted({0.,om,-1.,1.}),limit=2000,epsabs=1e-12)[0]/(2*np.pi)
print('m1:',' '.join('%g:%.4f'%(o,m1(o)) for o in(0,.5,1,2,3,5,8,12,20,40)))
print('limit sqrt(pi/8)=%.4f, minimum on a grid 0..50: %.4f at the far end'%(np.sqrt(np.pi/8),min(m1(o) for o in np.linspace(0,50,501))))
print('roots of s(1-s)=-6:',np.roots([1,-1,-6]),'(real, so never s = i om)')
# D(S) as S->0 for om=1: constant plus an oscillating term that the referee's text leaves out
from scipy.special import erfc,gamma
def D(S,om):
    y=np.linspace(0,np.log(8/S),400001); x=np.exp(y); g=np.exp(1j*om*y)*(x-1)*(np.exp(-(x*S)**2)/(2*x)-S*np.sqrt(np.pi)/2*erfc(x*S))
    h=y[1]-y[0]; return np.exp(-S*S)-12*h*(g.sum()-.5*(g[0]+g[-1]))
s=1j
for S in(1e-2,1e-3,1e-4): print('S=%g  D(S)=%s   const+osc=%s'%(S,np.round(D(S,1.),4),np.round(1+6/(s*(1-s))-3*gamma(s/2)/(1+s)*S**(-s),4)))
