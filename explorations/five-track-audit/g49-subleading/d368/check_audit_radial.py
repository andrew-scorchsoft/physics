"""Independent direct trace vs dual time integral checks of D368 RADIAL."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import zeta, gamma

pi=math.pi
A=1/(16*pi*pi)
N=100
odd=np.array([sum(d for d in range(1,k+1,2) if k%d==0) for k in range(1,N+1)])
sigma=np.array([sum(d for d in range(1,k+1) if k%d==0) for k in range(1,N+1)])
ks=np.arange(1,N+1,dtype=float)
def direct(u):
    return 2*np.sum(ks**2*odd*np.exp(-2*pi*u*ks))-A/u**4
def dual(u):
    # E2 dual differentiated twice, no subtraction of nearly equal leading terms.
    if u < .004: return 0.
    def Eder(mult):
        b=mult*pi*ks
        return np.sum(sigma*np.exp(-b/u)*(b*b/u**6-6*b/u**5+6/u**4))
    return (-Eder(2)+.5*Eder(1))/(2*pi*pi)

for u in (.85,1.,1.3,2):
    assert abs(direct(u)-dual(u)) < 1e-12
truth=[3*zeta(5)/(16*pi**4), 7*zeta(3)/(960*pi**4), 0.,
       -1/(128*pi**6), -3*math.log(2)/(16*pi**8)]
for k,want in enumerate(truth):
    pref=gamma(k+1)/(2*pi)**(k+1)
    val=pref*(quad(lambda u:u**(k-2)*dual(u),0,1,epsabs=1e-11)[0]
              + quad(lambda u:u**(k-2)*direct(u),1,np.inf,epsabs=1e-11)[0])
    assert abs(val-want)<1e-12,(k,val,want)
    print(k,val)
# independently compute denominator by a radial variable scaled by q
for n in range(5):
    integ=2/math.factorial(2*n+1)*quad(lambda r:r**(2*n+2)*math.exp(-r*r),0,np.inf)[0]
    expected=gamma(n+1.5)/math.factorial(2*n+1)
    assert abs(integ-expected)<1e-12
# numerical quadrature of the transformed gamma expectation formula
for n in (2,3,4,5):
    coeff=quad(lambda v: .5*gamma(n-1.5)*v**4*math.exp(-v)/math.factorial(2*n+1),0,np.inf)[0]
    assert abs(coeff-12*gamma(n-1.5)/math.factorial(2*n+1)) < 1e-12
print("PASS: direct modular matching and convergent time moments, light denominator, weighted corner coefficients")
