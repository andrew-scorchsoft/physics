"""Separated light-cone spectral/heat equivalence and all source scaling.
Dimensionless 6DD, 4 transverse k, two LC directions.
Physical proper time s=Xplus/(2pplus). Both null coordinates Wick continued.
"""
import itertools
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import kv

# Fixed p+ formulation: transverse Gaussian moment (normalization stripped).
def by_lightcone(Xp,Xm,M,a,r):
    # r even, one Cartesian component raised to r; all transverse moments
    # contribute pplus^(r/2) in this representation.
    m=math.prod(range(1,r,2)) if r else 1
    def f(P):
        s=Xp/(2*P)
        return .5/P*P**a*(math.pi/s)**2*m/(2*s)**(r/2)*math.exp(-P*Xm-s*M*M)
    return quad(f,0,np.inf,epsabs=1e-9,epsrel=1e-11)[0]
def by_heat(Xp,Xm,M,a,r):
    m=math.prod(range(1,r,2)) if r else 1
    def f(s):
        return .5/s*(Xp/(2*s))**a*(math.pi/s)**2*m/(2*s)**(r/2)*math.exp(-Xp*Xm/(2*s)-s*M*M)
    return quad(f,0,np.inf,epsabs=1e-9,epsrel=1e-11)[0]
def by_bessel(Xp,Xm,M,a,r):
    m=math.prod(range(1,r,2)) if r else 1
    beta=Xp*Xm/2
    A=2+a+r/2
    const=.5*(Xp/2)**a*math.pi**2*m/2**(r/2)
    return const*2*(M*M/beta)**(A/2)*kv(A,2*M*math.sqrt(beta))
for Xp,Xm,M in [(1.,.6,1.4),(.37,1.1,.42),(2.,3.,.7)]:
    for a,r in itertools.product(range(-4,3),range(0,5,2)):
        v,w,z=by_lightcone(Xp,Xm,M,a,r),by_heat(Xp,Xm,M,a,r),by_bessel(Xp,Xm,M,a,r)
        assert np.allclose([v,w],[z,z],rtol=1e-8,atol=1e-8),(Xp,Xm,M,a,r,v,w,z)
print("63 separate spectral p+, heat and Bessel integrals agree.")
# Weighted exponent: H source eta~h^(3/4), J~h, pplus~sqrt(h)/s.
# p<=4 probes enough Taylor coefficients; theorem identical all p.
from fractions import Fraction as F
N=0
for k,d,p,r in itertools.product(range(0,5,2),range(0,5,2),range(5),range(0,5,2)):
    if r>k or d+r>4:continue
    a=F(k-d,2)-r
    j=p+2-F(k,2)
    A=2+p+d+a+F(r,2)
    assert A==2+p+F(k+d-r,2) and A>=2
    assert j+F(3*(k+d),4)+a/2-A==0
    N+=1
print(N,"zero-mode, flux and spin cases exactly preserve the 2-power slope gap.")
# Fourier contact: (k^- - H) times propagator quotient polynomial in k^-.
# Its Fourier transform at nonzero light-cone time is zero distributionally;
# regularize by exp(-eps*(q^-)^2) then its Gaussian derivatives vanish.
from scipy.special import eval_hermite
for deg in range(7):
    X=.9
    vals=[]
    for eps in [.025,.0125,.00625,.003125,.0015625]:
        z=X/(2*math.sqrt(eps))
        v=abs((-1j)**deg*(-1)**deg*eval_hermite(deg,z)*math.sqrt(math.pi/eps)*math.exp(-z*z)/(2*math.sqrt(eps))**deg)
        vals.append(v)
    assert vals[-1]<1e-18,(deg,vals)
print("Polynomial inverse-propagator contacts decay at separated time under Gaussian regulator.")
