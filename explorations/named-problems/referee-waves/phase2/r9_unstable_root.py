"""Report 4.4 says 1 = eps a^2 (4pi/sigma) int tau^2 G^2 K1(sigma tau) dtau has a positive root 'for every member and every eps'.
Test for the L=3 member, whose averaged Green function itself grows like exp(gamma tau) tau^-3/2 cos(..): the integral only converges for sigma>=2 gamma."""
import sys; sys.path.insert(0,"../phase1")
import numpy as np, mpmath as mp
from scipy.special import kve
from scipy.optimize import root
from r1_zeros import gz,BD,pi
from r6_green import G
a,b=BD
r=root(lambda v:[(f:=gz(v[0]+1j*v[1],*BD)).real,f.imag],[-25.4,3.8],tol=1e-13).x; Z0=r[0]+1j*r[1]
h=1e-5; gp=(gz(Z0+h,*BD)-gz(Z0-h,*BD))/(2*h); m=np.sqrt(-Z0); gam=abs(m.imag); print("Z0",Z0,"gamma per lk",gam)
def Gp(t): return np.array([2*complex(-(1/gp)*m*mp.besselj(1,m*x)/(4*pi*x)).real for x in t])
def Gt(t): return G(t,BD)+Gp(t)
print("check G(0+) =",Gt(np.array([.01]))[0]," -b0/a^2 =",-b[0]/a**2)
e=np.concatenate([np.linspace(1e-3,8,60),np.linspace(8,60,120)[1:]]); x,w=np.polynomial.legendre.leggauss(8)
hh=(e[1:]-e[:-1])/2; T=((e[1:]+e[:-1])/2)[:,None]+hh[:,None]*x; W=(hh[:,None]*w).ravel(); T=T.ravel(); g=Gt(T)
def rhs(s):  # /eps ; tail beyond 60 ~ int tau^-3/2
    f=T*T*g*g*kve(1,s*T)*np.exp(-s*T); tail=0
    if s<=2*gam*1.0001: tail=2*60*np.mean(f[T>50]*T[T>50]**1.5)/60**1.5
    return a*a*4*pi/s*(np.sum(W*f)+tail)
R=rhs(2*gam); print("rhs/eps at sigma=2gamma:",R," => no root (S simply follows mean^2) for eps <",1/R)
