"""Exact symbolic and independent numerical checks of a finite Wilson split; toy not string integrand."""
import sympy as s
import numpy as np
from numpy.polynomial.hermite import hermgauss

y,p,z,a,l,beta,c,C=s.symbols('y p z a ell beta c C', positive=True)
x=s.symbols('x', real=True)
W0=s.exp(-a*z*z/2)
W1=W0*(1+l*z*z)
# Gaussian convolution for W0 and W1, mean z and covariance C.
H0=(1+a*C)**(-s.Rational(1,2))*s.exp(-a*z*z/(2*(1+a*C)))
R=1+l*(C/(1+a*C)+z*z/(1+a*C)**2)
H1=H0*R
assert s.simplify(s.diff(H0,C)-s.diff(H0,z,2)/2)==0
assert s.simplify(s.diff(H1,C)-s.diff(H1,z,2)/2)==0
assert s.simplify(s.diff(R,C)-s.diff(R,z,2)/2-s.diff(s.log(H0),z)*s.diff(R,z))==0
# Source-labelled two derivatives in a mixed transport. At physical split C_h+C_l=C.
Q=s.exp(2*s.pi*s.I*x-2*s.pi*y)
D=lambda f:y*s.diff(f,y)
sig=s.symbols('sig',real=True)
H=lambda v:1+l*v/(1+a*v)
Ct=C+beta*s.exp(-s.Rational(1,2)*0)/s.sqrt(y)-beta/s.sqrt(y*s.exp(sig))
F=Q*H(C)
F_bad=s.exp(2*s.pi*s.I*x-2*s.pi*y*s.exp(sig))*H(Ct)
E=s.simplify((s.diff(F_bad,sig,2)-s.diff(F_bad,sig)).subs(sig,0)-(D(D(F))-D(F)))
expected=Q*(-2*s.pi*beta*l*s.sqrt(y)/(1+a*C)**2-3*beta*l/(4*s.sqrt(y)*(1+a*C)**2)-a*l*beta**2/(2*y*(1+a*C)**3))
assert s.simplify(E-expected)==0
F_good=s.exp(2*s.pi*s.I*x-2*s.pi*y*s.exp(sig))*H(C)
assert s.simplify((s.diff(F_good,sig,2)-s.diff(F_good,sig)).subs(sig,0)-(D(D(F))-D(F)))==0
# Independent Gauss-Hermite convolution at finite arbitrary positive covariances.
nodes,w=hermgauss(50);w=w/np.sqrt(np.pi)
def avg(f,z,c):
 return np.sum(w*f(z+np.sqrt(2*c)*nodes))
def w0(z):return np.exp(-.35*z*z/2)
def w1(z):return w0(z)*(1+.23*z*z)
for cp,cl,u in [(0.3,.7,.4),(.6,.4,-.8),(.1,.9,0)]:
 for f in [w0,w1]:
  direct=avg(f,u,cp+cl)
  split=sum(w[i]*avg(f,u+np.sqrt(2*cl)*nodes[i],cp) for i in range(len(w)))
  assert abs(direct-split)<5e-13
 # Neutral-weighted conditional average of ratio is required; averaging ratios alone fails.
 den=avg(w0,u,cp+cl);num=avg(w1,u,cp+cl)
 ratio=lambda zz:avg(w1,zz,cp)/avg(w0,zz,cp)
 wrong=sum(w[i]*ratio(u+np.sqrt(2*cl)*nodes[i]) for i in range(len(w)))
 assert abs(wrong-num/den)>1e-5
print('Heat, ratio drift, full marked cancellation, fake enhanced E, Gauss-Hermite convolution: PASS')
