"""Exact algebra and independent Green-function checks for D393 dual shape report."""
import sympy as s
import numpy as np
from scipy.integrate import quad
from scipy.special import gammaincc, gamma
from math import pi, exp, sqrt
R,y,Lb,t,vol,p=s.symbols('R y Lb t vol p', positive=True)
rho=R/Lb
ls=Lb*y**s.Rational(1,4)
rB=s.simplify(R/ls); gA=s.simplify(1/(y*rB)); rA=1/rB
lp=s.simplify(Lb*rho**(-s.Rational(1,3)))
R9=s.simplify(lp*rA*gA**(-s.Rational(1,3))); R11=s.simplify(lp*gA**s.Rational(2,3))
assert s.simplify(R9/(Lb/rho*s.sqrt(y)))==1
assert s.simplify(R11/(Lb/rho/s.sqrt(y)))==1
A=s.simplify(R9*R11); v=s.simplify(A/lp**2)
assert s.simplify(v-rho**(-s.Rational(4,3)))==0
assert s.simplify(y*s.diff(v,y))==0
assert s.simplify(A/lp**3-1/R)==0 # unit full-torus M2 mass
assert s.simplify(v**3-rho**(-4))==0
assert s.simplify(R9/R11-y)==0
# Lower Planck factor for volume derivative, fixed l9
l9=s.symbols('l9',positive=True); Lb_at_l9=(R*l9**7)**s.Rational(1,8)
assert s.simplify((R/Lb_at_l9)**(-s.Rational(4,3))-(R/l9)**(-s.Rational(7,6)))==0
# Hyperbolic shape metric
x,dx,dy=s.symbols('x dx dy',real=True)
H=(vol/y)*s.Matrix([[1,x],[x,x*x+y*y]])
dH=H.diff(x)*dx+H.diff(y)*dy
assert s.simplify(H.det()-vol**2)==0
assert s.simplify(s.trace((H.inv()*dH)**2)/4-(dx**2+dy**2)/(2*y**2))==0
# Geodesic vs linear mixed second mark
v0,y0=s.symbols('v0 y0',positive=True)
F=s.Function('F')
v_linear=v0*s.sqrt(1-t*t); y_linear=y0*s.sqrt((1+t)/(1-t))
assert s.simplify(s.diff(F(v_linear,y_linear),t).subs(t,0)-s.diff(F(v0,y0*s.exp(t)),t).subs(t,0))==0
assert s.simplify(s.diff(F(v_linear,y_linear),t,2).subs(t,0)-s.diff(F(v0,y0*s.exp(t)),t,2).subs(t,0)+v0*s.diff(F(v0,y0),v0))==0
# Buscher nonlinear coefficient at fixed physical R, log lower dilaton common
assert s.simplify((s.log(gA)-s.log(rA)/2).expand(force=True)-(-s.log(y)-s.log(rB)/2).expand(force=True))==0
phiA_geo=-t+t/4
phiA_lin=-t-s.log(1-t/2)/2
assert s.diff(phiA_lin-phiA_geo,t).subs(t,0)==0
assert s.diff(phiA_lin-phiA_geo,t,2).subs(t,0)==s.Rational(1,8)
# Free squared-mass vertex/seagull
u,w,p2=s.symbols('u w p2',positive=True); b=u*s.exp(t)+w*s.exp(-t); P=p2+b
assert s.simplify(s.diff(1/P,t).subs(t,0)+(u-w)/(p2+u+w)**2)==0
assert s.simplify(s.diff(1/P,t,2).subs(t,0)-s.diff(1/P,t).subs(t,0)-2*(u-w)**2/(p2+u+w)**3+2*w/(p2+u+w)**2)==0
# Shape derivative of a known Einstein torus momentum squared eigenvalue:
qm,qn=s.symbols('qm qn',integer=True)
msq=(qm-qn*x)**2/(vol*y)+qn**2*y/vol
D=lambda f:s.simplify(y*s.diff(f,y))
assert s.simplify(D(D(msq))-msq)==0
# Circle-integrated G6, sphere area; exact Schwinger derivative identities
r,z,S,zc=s.symbols('r z S zc',positive=True)
G6=1/(4*s.pi**3*(r*r+z*z)**2)
G5=s.integrate(G6,(z,-s.oo,s.oo)); assert s.simplify(G5-1/(8*s.pi**2*r**3))==0
omega4=8*s.pi**2/3; assert s.simplify(omega4*r**4*s.diff(G5,r))==-1
flux=-s.uppergamma(s.Rational(5,2),zc)/s.gamma(s.Rational(5,2))
Ds=lambda x:s.simplify(-zc*s.diff(x,zc)/2)
assert s.simplify(Ds(flux)+zc**s.Rational(5,2)*s.exp(-zc)/(2*s.gamma(s.Rational(5,2))))==0
assert s.simplify(Ds(Ds(flux))-Ds(flux)-(s.Rational(9,2)-zc)*zc**s.Rational(5,2)*s.exp(-zc)/(4*s.gamma(s.Rational(5,2))))==0
# independent numerical Fourier sum vs real-space image representation
for L in (.8,3.,15.):
  for r in (.7,4.):
    for zz in (.0,.37*L):
      ns=np.arange(-1000,1001); R2=r*r+(zz+ns*L)**2
      real=np.sum(1/(4*pi**3*R2**2)); deriv=np.sum(-r/(pi**3*R2**3))
      mus=np.abs(2*pi*ns/L)
      a=mus*r; phase=np.cos(2*pi*ns*zz/L)
      four=np.sum(phase*(1+a)*np.exp(-a))/(L*8*pi**2*r**3)
      four_d=-np.sum(phase*(3+3*a+a*a)*np.exp(-a))/(L*8*pi**2*r**4)
      # Conservative image-series tail bound of two decreasing r^-4 tails
      tail=2/(4*pi**3*L**4)/(3*(999)**3)
      assert abs(real-four)<1.1*tail+1e-13, (L,r,zz,real,four,tail)
      dtail=2*r/(pi**3*L**6)/(5*999**5)
      assert abs(deriv-four_d)<1.1*dtail+1e-12
# independent direct 5D heat derivative vs incomplete gamma expression
for r,S in ((.7,.25),(2.,.4),(4.,12.),(6.,.4)):
  integrand=lambda q:-(8*pi*pi/3)*r**5/(2*q)*(4*pi*q)**(-2.5)*exp(-r*r/(4*q))
  val=quad(integrand,0,S,epsabs=3e-13)[0]
  formula=-gammaincc(2.5,r*r/(4*S))
  assert abs(val-formula)<1e-10,(r,S,val,formula)
# exact source-independent integrated monopole to numerical accuracy across L/r
for L,r in ((.4,3.),(2.,1.),(15.,2.)):
  ns=np.arange(-400,401)
  def pos_der(z): return np.sum(r/(pi**3*(r*r+(z+ns*L)**2)**3))
  norm=(8*pi**2/3)*r**4*quad(pos_der,-L/2,L/2,epsabs=1e-13)[0]
  assert abs(norm-1)<1e-7,(L,r,norm)
print('D393 dual shape: exact scale, Einstein/Buscher/geodesic contacts, KK seagull, periodic kernel and compact heat flux checks passed.')
