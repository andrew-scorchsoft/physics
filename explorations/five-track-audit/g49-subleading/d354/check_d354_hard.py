import sympy as s
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma
h,T,L,w=s.symbols('h T L w', positive=True)
v=s.symbols('v', nonnegative=True)
expr=16/h**2*(1-(1+h/(4*T))*s.exp(-h/(4*T)))
assert s.simplify(s.integrate(v*s.exp(-h*v/4),(v,0,1/T))-expr)==0
for j in range(5):
 dj=s.diff(expr,h,j)
 assert s.simplify(s.limit(dj,h,0,dir='+')-(-s.Rational(1,4))**j/((j+2)*T**(j+2)))==0
for H in [0.,.01,1.,2.,10.,100.]:
 for X in [0.,.01,1.]:
  for j in [0,1,2]:
   a=quad(lambda u:u**(-3-j)*np.exp(-X*u-H/(4*u))/4**j, 1.3,np.inf,epsabs=1e-11)[0]
   b=1/(4**j*(j+2)*1.3**(j+2))
   assert a<=b+1e-11
   c=quad(lambda u:u**(-3-j)/(2.1+u)*np.exp(-H/(4*u))/4**j,1.3,np.inf,epsabs=1e-11)[0]
   assert c<=1/(4**j*(j+3)*1.3**(j+3))+1e-11
# Exact h row and stationary combination.
k,b,c=s.symbols('k b c')
v=[3*(8*b-(6+n)*c)/(k*(n+1)) for n in range(3)]
assert s.simplify(v[2]-2*v[1]+v[0]-(8*b-5*c)/k)==0
assert s.simplify((3*v[2]-4*v[1]+v[0])/3)==0
# E=2w d/dw on scalar f. Δ_J f from chain rule and ∆w=6/h² and gradw²=4w/h².
f=1/(1-w);E=lambda u:2*w*s.diff(u,w)
cl=lambda u:s.factor((1-w)**2*u/f)
dJ=6*s.diff(f,w)+4*w*s.diff(f,w,2)
assert s.simplify(cl(dJ)-(6+2*w))==0
assert s.simplify(cl(E(f))-(2*w-2*w**2))==0
assert s.simplify(cl(E(E(f)))-(4*w+4*w**2))==0
assert s.simplify((dJ/6-5*E(f)/6-E(E(f))/6)/f-1)==0
print('heat-kernel exact coefficients, derivative bounds, affine hard rows, and analytic q-free second-order operator PASS')
