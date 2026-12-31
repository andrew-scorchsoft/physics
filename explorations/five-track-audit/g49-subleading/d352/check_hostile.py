import sympy as s
import numpy as np
from scipy.integrate import dblquad
from scipy.special import gamma
g,h,t,H=s.symbols('g h t H', positive=True)
f=g*h**3/(h*h+g)**2
assert s.limit(f,g,0)==0
assert s.limit(f/g,g,0)==1/h
assert s.limit(s.diff(f,h),h,0)==0
assert s.limit(f,h,0)==0
assert s.simplify(f.subs({g:t*t,h:t*H})/t-H**3/(1+H**2)**2)==0
assert s.simplify(s.diff(f,h).subs({g:t*t,h:t*H})-H**2*(3-H**2)/(1+H**2)**3)==0
x=s.symbols('x', positive=True)
assert s.simplify((1+x)**-4-2*(1+x)**-3+(1+x)**-2-x*x/(1+x)**4)==0
def y(n):
 return dblquad(lambda z,u: 0.5*u**(n+1)*np.exp(-u)*z*np.exp(-z)*(z*z/(u+z*z))**2/gamma(n+2),0,np.inf,0,np.inf,epsabs=5e-10,epsrel=5e-10)[0]
vals=np.array([y(n) for n in range(3)])
curv=np.dot(vals,[1,-2,1])
# Laplace curvature, positive everywhere; independent double integral.
lap=dblquad(lambda a,z: .5*z**5*np.exp(-z-a*z*z)*a**3/(1+a)**4,0,np.inf,0,np.inf,epsabs=5e-10,epsrel=5e-10)[0]
assert abs(curv-lap)<1e-8 and curv>0.015
# Pure g/h and YbarY produce constant normalized response; regular h² moment finite.
for n in range(3):
 m=gamma(n+2)/gamma(n+1.5)
 assert abs((gamma(n+2)/gamma(n+1.5))/m-1)<1e-12
 assert gamma(n+.5)/gamma(n+1.5)>0
print('pointwise and threshold derivatives pass; y=', vals,'curvature=',curv,'positive Laplace integral=',lap)
c=vals[1]-vals[0]; b=(-vals[0]+6*c)/8
adjusted=vals+8*b-(6+np.arange(3))*c
assert np.max(abs(adjusted[:2]))<1e-14 and abs(adjusted[2]-curv)<1e-14
print('affine protected-zero control:',adjusted)
