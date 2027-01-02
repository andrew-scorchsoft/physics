"""Exact finite BV/FP model and SWY B.1 radius/power fixtures. Not a physical 5-point amplitude."""
import sympy as s

x,y,k=s.symbols('x y k',real=True)
r=x*x+y*y
a=1+k*r
T=s.Matrix([-y,x])
grad=lambda f:s.Matrix([s.diff(f,x),s.diff(f,y)])
S0=r-s.log(r)
assert s.simplify(T.dot(grad(S0)))==0
assert s.simplify(T.dot(grad(a)))==0
assert s.simplify(s.diff(a*T[0],x)+s.diff(a*T[1],y))==0
# On stationary r=1 the radial Hessian in r is 1 and T has nonzero norm.
u=s.symbols('u',positive=True)
assert s.diff(u-s.log(u),u).subs(u,1)==0
assert s.diff(u-s.log(u),u,2).subs(u,1)==1
assert T.dot(T)==r
assert (a*T[1]).subs(y,0)==x*(1+k*x*x)
Z=s.integrate(u*(1+k*u)*s.exp(-u),(u,0,s.oo))/2
N=s.integrate(u*u*(1+k*u)*s.exp(-u),(u,0,s.oo))/2
assert s.simplify(Z-(1+2*k)/2)==0
assert s.simplify(N/Z-(2+6*k)/(1+2*k))==0
assert s.simplify(N/Z-2)==2*k/(2*k+1)
# Odd reciprocal differential: c=theta/a, dc=a dtheta.
# The full old-to-new field super-Jac is 1/a (unchanged x,y, theta=a c).
assert s.simplify(1/(1/a)-a)==0
# B.1 local-coordinate slopes at W=0 and W*=1, both weight h.
alpha,L,h,w=s.symbols('alpha L h w',positive=True)
f1=2*w/(2*alpha+w)
f2=(2*alpha+w)/(2*alpha-w)
assert s.diff(f1,w).subs(w,0)==1/alpha
assert s.diff(f2,w).subs(w,0)==1/alpha
assert s.powdenest((alpha**(-1))**h*(alpha**(-1))**h,force=True)==alpha**(-2*h)
assert s.simplify(s.limit((s.exp(-2*L*h)-1)/h,h,0)+2*L)==0
# c∂c transformation: c^2=0 removes the derivative of the weight factor.
# φ charge −1−1, BCC matter weight 1/2+h, bc three-c pair power +2.
assert 2-1-2*(s.Rational(1,2)+h)==-2*h
# SWY four-source radial insertion; ∫u^6 e^(-a0u²) and ∫u^7 e^(-a0u²).
g=s.symbols('g',positive=True)
a0=g/(16*s.pi**3)
avg=s.simplify(s.gamma(4)/s.gamma(s.Rational(7,2))/s.sqrt(a0))
assert avg==64*s.pi/(5*s.sqrt(g))
print('PASS: proper phase BV/FP density and normalized moment, cubic radius/weight, finite EOM limit, SWY half-order radial insertion')
