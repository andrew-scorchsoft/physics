"""Check the symbolic equations, example, and conservative proof margins."""
import sympy as s
x,M,g,F,p = s.symbols('x M g F p', positive=True)
v=1-x**3
rhs=((2+x**3)*x*p+M*F-g*F**3)/(x*x*v)
def D(h):
    return v*(s.diff(h,x)+p*s.diff(h,F)+rhs*s.diff(h,p))
def L(h,a):
    return -D(D(h))+v*(M+2+x**3-a*g*F**2)*h/x**2
assert s.simplify(L(F/x,1))==0
psi=s.sqrt(v)*p
assert s.simplify(L(psi,3)+9*x**4*psi/4)==0
E=x**2*v*p**2/2+g*F**4/4-M*F**2/2
assert s.simplify(D(E)/v-3*x*(1-x**3/2)*p**2)==0
sol=3*x**3/(s.sqrt(2)*(2-x**3))
assert s.simplify(s.diff(sol,x,2)-rhs.subs({F:sol,p:sol.diff(x),M:0,g:4}))==0
# Strict inequalities with outward intervals and rational input endpoints
from mpmath import iv
iv.dps=45
q=lambda a,b: iv.mpf(a)/b
a=q(95,100)
ell=iv.sqrt(2)*iv.pi/3
z=-iv.ln(1-a)/3+iv.ln(1+a+a*a)/6+(iv.atan2(2*a+1,iv.sqrt(3))-iv.pi/6)/iv.sqrt(3)
assert z<ell
assert -iv.ln(q(6,10000))/3+iv.ln(3)/6+iv.pi/(6*iv.sqrt(3))<2*ell
assert 1-q(9994,10000)**3<q(18,10000)
assert 3*q(9994,10000)**2>q(299,100)
assert q(9,8)*iv.exp(-q(27,10)*ell)<q(21,1000)
assert 1-64*q(18,10000)>a**3
assert q(21,1000)/a**2<q(24,1000)
alpha=q(299,100)
assert alpha**4/(6*iv.exp(3*q(24,1000)/alpha**2))>q(7,2)**2
low=q(87,100)
assert iv.exp(-q(18,10000)*63)>low
assert q(3,16)+q(24,1000)*q(15,2)<q(368,1000)
assert low*((q(49,8))**q(1,4)-q(368,1000)/(2*iv.sqrt(low)))**4>3
assert iv.sqrt(9*low)-q(96,1000)>q(9,4)**2/2
assert 3*q(9,8)>iv.pi
print("Symbolic identities and numerical proof margins passed")
