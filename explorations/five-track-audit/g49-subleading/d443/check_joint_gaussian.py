"""Exact normalized Gaussian-fibre diagnostic, not full physical measure."""
import sympy as S
from math import erf, exp, sqrt, pi
z,d,b,x,y,u,v,i1,i2=S.symbols('z d b x y u v i1 i2', real=True)
h=S.Matrix([[x+y,u-S.I*v],[u+S.I*v,x-y]])/S.sqrt(2)
A=S.Matrix([[d/2,b],[0,-d/2]])
I=S.Matrix([i1,i2]); K=h*A-A*h
Q=S.expand(S.trace(K.H*K)+(I.H*h*h*I)[0])
Q=Q.subs({i1**2:z-b*b,i2**2:z+b*b,i1*i2:d*b}).expand()
H=S.hessian(Q,(x,y,u,v))/2
expected=S.Matrix([[z,-b*b,b*d,0],[-b*b,z+2*b*b,-b*d,0],[b*d,-b*d,z+b*b+d*d,0],[0,0,0,z+b*b+d*d]])
assert S.simplify(H-expected)==S.zeros(4)
q=S.symbols('q',positive=True)
Schur=H[:2,:2]-H[:2,2:]*H[2:,2:].inv()*H[2:,:2]
Schur=Schur.subs(d*d,(z*z-q*q)/q).subs(b*b,q).applyfunc(S.factor)
assert S.simplify(Schur-S.Matrix([[z-q+q*q/z,-q*q/z],[-q*q/z,z+q+q*q/z]]))==S.zeros(2)
assert S.simplify(Schur.det()-(z*z+q*q))==0
p,l=S.symbols('p l',real=True)
a=z+q+(z*z-q*q)/q
Hl=S.Matrix([[z+l,-q,p,0],[-q,z+2*q+l,-p,0],[p,-p,a+l,0],[0,0,0,a+l]])
D=S.factor(Hl.det().subs(p*p,z*z-q*q))
assert S.simplify(D-(l+q+z)*(l*q+q*z+z*z)*(l*l*q+l*q*q+2*l*q*z+l*z*z+q*q*z+z**3)/q**2)==0
assert S.simplify((S.diff(D,l)/D).subs(l,0)/2-(q*q+q*z+z*z)/(z*(q*q+z*z)))==0
v0=2-S.sqrt(2)
assert S.simplify(q*v0*v0-(1+q)**2*v0+1+q*q-(S.sqrt(2)-1)*(1-q)**2)==0
D1=D.subs(z,1)
tr1=S.factor(S.diff(S.log(D1),l).subs(l,0))
tr2=S.factor(-S.diff(S.log(D1),l,2).subs(l,0))
mu=tr1/2; m2=S.factor((tr1*tr1+2*tr2)/4)
radial=S.Rational(96)*q**3*(1-q*q)/(1+q*q)**5
assert S.integrate(radial,(q,0,1))==S.Rational(3,2)
assert S.integrate(S.factor(radial*mu),(q,0,1))==S.Rational(21,10)
assert S.simplify(S.integrate(S.factor(radial*m2),(q,0,1))-(S.Rational(73,10)-3*S.log(2)))==0
assert S.limit(mu,q,0)==1 and S.limit(m2,q,0)==2
assert S.Rational(21,10)-S.Rational(3,2)==S.Rational(3,5)
a0=0.75; P=erf(a0); joint=P*(P-2*a0*exp(-a0*a0)/sqrt(pi))
assert abs(P*P-0.505741548)<1e-6 and 0<joint<P*P
print('D443 exact normal Hessian, Schur, gap, EW moments, characteristic escape and finite angle truncation passed')
