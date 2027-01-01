"""Independent exact checks of D393 dual-shape and prior-mark audit."""
import sympy as s

t,w,u,P,v,y,rho = s.symbols('t w u P v y rho', positive=True)
a = s.symbols('a', real=True)
A = s.Matrix([[0,1],[1,0]])
D = s.diag(-1,1)
U,V=A+s.I*D,A-s.I*D
for X,Y in [(A,D),(D,D),(U,V),(U,U),(V,V)]:
    assert X*Y+Y*X == s.trace(X*Y)*s.eye(2)
assert s.trace(U*V)==4 and s.trace(U*U)==s.trace(V*V)==0
# Linear versus exponential metric contact: log volume is log det /2.
S=s.eye(2)+t*U+a*V
assert s.simplify(s.diff(s.log(S.det())/2,t,a).subs({t:0,a:0}))==-2
assert s.simplify(s.diff(s.trace((t*U+a*V)**2)/32,t,a))==s.Rational(1,4)
# Buscher exponents fixed Einstein length and 9D radius.
ls=y**s.Rational(1,4)
rB=rho/ls
gB=1/y
gA=s.simplify(gB/rB)
lp=s.simplify(gA**s.Rational(1,3)*ls)
assert lp==rho**(-s.Rational(1,3))
assert s.simplify((ls/rB/lp)*(gA*ls/lp))==rho**(-s.Rational(4,3))
assert s.simplify((ls/rB)/(gA*ls))==y
# Propagator differentiation; constant non-shape component P-u-w.
B=P-u-w+u*s.exp(t)+w*s.exp(-t)
assert s.simplify(s.diff(1/B,t,2).subs(t,0)-2*(u-w)**2/P**3+(u+w)/P**2)==0
assert s.simplify((s.diff(1/B,t,2)-s.diff(1/B,t)).subs(t,0)-2*(u-w)**2/P**3+2*w/P**2)==0
# SFT vs sigma coordinates and universal coupling shift.
for sign in [1,-1]:
    G=s.series((1+t)**s.Rational(sign,4),t,0,3).removeO()
    mapped=G.subs(t,a+a*a/2)
    assert s.series(mapped/(1+a*a/32),a,0,3).removeO()==1+sign*a/4
# Minimal superstring benchmark ratios.
h,mu,Astar=s.symbols('h mu Astar', positive=True)
AA=-Astar*mu**h; BB=-h*s.log(mu)/2; K0=-AA
assert s.simplify(s.diff(AA,mu,2)/s.diff(AA,mu)**2-(1/h-1)/K0)==0
assert s.simplify(s.diff(BB,mu)/s.diff(AA,mu)-1/(2*K0))==0
# Compact Green Fourier coefficient by differentiating transform of simple pole.
r,k=s.symbols('r k', positive=True)
assert s.simplify(-s.diff(s.pi/r*s.exp(-k*r),r)/(8*s.pi**3*r)-(1+k*r)*s.exp(-k*r)/(8*s.pi**2*r**3))==0
z=s.symbols('z',positive=True)
Phi=-s.uppergamma(s.Rational(5,2),z)/s.gamma(s.Rational(5,2))
DD=lambda f:-z*s.diff(f,z)/2
assert s.simplify(DD(Phi)+z**s.Rational(5,2)*s.exp(-z)/(2*s.gamma(s.Rational(5,2))))==0
assert s.simplify(DD(DD(Phi))-DD(Phi)-(s.Rational(9,2)-z)*z**s.Rational(5,2)*s.exp(-z)/(4*s.gamma(s.Rational(5,2))))==0
print('PASS: mixed chiral contacts, dual shape, KK Hessian, SFT coupling, minimal superstring ratios, compact Green kernel and split flux')
