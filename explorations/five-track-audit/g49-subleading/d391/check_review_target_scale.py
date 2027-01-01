import sympy as s
# Independent source normalisations and fixed-Einstein direction.
a,y,p=s.symbols('a y p', positive=True)
Dfix=lambda z:s.simplify(y*s.diff(z,y)+a*s.diff(z,a)/2)
gs=a*a/y
assert Dfix(gs)==0
assert Dfix(a**4/y**2)==0
Cd=gs**-1*a**((3-p)/2)
Cs=a**-1*gs**-2
Go=gs*a**((p-5)/2)
for z,d in [(Cd,(p+1)/2),(Cs,5)]:
    assert s.simplify(z*a**d).diff(a)==0
assert s.simplify(Go.subs(p,3)/a)==1/y
# Finite Gaussian mode determinant with field/metric normalization.
G=s.Matrix([[5,1],[1,2]])
J=s.Matrix([[3,1],[1,4]])
K=s.kronecker_product(J,G)/a
# determinant for two modes, two target coordinates
assert s.simplify(K.det() - J.det()**2*G.det()**2/a**4)==0
# Berezinian diagonal field/antifield scaling
u,v,w=s.symbols('u v w',positive=True)
field=u*v/w
full=(u*v/w)/(1/u/v*w)
assert s.simplify(full-field**2)==0
# Fixed physical displacement derivative of the complete two scalar strip pieces.
h,L=s.symbols('h L', positive=True)
fixed=lambda z:s.simplify(-h*s.diff(z,h))
f=(1-s.exp(-L*h))/h; g=s.exp(-L*h)/h
assert s.simplify(fixed(f)-(f-L*s.exp(-L*h)))==0
assert s.simplify(fixed(g)-(g+L*s.exp(-L*h)))==0
assert fixed(s.simplify(f+g))==1/h
assert s.simplify(fixed(h**(-s.Rational(1,2)))-h**(-s.Rational(1,2))/2)==0
# Exact dimension-six density flux in a nontrivial radial example.
r=s.symbols('r',positive=True)
rho=a**-3*s.exp(-r*r/a)*(1+r*r/a)**2
assert s.simplify(a*s.diff(rho,a)+(6*rho+r*s.diff(rho,r))/2)==0
# Source Hessian and hostile mixed term.
x,ss,tt,c,mu=s.symbols('x ss tt c mu',real=True)
Q=s.exp(2*s.pi*s.I*x-2*s.pi*y)
F=Q*(1+c/s.sqrt(y))
D=lambda z:y*s.diff(z,y)
Gop=lambda z:D(z)-2*z
assert s.simplify(Gop(Gop(F))+3*Gop(F)+2*F-(D(D(F))-D(F)))==0
B=s.exp(2*(tt-ss))*F.subs(y,y*s.exp(ss))+mu*ss*tt*Q*s.sqrt(y)
z={ss:0,tt:0}
assert s.simplify(s.diff(B,ss).subs(z)-Gop(F))==0
assert s.simplify(s.diff(B,tt).subs(z)-2*F)==0
assert s.simplify(s.diff(B,ss,2).subs(z)-Gop(Gop(F)))==0
assert s.simplify(s.diff(B,tt,2).subs(z)-4*F)==0
DI=lambda f:s.diff(f,ss)+s.diff(f,tt)
assert s.simplify(DI(B).subs(z)-D(F))==0
assert s.simplify((DI(DI(B))-DI(B)).subs(z)-y*y*s.diff(F,y,2)-2*mu*Q*s.sqrt(y))==0
print('Independent normalisation, scale, source and hostile cross-mark checks passed.')
