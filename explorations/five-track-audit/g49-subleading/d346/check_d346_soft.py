"""D346: algebraic checks of covariant derivative, matched Schwinger cuts,
retained ND4 mass variation and contact deficit. No physical string vertex solved."""
import sympy as s
from itertools import product
g, kappa, p, w, h, L, S, a, b, n = s.symbols('g kappa p w h L S a b n', positive=True)
I=s.I
# Strip exp(2*pi*i*tau); delta_tau g = i g^2/2, fixed bar_tau.
f=g**p*(1+kappa*s.sqrt(g))
D=I*g*g/2*s.diff(f,g)+I*w*g*f
R=s.simplify(D/(2*s.pi*I*f))
assert s.simplify(R-g*(2*p+4*w)/(8*s.pi)-kappa*g**s.Rational(3,2)/(8*s.pi*(1+kappa*s.sqrt(g))))==0
print("normalized derivative minus pure charge:", R)
# a finite analytic cut and its complement, include both endpoint terms
P1=(1-s.exp(-L*h))/h
P2=s.exp(-L*h)/h
v_h=a*g*h
v_L=b*g*L
V=lambda f: s.simplify(v_h*s.diff(f,h)+v_L*s.diff(f,L))
assert s.simplify(V(P1)+V(P2)+a*g/h)==0
assert s.simplify(V(P2)+g*s.exp(-L*h)/h*(a+(a+b)*L*h))==0
# split plus auxiliary Schur contact: H light/heavy matrix flat at h=0,
# but bare A derivative != 0. More general arbitrary x-deformation.
x,z=s.symbols('x z')
H=s.Matrix([[h+x*x*z,x*z],[x*z,z]])
Schur=s.simplify(H[0,0]-H[0,1]/H[1,1]*H[1,0])
assert Schur==h and s.diff(H[0,0],x)==2*x*z
# A nonzero nominal sqrt(g) from independent constant mass shift.
t=s.symbols('t',positive=True)
P=1/h
assert s.simplify((g*s.diff(P,h)/P).subs({h:t,g:t*t}))==-t
assert s.simplify((g*h*s.diff(P,h)/P).subs({h:t,g:t*t}))==-t*t
# radial leading moments: D3 saturation used in D315
r=s.symbols('r',positive=True)
for j in range(3):
    Z=s.integrate(r**(2*j+2)*s.exp(-r*r),(r,0,s.oo))
    Zr=s.integrate(r**(2*j+3)*s.exp(-r*r),(r,0,s.oo))
    assert s.simplify(Zr/Z-s.gamma(j+2)/s.gamma(s.Rational(3,2)+j))==0
# hard-soft contact mismatch delta, not constrained by charge-only.
B,C=s.symbols('B C')
e=lambda j:8*B-(6+j)*C
assert s.simplify((3*e(2)-4*e(1)+e(0))/3+2*C/3)==0
# differentiability warning: amplitude remainder o(sqrt(g)) may have derivative of sqrt(g)
f_bad=1+g*s.sin(1/g**s.Rational(3,2))
term=s.expand(g*g*s.diff(f_bad,g))
assert term.has(s.sqrt(g)*s.cos(g**(-s.Rational(3,2))))
print("uncontrolled derivative control:",term)
print("all tests passed")
