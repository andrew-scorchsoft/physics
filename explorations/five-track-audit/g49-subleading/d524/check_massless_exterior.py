"""D524 algebraic DBI/WZ source and massless heat-kernel/shell tests.
No massive string sum, nonlinear physical source matching or global contour.
"""
import sympy as s
from math import factorial
from fractions import Fraction as F
x,y,z=s.symbols('x y z',real=True)
ss=x*x+y*y+z*z
f=s.Matrix([[0,x,y,z],[-x,0,-z,y],[-y,z,0,-x],[-z,-y,x,0]])
I=s.eye(4)
assert (f*f+ss*I).applyfunc(s.expand)==s.zeros(4)
M=I+f
assert s.factor(M.det())==(ss+1)**2
# Positive real Euclidean sqrt-det branch. This is analytic near f=0.
WeightedInverse=I-f
assert (WeightedInverse*M-(1+ss)*I).applyfunc(s.expand)==s.zeros(4)
assert ((I-f)*WeightedInverse-((1-ss)*I-2*f)).applyfunc(s.expand)==s.zeros(4)
assert (WeightedInverse+WeightedInverse.T)/2==I
assert (WeightedInverse-WeightedInverse.T)/2==-f
# Einstein p=3 DBI prefactor independent of dilaton, f rescales by e^(-phi/2).
phi=s.symbols('phi',real=True)
assert s.diff(1+s.exp(-phi)*ss,phi).subs(phi,0)==-ss
# WZ C0 coefficient (1/2) f∧f in oriented basis. RR C2 linear, C4 constant.
pf=f[0,1]*f[2,3]-f[0,2]*f[1,3]+f[0,3]*f[1,2]
assert s.expand(pf)==-ss
currents=[s.Integer(1),-ss,pf]+list(WeightedInverse)+list(f)
for J in currents:
    P=s.Poly(J,x,y,z)
    assert P.total_degree()<=2
    for i in range(5):
      for j in range(5-i):
        k=4-i-j
        assert s.diff(J,x,i,y,j,z,k)==0
# Dinst even bosonic ladder: physical potentials d=l/2, field strengths
# of B2, C4 and scalar gradient add one derivative. GG eq30.
for l,knormal in [(2,3),(4,5),(6,3),(8,1)]:
    d=l//2
    # normal Euler homotopy denominator for any allowed number of normal indices
    assert all(-4-d-1+k<0 for k in range(knormal+1))
r=s.symbols('r',positive=True); t=s.symbols('t',positive=True)
G6=s.integrate(t**-3*s.exp(-r*r/(4*t)),(t,0,s.oo))/(4*s.pi)**3
assert s.simplify(G6-1/(4*s.pi**3*r**4))==0
G10const=3/(2*s.pi**5)
# Integrate ten-dimensional point Green over four tangential coordinates.
a=s.symbols('a',positive=True)
integrated=G10const*2*s.pi**2*s.integrate(a**3/(r*r+a*a)**4,(a,0,s.oo))
assert s.simplify(integrated-G6)==0
for d in range(5):
    assert s.simplify(s.diff(G6,r,d)-(-1)**d*s.rf(4,d)/(4*s.pi**3*r**(4+d)))==0
    # Heat-kernel derivative Gaussian bound leaves integral t^-3-d/2 e^-r²/8t.
    bound=s.integrate(t**(-3-F(d,2))*s.exp(-r*r/(8*t)),(t,0,s.oo))
    assert s.simplify(bound-s.gamma(2+F(d,2))*(8/r**2)**(2+F(d,2)))==0
# Actual exterior leading Gaussian prefactor from D514: raw pref eps^22,
# W4 change eps^8 r^-4, M8 Berezin eps^-16 r^4, lambda8 r^-12, polar r^5.
assert 22+8-16==14 and -4+4-12+5==-7
for l in range(0,9,2):
    # P0 cylinder closed pole coefficient r^(-4-l/2), lambda scaling r^(3l/2).
    exponent=-7-4-l//2+3*l//2
    assert exponent==l-11<=-3
    for n in range(3):
        # n source derivatives on cylinder, other 4-n on actual leading
        # F_raw W^2/g marks. All cost epsilon^2; mixed marks cost r^-2 each.
        assert 14+2*n+2*(4-n)==22
        assert exponent-2*(4-n)<=-7
        assert s.integrate(r**(exponent-2*(4-n)),(r,1,s.oo)).is_finite
print('PASS ASD DBI/WZ currents ≤quadratic, all ASD fourth partials zero; GG derivative ladder homogeneity, G10→G6, heat derivatives, exterior source shell powers')
