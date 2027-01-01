"""Exact ground mass-slope diagnostic in the separated geometric cylinder chart."""
import sympy as s
h,J,k=s.symbols('h J k', nonzero=True)
n=s.symbols('n', integer=True, positive=True)
def lap(f): return 4*h*s.diff(f,h,2)+12*s.diff(f,h)
def two(f): return s.factor(lap(lap(f)))
def P(p): return 16*p*(p+2)*(p-1)*(p+1)
Z=h**2/(h**2-J**2)
m=s.Symbol('m')
# Only NS masses move: the R numerator remains h^2.
dZ_ns=s.factor(k*h**2*s.diff(h**2/(m**2-J**2),m).subs(m,h))
dZ_both=s.factor(k*h**2*s.diff(Z,h))
assert s.simplify(dZ_ns-dZ_both+2*k*h*Z)==0
assert s.simplify(two(Z)-384*J**4*(J**4+10*J**2*h**2+5*h**4)/(h**2-J**2)**5)==0
# The nth J^{2n} term; extract slopes in h at fixed J before substituting J/h.
T=s.factor(P(1-2*n)/P(-2*n))
assert s.simplify(T-(2*n-3)/(2*n+1))==0
Sns=s.factor(-2*(n+1)*T)
Sboth=s.factor(-2*n*T)
Sdiff=s.factor(Sns-Sboth)
for a in [0,1]:
    assert P(-2*a)==0 and P(1-2*a)==0
for nn in range(2,7):
    lead=two(h**(-2*nn))
    ns=two(-2*k*(nn+1)*h**(1-2*nn))
    both=two(-2*k*nn*h**(1-2*nn))
    assert s.simplify(ns/lead/(k*h)-Sns.subs(n,nn))==0
    assert s.simplify(both/lead/(k*h)-Sboth.subs(n,nn))==0
    print(nn, Sns.subs(n,nn), Sboth.subs(n,nn), Sdiff.subs(n,nn))
def curvature(a): return s.simplify(3*sum(w*a.subs(n,nn) for w,nn in zip((5,-7,3),(2,3,4))))
print('D315 geometric separated combination per k:',curvature(Sns),curvature(Sboth),curvature(Sdiff))
assert curvature(Sns)==4
assert curvature(Sboth)==2
assert curvature(Sdiff)==2
# Finite fixed J/h avoids the ground pole. Dropping the full ground contribution
# in only one representation leaves the whole order-h series, not just Taylor n=0.
z=s.Symbol('z')
assert s.simplify(dZ_ns.subs(J,z*h)/h+2*k/(1-z**2)**2)==0
assert s.simplify(dZ_both.subs(J,z*h)/h+2*k*z**2/(1-z**2)**2)==0
# Independent split-pole subtraction integral, using the actual cubic residue
# -1/4 per split state in D390 RHO-PARTNERS (finite-flux derivation: D402 lane).
L=s.Symbol('L', positive=True)
wrong=-s.Rational(1,4)*(s.exp(-h*(1+z)*L)/(h*(1+z))
                         +s.exp(-h*(1-z)*L)/(h*(1-z))-2*s.exp(-h*L)/h)
assert s.simplify(s.limit(h*wrong,h,0)+z**2/(2*(1-z**2)))==0
assert s.simplify(s.limit(wrong+z**2/(2*h*(1-z**2)),h,0))==0
print('wrong zero-flux subtraction, h times finite-part error:',-z**2/(2*(1-z**2)))
# Cross-check the transport lane's independent extension: separate NS, R, source
# and vacuum factors. (p is flux/source slope, not a picture weight.)
b,f,p,eta=s.symbols('b f p eta')
general=T*(eta+2*(f-b)+2*n*(p-b))
assert s.simplify(curvature(general)-(4*b-2*f-2*p-eta))==0
assert s.simplify(curvature(general).subs({f:b,p:b,eta:0}))==0
print('General geometric response:',s.factor(curvature(general)))
