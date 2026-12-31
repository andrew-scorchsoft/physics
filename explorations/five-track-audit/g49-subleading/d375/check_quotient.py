"""Rotated auxiliary moments, signed fibre, calibrated rows and negative controls."""
import sympy as s
from functools import lru_cache
l,u,c,E,h,z,j,k,n=s.symbols("ell u c E h z j k n", positive=True)
Z=s.exp(-j**2/l)
@lru_cache(None)
def moment(a):
    return s.simplify((-l)**a*s.diff(Z,j,a)/Z).subs(j,c*u)
def avg(poly):
    return s.expand(sum(v*moment(i) for (i,),v in s.Poly(poly,E).terms()))
assert moment(1)==2*c*u
assert s.expand(moment(2)-moment(1)**2)==-2*l
for a in range(9):
    v=E**a
    assert not avg(s.diff(v,E)+(E/2-c*u)*v/l)
    assert s.expand(s.diff(avg(v),u)+c*(avg(v*E)-avg(v)*avg(E))/l)==0
assert s.simplify(k**2/k**4/s.sqrt(k)-k**(-s.Rational(5,2)))==0
for charge in range(1,100):
    assert s.I**(charge**2)*(-s.I)**(charge**2-1)==s.I
def row(poly):
    expr=avg(poly).subs(h,3*l/u)
    out=0
    for (i,t),coef in s.Poly(s.cancel(expr),u,z).terms():
        assert t in (0,1) and i in (1,3)
        out+=coef*(4*s.sqrt(l))**i*(2*n)**t*(1 if i==1 else n+2)
    return s.expand(out)
for poly in [E*u*u/l,E*h*u/l,E*z,E,E**2*u/l,E**3/l,(E**2+2*l)*h/l]:
    y=row(poly)
    assert s.expand(y.subs(n,0)-2*y.subs(n,1)+y.subs(n,2))==0
    print(poly," -> ",y)
assert s.simplify(sum(b*(-6)/(4*(i+1)) for i,b in enumerate(map(s.Integer,[1,-2,1]))))==-s.Rational(1,2)
print("Rotated covariance, marked derivative, radial curvature and phase OK")
