"""Exact conformal weights and source-contact sanity checks."""
import sympy as s
nu,delta,gs,J=s.symbols('nu delta gs J',positive=True)
hb=nu*(1-nu)/2
assert s.simplify(hb+(nu-s.Rational(1,2))**2/2-s.Rational(1,8))==0
for sign in (-1,1):
    q=nu-s.Rational(1,2)+s.Rational(sign,2)
    assert s.simplify(hb+q*q/2-(1+sign*(2*nu-1))/4)==0
    qm=-(nu-s.Rational(1,2)); ql=-s.Rational(sign,2)
    assert s.simplify(q+qm+ql)==0
angle=s.atan(delta)/s.pi
assert s.expand(s.series(angle,delta,0,4).removeO())==delta/s.pi-delta**3/(3*s.pi)
a=gs/(16*s.pi**3)
defect=2*s.pi/gs*(1-s.cos(2*s.pi*J))
assert s.simplify(s.series(defect,J,0,4).removeO()-J**2/(4*a))==0
print('All exact conformal-weight, charge, odd twist and BPS contact checks passed.')
