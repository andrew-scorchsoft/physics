"""Independent algebraic check of symmetric 1-closed/2-open NSNS section.
Checks the elementary endpoint algebra, not the physical quantum BV measure.
"""
import sympy as s
y,z,t=s.symbols('y z t',nonzero=True)
D=y*(y-z)*(y-t)
assert s.simplify(s.diff(D,y).subs(y,t)*(1/(t-z)-1/t)-z)==0
assert s.simplify(s.diff(D,y).subs(y,z)*(1/(z-t)-1/z)-t)==0
assert s.simplify(s.diff(D,y).subs(y,t)/(t-z)-t)==0
q,a,alpha,d=s.symbols('q a alpha d',positive=True)
f=(s.I*a*q-2*alpha)/(s.I*a*q+2*alpha)
assert s.simplify(f*s.conjugate(f)-1)==0
angle=2*s.atan(a*q/(2*alpha))
assert s.series(angle,q,0,4).removeO().coeff(q,2)==0
assert s.series(1/angle,q,0,2).removeO().coeff(q,0)==0
A,B=s.symbols('A B')
for th in [d,s.pi-d]:
    vertical=s.cos(th)*(A+B*s.cos(th))/s.sin(th)
    direct=-A*s.cot(th)-B/s.sin(th)
    assert s.series(vertical,d,0,4).removeO().coeff(d,0)==0
    assert s.series(direct,d,0,4).removeO().coeff(d,0)==0
    assert s.trigsimp(vertical.subs(d,-d)+vertical)==0
print('Symmetric vertical primitive, odd B.1 plumbing, angular finite parts pass')
