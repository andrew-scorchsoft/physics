"""Symbolic checks of the spherical constraints and local records. Run with SymPy."""
import sympy as s

r = s.symbols("r", positive=True)
v, m = (s.Function(f)(r) for f in ("v", "m"))
F = 1 + v**2 - 2*m/r
kr, ka = -v.diff(r), -v/r
assert s.simplify(ka.diff(r) - (kr-ka)/r) == 0
ham = 2*(1-F-r*F.diff(r))/r**2 + (kr+2*ka)**2 - kr**2 - 2*ka**2
assert s.simplify(ham - 4*m.diff(r)/r**2) == 0

K = s.Rational(1, 2)
chi = s.Function("chi")(r)
D = r/2 + K*r**3/2 - m
mp = r**2/4 * 2*D/r*chi.diff(r)**2 + s.sin(chi)**2/2 + 3*K*r**2/2
assert s.simplify(D.diff(r).subs(m.diff(r),mp) + r/2 * chi.diff(r)**2 * D - s.cos(chi)**2/2) == 0
U = s.symbols("U")
mp = r**2/4 * F*chi.diff(r)**2 + s.sin(chi)**2/2 + 4*s.pi*r**2*U
fr = F.diff(r).subs({m.diff(r):mp,v.diff(r):0}).subs(v,-10)
assert s.simplify(r*fr-(101-F-s.sin(chi)**2-8*s.pi*r**2*U-r**2/2*F*chi.diff(r)**2).subs(v,-10))==0

x, y = s.symbols("x y")
q = b = s.Rational(1,8)
w = K*q/2
a = q/(1-w*x*y)**2
assert s.simplify(s.diff(s.log(a),x,y)/a - K)==0
for C in (0,1):
    R = (1+w*x*y+q*(C-K)*x/(2*b)-b*y)/(1-w*x*y)
    X, Y = R.diff(x), R.diff(y)
    for t in (x,y):
        assert s.factor(R.diff(t,2)-a.diff(t)/a*R.diff(t)) == 0
    assert s.factor(X.diff(y)-K*R*a)==0
    f = s.factor(-2*X*Y/a)
    assert s.factor(f-C+K*R**2)==0
    assert s.factor(1-f+2*K*R**2 - (1-C+3*K*R**2)) == 0
    mark = {x:0,y:0}
    assert X.subs(mark)==(2*C-1)*s.Rational(1,4)
    assert Y.subs(mark)==-b
    assert R.subs(x,0)==1-b*y
    print("C =",C,"slopes",X.subs(mark),Y.subs(mark),"angular curvature",1-f.subs(mark))
print("Constraint, transition and local metric identities pass.")

