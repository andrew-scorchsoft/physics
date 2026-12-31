"""D381. One bulk scalar and two photons, exact slope checks."""
import sympy as s

r, a, k, C, y, R, ap, h, Z, c0 = s.symbols("r a k C y R ap h Z c0", positive=True)
pi = s.pi
def mom(n):
    return s.simplify((4*a)**s.Rational(n,2)
                      *s.gamma(s.Rational(3+n,2))/s.gamma(s.Rational(3,2)))
assert mom(2) == 6*a and mom(4) == 60*a**2
Y, X = R*mom(1), 3*R*mom(-1)
assert s.simplify(X - s.Rational(3,2)*Y.diff(a)) == 0
Y2, X2 = R*mom(3)/mom(2), 3*R*mom(1)/mom(2)
assert s.simplify(Y2/Y-4/s.Integer(3)) == 0
assert s.simplify(X2/X-2/s.Integer(3)) == 0
H = pi**2*ap*Y/(2*a)
one_leg = pi**2*ap/(2*a)*(Y2+2*a*c0/(3*k))-pi**2*ap/(3*k)*(c0+k*X2)
assert s.simplify(one_leg-H) == 0
for n in range(1,81):
    i1, i2 = [sum(s.Rational(1,d**j) for d in s.divisors(n)) for j in (1,2)]
    b1, b2 = pi*i1, 4*pi*s.sqrt(n)*i2
    T = ap*h/(2*s.sqrt(y))
    Hn = H.subs({a:4*n*pi**3*y,R:n*i2/i1})
    assert s.simplify(2*Hn*h - T*b2/b1) == 0
    assert s.simplify(b1/pi-i1) == 0
    assert s.simplify(b2/(4*pi)-s.divisor_sigma(n,2)/n**s.Rational(3,2)) == 0
    assert s.simplify((4*pi**4*ap**4/y**2*i1)*8*Hn -
                      32*pi**4*ap**5/y**s.Rational(5,2)*b2/(4*pi)) == 0
print("Both scalar-leg moments, traceless cancellation, and mixed conversions at k=1..80.")

