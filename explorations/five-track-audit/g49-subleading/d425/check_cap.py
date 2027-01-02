"""Local ordinary-primary PCO calculation. Python 3, SymPy and mpmath."""
from math import prod

import mpmath as mp
import sympy as s


a, b, p, c, z = s.symbols('a b p c z', positive=True)


def D(x):
    return 1/(x+b)


def f(x):
    return (x+a)*D(x)


v1 = (D(-a)-D(-p))*f(1)
v2 = (D(1)-D(-c))*f(-p)
assert s.cancel(v1+v2-f(-c)/f(1)*v1) == 0
assert s.cancel(v1+v2-f(-p)*f(-c)/(b-a)) == 0

# Direct horizontal Wick sum, with four separate nodes.
for j in range(2, 8):
    A = s.Rational(1, j+1)
    U = [A*s.Rational(7, 3), A*s.Rational(8, 3), s.Integer(3), s.Integer(5)]
    Z = [-A/4, -A/2, 1+s.Rational(1, j), 1-s.Rational(1, j+1)]
    B = sum(prod((u+z)/(u-A) for u in pair) for pair in [U[:2], U[2:]])/2
    F = -z*(1-z)*B/(A*(1+A))
    assert F.subs(z, -A) == 1
    K = sum(F.subs(z, x)*D(x)**2*prod((m+A)/(m-x) for m in Z if m != x)
            for x in Z)
    error = F.subs(z, -b)*prod((m+A)*D(m) for m in Z)/(b-A)
    assert s.cancel(s.together(K-1/(b-A)**2-s.diff(error, b))) == 0

d, t, u = s.symbols('delta t u', positive=True)
# Scaled negative-spin pair. The complementary pair remains bounded.
B = (a*t-b)*(a*u-b)/(2*a**2*(t-1)*(u-1))
weight = d*a/(s.pi**2*s.sqrt(t*u)*(1+a*t)*(1+a*u))
mul = 2*b/a*B*f(1)*weight
target = 3/(4*s.pi**2*(1+b)**2*s.sqrt(t*u)*(t-1)*(u-1))
for v, sign in [(v1, 1), (v2, -1)]:
    val = (mul*v).subs({p: a/4, c: a/2}).subs(a, d*b)
    assert s.simplify(s.cancel(val/target).subs(d, 0)) == sign
mp.mp.dps = 45
patch = mp.quad(lambda x: 1/mp.sqrt(x)/(x-1), [2, 3])**2/(8*mp.pi**2)
assert abs(patch-mp.mpf('0.002516920530879234')) < mp.mpf('1e-18')
print("Two walls", mp.nstr(patch, 20), mp.nstr(-patch, 20), "and horizontal identity passed")
