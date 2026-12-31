"""D349. Independent checks of Agmon D.21, finite PCO collars and scalar walls."""
from itertools import product
import sympy as S

x, y, v, A, b = S.symbols("x y v A b")
G = 1/x - 1 + 1/(1-x)
Phi = (y*v*(2-y-v) + x*(2*y*v-y-v))/(y-v)**2
pure = -G*Phi - 1/(1-x)
f0 = -y*v*(y+v-2)/(y-v)**2
f1 = (y-1)*(v-1)*(y+v)/(y-v)**2
fi = (y*(2*v-1)-v)/(y-v)**2
assert S.cancel(pure.diff(x) - f0/x**2 - f1/(1-x)**2 - fi) == 0

# Work modulo b^2-b+1 before taking a limit.
def reduce_root(expr):
    n, d = S.together(expr).as_numer_denom()
    def rem(p):
        return S.rem(p, b*b-b+1, b)
    return S.cancel(rem(n)/rem(d))

def end(expr):
    return S.cancel(expr).subs(A, 1)

extra = (y-x)*(y-1)*(v-x)*(v-1)/(x*(1-x)*(y-v)**2)
twice_u = (2*x+(1+x)*Phi)/(1-x)
for left,right in product((b,1-b),repeat=2):
    sign = 1 if left == right else -1
    U = (A*right-1)/(right-A)
    m = {x:1-A*A, y:1-A/left, v:1-A/U}
    d = {x:A*A, y:A*left, v:A*U}
    delta = 1-A*A
    def collar(expr, sub):
        return reduce_root(expr.subs(sub))
    det = 1 + left*right - A*(left+right)
    assert reduce_root(det - (left*(1-2*A) if sign==1 else 2-A)) == 0
    pm, pd = [end(collar(pure, loc)) for loc in (m,d)]
    assert reduce_root(pd-pm-3*sign) == 0
    assert reduce_root(end(collar(twice_u,d)) + 3*sign) == 0
    # Test for a pole by reducing first and checking the denominator.
    for expr, loc in [(extra, m),(extra/delta, d),(twice_u/delta,m)]:
        val = collar(expr,loc)
        assert S.rem(val.as_numer_denom()[1].subs(A,1),b*b-b+1,b) != 0
    print("Cubic roots", left, right, "pure endpoints",pm,pd,
          "mixed disk D3 endpoint", -3*sign/S.Integer(2))

# Scalar differences from BLIND.md and BLIND-REVIEW.md. Rational
# trigonometry with z=tan(theta/2). Use logarithmic differentiation
# to keep the identities valid for arbitrary complex t and u.
z, t, u, h = S.symbols("z t u h")
i = S.I
c2, s2, sc = 1/(1+z*z), z*z/(1+z*z), z/(1+z*z)
co, si = c2-s2, 2*sc
T = 5-3*co
def derivative(r):
    return (1+z*z)*r.diff(z)/2 + (i*u+t/(2*z))*r
rr = (1+i*u*z/t)/4
screen = (4*h+u*u/t)/(8*t)
ns = (1+3*s2-3*co/t)/16 + screen + u*T*co/(16*i*t*si)
both = -T*(1-t*c2)/(16*t*si**2) + screen
assert S.cancel(both-ns-derivative(T*co/(16*t*si))) == 0
assert S.cancel(ns-rr-h/(2*t)+derivative(3*sc/(8*t)+i*u/(8*t*t))) == 0
print("Displaced scalar differences verified algebraically.")
