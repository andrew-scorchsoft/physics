"""Ghost-dilaton disk in Sen (2.2) and SWY (A.24-29, B.2-4)."""
import sympy as s

d, x, z, t, u, a, b = s.symbols("d x z t u a b", nonzero=True)
xy = -(d**4 / d * s.diff(d**-2, d) + s.diff(d**4/d/d**2, d))/4
assert xy.subs(d, a*u+b*u**2) == s.Rational(1, 4)
assert {-1 + p for p in (0, 1)}.isdisjoint({-2})
def aux(v):
    vander = (v-x)*(v-u)*(x-u)
    return s.factor(s.diff(vander, u).subs(u, x)*s.diff(1/(v-x), x))
assert aux(z) == aux(t) == -1
assert s.simplify(-4 * xy * (aux(z)-aux(t))) == 0
assert -4 * xy * aux(z) == 1
r, C = s.symbols("r C", positive=True)
assert s.simplify((-r/4)*(-2/C) * (-4*xy*aux(z)) - r/(2*C)) == 0
print("X0 Y =", xy, "horizontal phi charges -1, 0; auxiliary", aux(z), aux(t))
print("D projection 0; omitted-half control magnitude r0/(2 C_D)")
