"""Exact algebra behind D351 BLIND and COMPARE. Run with Python + SymPy.

Checks the ghost and spin multiplicities, polynomial primitive, endpoint and
frame changes. This does not build an admissible global SFT vertex.
"""
from collections import Counter
from itertools import product

import sympy as s


def zero(expr):
    value = s.factor(expr)
    assert value == 0, value


u, v, x, t, z, p, y, q = s.symbols("u v x t z p y q")
T = 1 / ((x - t) * (x - z) * (t - z))
F = (u - x) / (v - x) * ((u - z) / (v - z) + (u - t) / (v - t))


def D(r):
    return (r - v) * (r - x) * (v - x)


def f(r):
    return (q - u) * (q - v) * (q - x) * (q - r)


def J(g, first, second):
    d = second - first
    expr = -2*g/d**2 - g.diff(q)/d - g.diff(q, 2)/6
    return expr.subs(q, first)


def K(g, first, second):
    return s.factor((J(g, first, second) - J(g, u, x))/g.diff(q).subs(q, u))


def r_spin(a, b):
    return (b - z)/(a - z) + (b - t)/(a - t) + 2*(b - x)/(a - x)


def spin_test():
    weights = [m for m in product((1, -1), repeat=3) if s.prod(m) == -1]
    check = Counter()
    for m in weights:
        # Twice the spin weights, denominator four incl. superghost terms.
        numerators = (sum(m)-1, m[0]-m[1]-m[2]-1, -2*m[0]-2)
        assert all(n % 4 == 0 for n in numerators)
        check[tuple(n//4 for n in numerators)] += 1
    assert check == {(-1, 0, 0): 1, (0, -1, 0): 1, (0, 0, -1): 2}
    print("R charge exponents", dict(check))


def ghost_test():
    def row(r):
        return s.Matrix([[1, r, r*r, 1/(p-r)]])

    # Both c' rows in the *same* final slot. Taking c' from the first end
    # costs one swap, which compensates the MSV parity difference.
    base = row(u).col_join(row(v)).col_join(row(x))
    fourth = row(u).diff(u) + row(v).diff(v)
    zero(base.col_join(fourth).det() + D(u)*(u-v)**2/((p-u)**2*(p-v)**2))
    # The Vandermonde with these columns has the opposite sign to <ccc>.
    zero(-s.det(s.Matrix.vstack(row(u)[:, :3], row(u).diff(u)[:, :3],
                               row(v)[:, :3])) + (u-v)**2)
    zero(-s.det(s.Matrix.vstack(row(u)[:, :3], row(v)[:, :3],
                               row(v).diff(v)[:, :3])) + (u-v)**2)
    zero(D(u).diff(u)/D(u) + (v-x)**2/D(u) - 2/(u-v))
    print("NS Killing rows and b(p) residues OK")


def polynomial_test():
    g = sum(c*q**j for j, c in enumerate(s.symbols("a0:5")))
    zero(J(g, p, y) - J(g, y, p))
    zero(J(g, p, y).diff(y) - 4*g.subs(q, p)/(y-p)**3
         - g.diff(q).subs(q, p)/(y-p)**2)
    for r in (z, t):
        zero(K(f(r), u, y).diff(y) - 1/(y-u)**2)
    scale = ((T*F*D(z)).diff(z)+(T*F*D(t)).diff(t))/T
    zero(scale - 2*(u-x)**2)
    zero(scale*(1/(x-u)-1/(v-u))/4 - D(u)/(2*(u-v)**2))
    print("arbitrary quartic primitive and two mixed X0 endpoint OK")


def d350_test():
    # On the section p=x, y=t, with x fixed in this chart. Pull back the
    # primitive BEFORE differentiating, since the Ramond PCO co-moves.
    a = s.factor(T*F/4 * D(z)*K(f(t), x, t))
    b = s.factor(T*F/4 * D(t)*K(f(z), x, t))
    theta = s.factor(a.diff(z) + b.diff(t))
    scaled = s.factor(s.limit(theta.subs(u, 0), v, s.oo))
    wick = (z+t)/(z*(z-t)*(x-t)**2)
    zero(scaled + x*wick/4)

    # Change from moving x to frame x*=k, treating z as the coordinate on
    # a chiral arc. dl is an independent row. Test the full pullback.
    k, lx, lt, lphi = s.symbols("k lx lt lphi")
    for sign in (1, -1):
        dz = sign*s.I*z
        jac = s.Matrix([[lx, lt, lphi],
                        [-k*t/x**2, k/x, 0], [-k*z/x**2, 0, k*dz/x]])
        pulled = scaled.subs({x:k, t:k*t/x, z:k*z/x}, simultaneous=True)
        zero(pulled*jac.det() + wick*dz*(x*lx+t*lt-sign*s.I*lphi)/4)
    print("D350 component recovered with scale derivative only, both arcs OK")


def ramond_test():
    # Ratio to TD. Keep both signs independently in the pre-contraction
    # specification (bt, xi crossing, xi-eta, c regrouping, MSV, OPE).
    for bt, cross, pair, regroup, msv, ope in (
            (-1, 1, -1, 1, 1, s.I), (-1, 1, -1, 1, -1, -s.I)):
        zero(bt*cross*pair*regroup*msv*ope*(-s.Rational(1, 4))/(-s.I)
             - s.Rational(1, 4))
    a, b, w = s.symbols("a b w", nonzero=True)
    fuv, fvu = r_spin(u, v), r_spin(v, u)
    primitive = -(fuv/(y-v) + fvu/(y-u))/(4*(u-v))
    zero(primitive.diff(y) - (fuv/(y-v)**2 + fvu/(y-u)**2)/(4*(u-v)))
    # Circle about v, parameterised by v+a w+b w^2. Test the sign of
    # the xi0 contact independently by residues.
    end = v + a*w + b*w**2
    zero(s.residue(1/(w*(end-v)), w, 0) + b/a**2)
    zero(s.residue(1/(w*(end-u)), w, 0) - 1/(v-u))
    # Numerical rational example for the sign of the finite vertical step.
    sample = {u:0, v:1, x:-1, t:-2, z:s.I}
    step = (fuv*(1/(x-v)+b/a**2)+fvu*(1/(x-u)-1/(v-u)))/(4*(u-v))
    value = s.simplify(step.subs(sample).subs(b, 0))
    direct = s.residue(primitive.subs(sample).subs(y, 1+w)/w, w, 0)
    direct -= primitive.subs(sample).subs(y, -1)
    zero(direct - value)
    assert value != 0
    print("R affine step x to v, sample ratio to TD =", value)


if __name__ == "__main__":
    spin_test()
    ghost_test()
    polynomial_test()
    d350_test()
    ramond_test()
