"""Referee 2, Theorem E, exact check that never forms A or B.

Build the 9x9 generator from matrix units, take its characteristic polynomial exactly, and
expand it near -i and near 0. Only Newton-polygon arithmetic is used, no perturbation theory.
"""
import sympy as sp

t, lam, mu, nu, Q = sp.symbols("t lam mu nu Q")     # t = s^2, Q = q^2
q = sp.Symbol("q")
L = sp.Matrix([[1, q, 1], [q, sp.Rational(-4, 3), 0], [1, 0, 0]])
H = sp.diag(0, 0, 1)
L2 = L * L


def gen(X):
    return -sp.I * (H * X - X * H) + t * (L * X * L - (L2 * X + X * L2) / 2)


cols = []
for a in range(3):
    for b in range(3):
        X = sp.zeros(3, 3)
        X[a, b] = 1
        cols.append(list(gen(X)))
G = sp.Matrix(cols).T.applyfunc(sp.expand)
from sympy.polys.matrices import DomainMatrix
dG = DomainMatrix.from_Matrix(G)
cp = [dG.domain.to_sympy(c) for c in dG.charpoly()]
p = sp.expand(sum(c * lam ** (9 - k) for k, c in enumerate(cp)))
assert all(m[0] % 2 == 0 for m in sp.Poly(p, q).monoms()), "odd power of q"
p = sp.expand(p.subs(q, sp.sqrt(Q)))
print("only q^2 enters the characteristic polynomial: True")
assert sp.expand(p.subs(lam, 0)) == 0
print("0 is an exact eigenvalue: True")


def low(expr, n):
    """coefficient of t^n"""
    return sp.Poly(sp.expand(expr), t).coeff_monomial(t ** n)


# --- the two ticks: lam = -i + t*mu + i*t^2*nu
e = sp.expand(p.subs(lam, -sp.I + t * mu + sp.I * t ** 2 * nu))
assert low(e, 0) == 0 and low(e, 1) == 0
f2 = sp.factor(low(e, 2))          # fixes mu
f3 = sp.expand(low(e, 3))          # linear in nu, fixes nu
print("order t^2:", f2)
Q0 = sp.Rational(17, 45)
quad = sp.Poly(sp.expand(f2.subs(Q, Q0)), mu)
mus = sp.solve(quad.as_expr(), mu)
nus = []
for m in mus:
    v = sp.radsimp(sp.simplify(sp.solve(f3.subs({Q: Q0, mu: m}), nu)[0]))
    nus.append(sp.simplify(v))
    print("rate", sp.simplify(-m), "=", sp.N(-m, 8), " slowdown coefficient", nus[-1], " ratio", sp.N(-m / sp.sqrt(2 * nus[-1]), 6))
assert all(n == sp.Rational(27, 10) for n in nus)
# the tie as a function of Q: difference of the two nu's
gen_mu = sp.solve(f2, mu)
d = [sp.solve(f3.subs(mu, m), nu)[0] for m in gen_mu]
gap = sp.simplify(sp.simplify(d[0] - d[1]) * (gen_mu[0] - gen_mu[1]))
print("tie function (nu1-nu2)(mu1-mu2) =", sp.factor(gap), " claimed F =", sp.Rational(-85, 324) + sp.Rational(25, 36) * Q)

# --- the five zero-frequency modes: lam = t*mu
z = sp.expand(p.subs(lam, t * mu))
assert all(low(z, k) == 0 for k in range(5))
f5 = sp.factor(low(z, 5).subs(Q, Q0))
print("\nzero-frequency modes, order t^5:", f5)
P5 = sp.Poly(f5, mu)
P5 = P5.quo(sp.Poly(P5.LC(), mu))
print("discriminant:", sp.discriminant(P5), " real roots:", P5.count_roots(), " of degree", P5.degree())
print("roots:", [sp.N(r, 8) for r in P5.nroots(n=20)])
