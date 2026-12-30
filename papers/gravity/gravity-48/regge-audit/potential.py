import sympy as s, itertools as it
from sympy.utilities.iterables import partitions
from math import prod

r, a, c = s.symbols("r a c", nonzero=True)
# normalise beta1+2 beta2+beta3=1
b = (1 - a - c) / 2
beta = (-3 * a - 3 * b - c, a, b, c, -a - 3 * b - 3 * c)
Y = s.symbols("y:4")
assert sum(s.binomial(4, i) * be for i, be in enumerate(beta)) == 0


def coeff(e):
    return prod(s.binomial(s.Rational(1, 2), i) for i in e) * sum(
        beta[sum(S)] * prod((-1 / r if k else r) ** i for k, i in zip(S, e))
        for S in it.product(range(2), repeat=4)
    )


assert s.simplify(coeff([1, 0, 0, 0])) == 0
for n in [2, 3, 4]:
    ps = [tuple(i for i, v in q.items() for _ in range(v)) for q in partitions(n)]
    es = [e + (0,) * (4 - len(e)) for e in ps]
    M = s.Matrix(
        [
            [
                s.Poly(prod(sum(y**k for y in Y) for k in p), *Y).coeff_monomial(e)
                for p in ps
            ]
            for e in es
        ]
    )
    vals = M.inv() * s.Matrix([coeff(e) for e in es])
    if n == 2:
        scale = s.factor(-1 / (4 * vals[ps.index((2,))]))
        print("potential multiplier", scale)
    for p, v in zip(ps, vals):
        u = s.factor(scale * v)
        print(
            p, u, "r=1:", s.factor(u.subs(r, 1)), "symmetric:", s.factor(u.subs(c, a))
        )
