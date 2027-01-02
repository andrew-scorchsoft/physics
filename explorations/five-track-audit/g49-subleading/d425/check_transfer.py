"""Exact D425 state sum, symmetric polynomials, charge-two null probes."""
from itertools import permutations
from collections import defaultdict
from fractions import Fraction as Q

import sympy as sp


def wedge(terms, rows):
    """Multiply by odd linear forms. Each row is a mapping of index to coefficient."""
    for row in rows:
        out = defaultdict(int)
        for mask, x in terms.items():
            for i, y in row.items():
                if not mask & (1 << i):
                    out[mask | (1 << i)] += (-1)**((mask >> i).bit_count()) * x*y
        terms = {m: x for m, x in out.items() if x}
    return terms


# θ1, θ2, θ3, v, ξ, internal θ4. λ1,λ2 are the unit vectors, λ3,4=(1,±1).
# tilde3=(1,2), tilde4=(3,5), tilde2=(2,3+h). det K=-3h.
def test_sew(nu):
    def rows(h, internal=False):
        assert (-4)*(3+h)+7*2 == 2-4*h  # [12]
        assert 2*2-(3+h) == 1-h          # [23]
        assert -7+4*2 == 1               # [31]
        s = -3*h
        assert s == 3*(-5-h)+15
        w = [{17: nu}, {16: -nu}, {19: Q(s, nu)}, {18: -Q(s, nu)}]
        q = []
        m = []
        for i in range(4):
            j = (20 if internal else 12)+i
            q += [{i: 1, 8+i: 1, j: 1},
                  {4+i: 1, 8+i: 1, j: -1, **({} if internal else w[i])}]
            m.append({i: 1-h, 4+i: 1, 8+i: 2-4*h})
        return q, m, w

    q, m, w = rows(0)
    _, m1, w1 = rows(1)
    # Direct extraction of the first derivative of the UNREDUCED numerator.
    # The s^0 part from M3 M4 vanishes even before the division.
    d = wedge({0: 1}, q)
    assert not wedge(d, m[2:])
    values = defaultdict(int)
    for mask, x in wedge(d, m[:2]).items():
        values[mask] += x / Q(nu)
    for i, j in [(2, 3), (3, 2)]:
        mprime = {k: m1[i][k]-v for k, v in m[i].items()}
        wprime = {k: w1[i][k]-v for k, v in w[i].items()}
        dq = list(q)
        dq[2*i+1] = wprime
        # mprime placed back in its original order
        mm = [mprime, m[j]] if i == 2 else [m[j], mprime]
        for terms in [wedge(d, mm), wedge(wedge({0: 1}, dq), m[2:])]:
            for mask, x in terms.items():
                values[mask] += Q(-nu, 3)*x
    direct = {m: x for m, x in values.items() if x}

    # [34]^2/<12>^2 = 1. Sum internal states by extracting four independent θ4.
    qopen = rows(0, True)[0]
    b11 = w[:2]+[{12+i: 1, 20+i: -1} for i in range(4)]
    full = wedge({0: Q(1, nu)}, b11+qopen)
    sewn = {m % 2**20: x for m, x in full.items() if (m >> 20) == 15}
    assert direct and direct == sewn
    return len(direct)


for nu in [1, 2, -3]:
    print("All exterior coefficients agree, normal scale", nu, "nonzero", test_sew(nu))


# Polynomial support for the extra degree-8 sector has one Bose-odd bracket
# triangle and no invariants of positive degree left. CPT supplies degree 12.
assert {tuple((3-b-c, b, c)) for b in range(3) for c in range(3)
        if 3-b-c >= 0 and (3-b-c)+b == (3-b-c)+c == b+c == 2} == {(1, 1, 1)}
assert sum((-1)**sum(i > j for a, i in enumerate(p) for j in p[a+1:])
           for p in permutations([0, 1, 2])) == 0
x, y, z, a, b, c = sp.symbols('x y z a b c')
# X=0, Y=y, Z=z. Relative residue after no-double-pole constraints.
res = y*(b*y+c*z)+(z-y)*(a*y+c*z)
assert sp.expand(res-((b-a)*y*y+a*y*z+c*z*z)) == 0
assert sp.solve(sp.Poly(res-y*y, y, z).coeffs(), [a,b,c]) == {a: 0, b: 1, c: 0}

# Unit charge scale. s=4, dt+du=4 for the timelike derivative.
# Four auxiliary null directions and gauge parameters.
def dot(x, y):
    return -x[0]*y[0]+sum(i*j for i, j in zip(x[1:], y[1:]))


p1, p2 = (1, 1, 0, 0), (1, -1, 0, 0)
bulk = (-2, 0, Q(6, 5), Q(8, 5))
assert dot(bulk, bulk) == dot(p1, p1) == dot(p2, p2) == 0
rays = [(1, 0, 0, 1), (1, 0, 0, -1), (1, 0, 1, 0), (1, 0, -1, 0)]
gauges = [(0, 0, 1, 0)]*2 + rays[2:]
t = (1, 0, 0, 0)
s = -2*dot(p1, p2)
slope = -2*(dot(p1, t)+dot(p2, t))
assert s == slope == 4
for v, g in zip(rays, gauges):
    assert dot(v, v) == dot(v, g) == 0
    assert all(dot(v, k) != 0 for k in [bulk, p1, p2])
weights = [Q(1, 2), Q(1, 2), -Q(1, 4), Q(1, 4)]
for i in range(4):
    for j in range(i+1):
        assert sum(w*(v[i]*g[j]+g[i]*v[j])
                   for w, v, g in zip(weights, rays, gauges)) == 0
for r in [1, Q(3, 2), 2]:
    jet = -2*(r-Q(3, 2))*s*slope
    obstruction = jet*sum(w*(g[2]*bulk[2]+g[3]*bulk[3])
                          for w, g in zip(weights, gauges))
    assert obstruction == Q(96, 5)*(Q(3, 2)-r)
    print("Photon multiplier", r, "four-ray Ward residual", obstruction)

# The false nonlocal solution has the right soft jets and residue.
eps = sp.symbols("eps")
sigma = x*x+y*y+z*z
S = x+y+z
fake = (sigma-S**2)**2/sigma
soft = fake.subs({y: eps*y, z: eps*z})
assert soft.subs(eps, 0) == soft.diff(eps).subs(eps, 0) == 0
assert (fake-sigma).subs(z, -x-y) == 0
assert sigma.subs({x: 1, y: 1, z: sp.I*sp.sqrt(2)}) == 0
assert (S**4).subs({x: 1, y: 1, z: sp.I*sp.sqrt(2)}) != 0
