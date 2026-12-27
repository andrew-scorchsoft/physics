"""Exact local checks of (S2) and its five terms. Run python3 -I weak_switch.py.

A finite configuration in 1+1 dimensions embedded in 3+1. Two groups per
side, a central diamond of ordinary vertices, optional exterior steps.
Tests only the algebra under the stated void, separation and cutoff
conditions. It does not test asymptotic geometry or probability estimates.
The three signed sequences U(j)=(2/3) ratio**j are algebraic test inputs.
"""
from fractions import Fraction as F
from itertools import product

# Null coordinates (t+x,t-x) in thousandths. Squared cutoff 10.
P = (0, 0)
U = (-1000, -1000)
def mirror(a):
    return (200160-a[1], 200160-a[0])

Q, V = mirror(P), mirror(U)
w, p = (100000, 10), (100040, 25010)
left = [(w, p), (w[::-1], p[::-1])]
right = [(mirror(b), mirror(a)) for a, b in left]
middle = [(100080+i, 100080+j) for i, j in
          [(-34, -34), (-10, 25), (7, -10), (34, 34)]]
marks = sum(left+right, ())
points = sorted([U, P, *marks, *middle, Q, V])

def before(a, b):
    return a[0] < b[0] and a[1] < b[1]

def square(a, b):
    return (b[0]-a[0])*(b[1]-a[1])

def require(test):
    if not test:
        raise ArithmeticError("Finite switch check failed")

cut = 10_000_000
inside = {(a, b): {x for x in points if before(a, x) and before(x, b)}
          for a in points for b in points if before(a, b)}
edges = {b: [a for a in points if (a, b) in inside and square(a, b) < cut]
         for b in points}
for side in (left, right):
    for a, b in product(*side):
        require(square(a, b) < -cut)
for (w, p), (q, v) in product(left, right):
    for a, b in [(U, P), (P, w), (w, p), (q, v), (v, Q), (Q, V)]:
        require(square(a, b) == 1_000_000 and not inside[a, b])
    for a, b in [(U, w), (P, p), (w, q), (p, v), (w, v), (q, Q), (v, V)]:
        require(square(a, b) > cut and before(a, b))
    require(inside[p, q] == set(middle))

def test(ratio):
    weights = [F(2, 3)*ratio**j for j in range(len(points))]
    u0 = weights[0]

    def field(start, end, cloud):
        values = {start: 1}
        for b in points:
            if b in cloud and before(start, b) and (b == end or before(b, end)):
                values[b] = sum(values[a]*weights[len(inside[a, b] & cloud)]
                                for a in edges[b] if a in values)
        return values[end]

    def difference(start, end, base, bits):
        total = 0
        for flags in product((0, 1), repeat=len(bits)):
            cloud = base | {x for x, on in zip(bits, flags) if on}
            total += (-1)**flags.count(0) * field(start, end, cloud)
        return total

    def terms(w, p, q, v):
        cloud = set(middle)
        def jump(a, b):
            if a not in edges[b]:
                return 0
            k = len(inside[a, b] & cloud)
            return weights[k+1]-weights[k]

        def f(a, b):
            return field(a, b, cloud | {a, b})

        return (u0**2*f(p, q),
                sum(jump(w, s)*f(s, q)*u0 for s in middle),
                sum(u0*f(p, t)*jump(t, v) for t in middle),
                sum(jump(w, s)*f(s, t)*jump(t, v)
                    for s, t in product(middle, repeat=2) if before(s, t)),
                sum(jump(w, s)*jump(s, v) for s in middle))

    cases = 0
    for extend_left, extend_right in product((0, 1), repeat=2):
        start, end = (U if extend_left else P), (V if extend_right else Q)
        toggles = (P,)*extend_left + (Q,)*extend_right
        fixed = {start, end, *middle}
        # Compute the entire response table before taking the four differences.
        G = {}
        for flags in product((0, 1), repeat=len(marks)):
            state = frozenset(x for x, on in zip(marks, flags) if on)
            G[state] = difference(start, end, fixed | state, toggles)

        # A nonzero multilinear coefficient may use only one group per side.
        coeff = G.copy()
        for bit in marks:
            for state in coeff:
                if bit in state:
                    coeff[state] -= coeff[state-{bit}]
        for state, value in coeff.items():
            if value:
                for side in (left, right):
                    require(sum(bool(state.intersection(group)) for group in side) <= 1)

        for (w, p), (q, v) in product(left, right):
            bits = (w, p, q, v)
            parts = terms(*bits)
            central = difference(w, v, {w, v, *middle}, (p, q))
            require(all(parts) and central != 0 and sum(parts) == central)
            other = sorted(set(marks)-set(bits))
            for flags in product((0, 1), repeat=len(other)):
                base = frozenset(x for x, on in zip(other, flags) if on)
                mixed = sum((-1)**f.count(0)*G[base | {x for x, on in zip(bits, f) if on}]
                            for f in product((0, 1), repeat=4))
                require(mixed == u0**(2+len(toggles))*central)
                cases += 1
    return cases

if __name__ == "__main__":
    count = sum(test(ratio) for ratio in [F(-1, 2), F(-3, 4), F(-3, 5)])
    print(count, "exact mixed differences passed, all five terms nonzero")
