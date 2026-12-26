"""Referee 2: Corollary 3, the size of its counterexamples, and the E6 step. Standard library only."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product


def rank(M):
    M = [[Q(x) for x in r] for r in M]
    r = 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c] / M[r][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
    return r


# 1. Ranks. Torus coordinates: Lorentz a, b; colour t1, t2 (t3 = -t1-t2); then the rest.
half = Q(1, 2)
lor = lambda n: [[half, half] + [0] * n, [half, -half] + [0] * n]
# Standard Model: weak s, hypercharge y
sm = lor(4) + [[0, 0, 1, 0, 0, -Q(1, 3)], [0, 0, 0, 1, 0, -Q(1, 3)], [0, 0, -1, -1, 0, -Q(1, 3)],
               [0, 0, 0, 0, half, half], [0, 0, 0, 0, -half, half]]
# Pati-Salam: B-L x, weak s, right-handed s'
ps = lor(5) + [
    [0, 0, 1, 0, 1, 0, 0], [0, 0, 0, 1, 1, 0, 0], [0, 0, -1, -1, 1, 0, 0],
    [0, 0, 0, 0, 0, half, half], [0, 0, 0, 0, 0, half, -half]]
print("1. rank of the seven weights of (2,2)+10: Standard Model", rank(sm), " Pati-Salam", rank(ps))
rel = [sum(sm[i][c] for i in (2, 3, 4)) + sum(sm[i][c] for i in (5, 6)) for c in range(6)]
print("   the one relation for the Standard Model, v1+...+v5 =", [str(x) for x in rel])
assert rank(sm) == 6 and rank(ps) == 7 and not any(rel)


# 2. Every Q in R(Spin 15) that vanishes on that rank-6 torus is a multiple of
#    M = prod (e^{f/2}-e^{-f/2}), f running over +/-w_i1 +/- ... +/-w_i5 up to overall sign.
def forms(m, s):
    out = []
    for S in combinations(range(m), s):
        for e in product((1, -1), repeat=s - 1):
            v = [0] * m
            for i, x in zip(S, (1,) + e): v[i] = x
            out.append(tuple(v))
    return out


def check_forms(m, s):
    F = forms(m, s)
    P = set(F)
    def sign(g):
        n = 0
        img = set()
        for v in F:
            w = g(v)
            if w not in P:
                n += 1
                w = tuple(-x for x in w)
            img.add(w)
        assert img == P
        return (-1) ** n
    gens = [lambda v, i=i: v[:i] + (v[i + 1], v[i]) + v[i + 2:] for i in range(m - 1)]
    gens.append(lambda v: v[:-1] + (-v[-1],))
    assert all(sign(g) == 1 for g in gens), "not Weyl invariant"
    return len(F), tuple(Q(sum(c), 2) for c in zip(*F))


def dim_so(n, lam):
    m = n // 2
    r = [Q(n, 2) - 1 - i for i in range(m)]
    l = [x + y for x, y in zip(lam, r)]
    d = Q(1)
    for i, j in combinations(range(m), 2):
        d *= (l[i] ** 2 - l[j] ** 2) / (r[i] ** 2 - r[j] ** 2)
    if n % 2:
        for i in range(m): d *= l[i] / r[i]
    assert d.denominator == 1
    return int(d)


assert dim_so(14, [half] * 7) == 64 and dim_so(15, [half] * 7) == 128 and dim_so(14, [1] + [0] * 6) == 14
n, top = check_forms(7, 5)
lam = [x + half for x in top]
d = dim_so(14, lam)
print("2. %d linear factors, product is Weyl invariant, top weight" % n, [str(x) for x in top])
print("   least possible largest extra multiplet: highest weight", [str(x) for x in lam], "dimension %.1e" % float(d))

# The same construction small enough to expand: so(7) with the relation w1 + w2 + w3 = 0. Here half of
# w1+w2+w3 is already a weight, so the factors are e^{f/4}-e^{-f/4}. The answer is 1 + 7 - 8.
n3, top3 = check_forms(3, 3)
M = Counter({(0, 0, 0): 1})
for f in forms(3, 3):
    N = Counter()
    for u, c in M.items():
        N[tuple(x + y for x, y in zip(u, f))] += c
        N[tuple(x - y for x, y in zip(u, f))] -= c
    M = N                                     # weights times 4
want = Counter({(0, 0, 0): 2})
for k in range(3):
    for e in (4, -4): want[tuple(e if i == k else 0 for i in range(3))] += 1
for e in product((2, -2), repeat=3): want[e] -= 1
assert {u: c for u, c in M.items() if c} == dict(want)
print("   so(7) analogue: the product is 1 + 7 - 8, the well-known coincidence on G2 and SU(3)")

# 3. E6: every A2, the roots orthogonal to it, and the most orthogonal ones among them.
E8 = [tuple(2 * x for x in v) for v in
      (tuple((e1 if k == i else e2 if k == j else 0) for k in range(8))
       for i, j in combinations(range(8), 2) for e1 in (1, -1) for e2 in (1, -1))]
E8 += [e for e in product((1, -1), repeat=8) if e.count(-1) % 2 == 0]
ip = lambda u, v: sum(x * y for x, y in zip(u, v)) // 4
A = E8[0]; B = next(r for r in E8 if ip(r, A) == -1)
E6 = [r for r in E8 if ip(r, A) == ip(r, B) == 0]
assert len(E8) == 240 and len(E6) == 72
seen = Counter()
for a, b in combinations(E6, 2):
    if ip(a, b) != -1: continue
    O = [r for r in E6 if ip(r, a) == ip(r, b) == 0]
    best = 2 if any(ip(u, v) == 0 for u, v in combinations(O, 2)) else 1
    if any(ip(u, v) == ip(u, w) == ip(v, w) == 0 for u, v, w in combinations(O, 3)): best = 3
    seen[(len(O), best)] += 1
print("3. E6, all A2 pairs: (orthogonal roots, largest orthogonal set) ->", dict(seen))
assert set(seen) == {(12, 2)}
