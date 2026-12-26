"""Decisive checks for T17-01. Exact integers and fractions only. About half a minute."""
import random
from collections import Counter
from fractions import Fraction as Fr
from functools import reduce
from itertools import combinations, product
from math import gcd
from core import dual, half_spinors, plus
from scan import blocks, classify, excess, lor, planted, setup, sums, swap_symmetric, tensor

random.seed(1)


def det(M):
    M, d = [list(r) for r in M], Fr(1)
    for i in range(len(M)):
        p = next((r for r in range(i, len(M)) if M[r][i]), None)
        if p is None:
            return Fr(0)
        if p != i:
            M[i], M[p], d = M[p], M[i], -d
        d *= M[i][i]
        for r in range(i + 1, len(M)):
            f = M[r][i] / M[i][i]
            for c in range(i, len(M)):
                M[r][c] -= f * M[i][c]
    return d


# A. Factorisation: for so(2m), R(lam) - R(lam') = E(V) * chi_so(2m+1)(lam - 1/2).
#    t = x^(1/2). chi_D from the Weyl formula, chi_B computed separately as a sum over
#    so(2m) characters (branching rule), so the two sides are independent.
def chi_D(lam2, t):                       # lam2 = 2*lam
    m = len(t)
    l = [lam2[i] + 2 * (m - 1 - i) for i in range(m)]
    P = det([[t[j] ** e + t[j] ** -e for j in range(m)] for e in l])
    M = det([[t[j] ** e - t[j] ** -e for j in range(m)] for e in l])
    d = det([[t[j] ** (2 * e) + t[j] ** (-2 * e) for j in range(m)] for e in range(m - 1, -1, -1)])
    return (P + M) / d                    # the last row of d is 2, so d = 2 * denominator


def chi_B(mu2, t):                        # so(2m+1) restricted to so(2m) by interlacing
    m = len(mu2)
    rng = [range(mu2[i + 1], mu2[i] + 1, 2) for i in range(m - 1)] + [range(-mu2[-1], mu2[-1] + 1, 2)]
    return sum(chi_D(nu, t) for nu in product(*rng))


for m, trials in ((3, 6), (5, 6), (7, 4), (9, 2)):
    for k in range(trials):
        par = k % 2
        lam2 = sorted((2 * random.randint(0, 1) + 2 - par for _ in range(m)), reverse=True)
        if m >= 7:
            lam2 = [lam2[0]] + [2 - par] * (m - 1)
        t = [Fr(p, 1 + (p % 3)) + 1 for p in random.sample(range(1, 40), m)]
        E = reduce(lambda a, b: a * b, (x - 1 / x for x in t))
        lhs = chi_D(lam2, t) - chi_D(lam2[:-1] + [-lam2[-1]], t)
        assert lhs == E * chi_B([x - 1 for x in lam2], t) != 0
print("A. factorisation of R - R* holds exactly for so(6), so(10), so(14), so(18) samples")

# B. The degree count. Family excess starts at degree 5; with Lorentz, at degree 7.
fam_Y = [1] * 6 + [-4] * 3 + [2] * 3 + [-3] * 2 + [6]
print("B. sum of (6Y)^k over one family, k=1,3,5,7:", [sum(y ** k for y in fam_Y) for k in (1, 3, 5, 7)])
assert [sum(y ** k for y in fam_Y) for k in (1, 3)] == [0, 0] and sum(y ** 5 for y in fam_Y) == 4320
for m in (5, 7, 9):                       # half-spinor of so(2m): odd traces vanish below degree m
    h = [random.randint(1, 20) for _ in range(m)]
    w = [sum(s * x for s, x in zip(sg, h)) for sg in product((1, -1), repeat=m) if reduce(int.__mul__, sg) == 1]
    tr = {k: sum(x ** k for x in w) for k in range(1, m + 1, 2)}
    assert all(tr[k] == 0 for k in tr if k < m) and tr[m] != 0
print("   half-spinors of so(10), so(14), so(18): first non-zero odd trace is at degree 5, 7, 9")

# C. Exhaustive embeddings. A zero weight in the vector makes S+ = S-, so those are skipped.
for K, nmax, ch in (("su5", 26, None), ("so10", 26, None), ("sm", 14, [-3, -2, -1, 0, 1, 2, 3, 6])):
    reps, fam = setup(K, ch) if ch else setup(K)
    assert planted(fam)
    bl = blocks(reps, nmax)
    clean, loose, tested = [], {}, 0
    for n, idx in sums(bl, nmax):
        V = Counter()
        for i in idx:
            V.update(bl[i][2])
        D = excess(V)
        tested += 1
        assert reduce(gcd, D.values()) == 1           # Theorem 3: never two copies of anything
        N, M, rest, _, _ = classify(D, fam)
        name = " + ".join(bl[i][1] for i in idx)
        if (N or M) and not rest:
            clean.append((n, N, M, name))
        elif N and swap_symmetric(name):
            loose[(n, N)] = name
    print(f"C. {K}: {tested} embeddings, n <= {nmax}. Clean cases: {clean}")
    print("   spin-1/2-only counts, with other unpaired spins left over:", sorted(loose))
    assert len(clean) == 1 and clean[0][:3] == (14, 1, -1)
    if K != "sm":
        assert (22, 3) in loose and (22, 5) in loose

# D. Independent count for the standard embeddings, straight from sign strings.
for n, extra in ((14, 0), (18, 2)):
    c = Counter()
    for s in product((1, -1), repeat=n // 2):
        if reduce(int.__mul__, s) == 1:
            c["L" if s[0] * s[1] == 1 else "R", "16" if reduce(int.__mul__, s[2:7]) == 1 else "16bar"] += 1
    print(f"D. half-spinor of so({n}), complex dimensions by handedness and type:", dict(c))
    net = c["L", "16"] - c["L", "16bar"]
    assert net == (32 if n == 14 else 0)

# E. E6 can't hold sl2 + sl2 + sl3 + sl2 + u1 at all: that has rank 6, so it would be a root
#    subsystem, but only two mutually orthogonal roots are orthogonal to any A2.
R = [tuple(2 * s * (k == i) + 2 * t * (k == j) for k in range(5)) + (0,)
     for i, j in combinations(range(5), 2) for s in (1, -1) for t in (1, -1)]
R += [s + (3 * e,) for s in product((1, -1), repeat=5) for e in (1, -1) if reduce(int.__mul__, s) == e]
ip = lambda u, v: 3 * sum(a * b for a, b in zip(u[:5], v[:5])) + u[5] * v[5]     # last axis scaled by sqrt 3
assert len(R) == 72 and {ip(u, u) for u in R} == {24}
best = set()
for u, v in combinations(R, 2):
    if ip(u, v) == -12:
        O = [r for r in R if ip(r, u) == ip(r, v) == 0]
        k = 0
        for trip in combinations(O, 3):
            if all(ip(a, b) == 0 for a, b in combinations(trip, 2)):
                k = 3
        best.add((len(O), max(k, 2)))
print("E. E6: roots orthogonal to an A2, largest orthogonal set among them:", best)
assert best == {(12, 2)}

# F. SL and SU groups do escape. V = 3 (2,1) + 16 in SL(22,C): the 231 = Lambda^2 V.
from core import so10
z = (0,) * 5
V = plus(Counter({(a, 0) + z: 3 for a in (1, -1)}), Counter({(0, 0) + w: 1 for w in so10()["16"]}))
items = list(V.elements())
L2 = Counter(tuple(x + y for x, y in zip(u, v)) for u, v in combinations(items, 2))
assert sum(L2.values()) == 231
S = so10()["16"]                      # same weight scale as V, unlike setup()
fam = plus(S, dual(S), -1)
N, M, rest, _, Y = classify(plus(L2, dual(L2), -1), fam)
print("F. 231 of SL(22,C): net families", N, "other unpaired spins", rest)
assert N == 3 and not rest and not Y
print("ALL CHECKS PASSED")
