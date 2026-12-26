"""Three statements in the write-up that go further than their proofs. Exact integers."""
from collections import Counter
from functools import reduce
from itertools import product, combinations_with_replacement as cwr
from math import gcd

def halves(charges, k):
    """S+ and S- of Spin(2m) restricted to Z_k; the generator is the lift exp(2 pi i sum(c_j J_j)/k),
    with sum over (+-c_j/2). Exponents are kept modulo 2k in units of 1/2."""
    p, m = Counter(), Counter()
    for s in product((1, -1), repeat=len(charges)):
        (p if reduce(int.__mul__, s) == 1 else m)[sum(a * b for a, b in zip(s, charges)) % (2 * k)] += 1
    return p, m

def excess(p, m):
    d = Counter(p); d.subtract(m)
    return {a: b for a, b in d.items() if b}

print("A. Theorem 3 for a finite subgroup: centre of Spin(14), generator = rotation by pi in 7 planes")
d = excess(*halves([1] * 7, 2))
print("   S+ - S- on Z4 characters:", d, " gcd", reduce(gcd, d.values()))
assert reduce(gcd, d.values()) == 64

print("B. Spin(18) -> Lorentz-blind Spin(10) x (cyclic subgroup of Spin(8)): excess = (16-16bar)(8s-8c)")
hits = {}
for k in range(2, 13):
    for c in cwr(range(0, k), 4):
        d = excess(*halves(c, k))
        if d: hits.setdefault(reduce(gcd, d.values()), (k, c, dict(sorted(d.items()))))
for g, (k, c, d) in sorted(hits.items()):
    print("   gcd", g, "first at Z_%d charges %s:" % (k, c), d)

print("C. Physical count of the so(18) and so(26) lines printed by verify.py")
# X, Y = coefficients of spin (1/2,0), (0,1/2) in units of 16-16bar; left-handed total is X-Y
def poly(nw, n22):
    """(L-2)^nw (R-2)^nw (L-R)^n22 -> coefficients X, Y. L, R are doublet characters."""
    f = Counter({(0, 0): 1})
    def times(terms):
        nonlocal f
        o = Counter()
        for (a, b), v in f.items():
            for (da, db), t in terms: o[a + da, b + db] += v * t
        f = o
    L = [((1, 0), 1), ((-1, 0), 1)]; R = [((0, 1), 1), ((0, -1), 1)]
    for _ in range(nw): times(L + [((0, 0), -2)]); times(R + [((0, 0), -2)])
    for _ in range(n22): times(L + [(w, -v) for w, v in R])
    mult = lambda i, j: f[i, j] - f[i + 2, j] - f[i, j + 2] + f[i + 2, j + 2]
    return mult(1, 0), mult(0, 1)
for nw, n22 in [(0, 1), (1, 0), (1, 1), (0, 3), (2, 0), (1, 2), (2, 1), (0, 5)]:
    X, Y = poly(nw, n22); n = 10 + 8 * nw + 4 * n22
    print(f"   so({n}): {nw} x [2(2,1)+2(1,2)] + {n22} x (2,2) + 10:  X={X:+d} Y={Y:+d}  net left-handed (X-Y)={X-Y:+d}")
