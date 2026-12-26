"""Reproduce published results before trusting the tools."""
from collections import Counter
from itertools import combinations
from core import dual, half_spinors, mul, multiple, plus, su2, su5, so10, tensor

# 1. Fonseca 1504.03695, Table 2: embeddings of SU(5) in SO(N), (chiral pairs in brackets).
published = {10: (2, 1), 14: (1, 0), 18: (1, 0), 22: (3, 0), 26: (4, 0), 30: (10, 3)}
r = su5()
bl = [(10, "5"), (20, "10"), (24, "24"), (30, "15")]


def build(n):
    def rec(i, left, acc):
        if i == len(bl):
            if acc:
                yield acc, left
            return
        for k in range(left // bl[i][0] + 1):
            yield from rec(i + 1, left - k * bl[i][0], acc + [bl[i][1]] * k)
    yield from rec(0, n, [])


for n, want in published.items():
    chiral = other = 0
    for names, zeros in build(n):
        V = Counter({tuple([0] * 5): zeros} if zeros else {})
        for nm in names:
            V.update(r[nm])
            if nm != "24":
                V.update(dual(r[nm]))
        p, m = half_spinors(V)
        if plus(p, dual(p), -1):
            chiral += 1
        else:
            other += 1
    got = (other + 2 * chiral, chiral)   # each chiral embedding comes as a mirror pair
    print("SU(5) in SO(%d): got %s, published %s" % (n, got, want))
    assert got == want

# 2. SO(18) -> SO(10) x SO(5): 256 = 3(16,1) + (16,5) + 2(16bar,4) (Fonseca footnote 2; Wilczek-Zee).
s = so10()
z = tuple([0] * 5)
so5_4 = plus(tensor(su2(2), su2(1)), tensor(su2(1), su2(2)))
so5_5 = plus(tensor(su2(2), su2(2)), Counter({(0, 0): 1}))
V = plus(tensor(s["10"], Counter({(0, 0): 1})), tensor(Counter({z: 1}), Counter({w: 2 * m for w, m in so5_4.items()})))
p, m = half_spinors(V)
fam16, _ = half_spinors(s["10"])
dbl = lambda f: Counter({tuple(2 * x for x in w): c for w, c in f.items()})
want = plus(tensor(fam16, dbl(plus(so5_5, Counter({(0, 0): 3})))),
            tensor(dual(fam16), Counter({w: 2 * c for w, c in dbl(so5_4).items()})))
assert want in (p, m)
print("SO(18) -> SO(10) x SO(5) branching matches, including three hypercolour singlets")

# 3. SU(19): 19 = 16 + 3(1), 171 = 3(16) + 120 + 3(1). A true net three from one multiplet.
N19 = plus(s["16"], Counter({z: 3}))
items = list(N19.elements())
L2 = Counter(tuple(x + y for x, y in zip(u, v)) for u, v in combinations(items, 2))
assert sum(L2.values()) == 171
print("SU(19) 171 net families:", multiple(plus(L2, dual(L2), -1), plus(s["16"], dual(s["16"]), -1)))
