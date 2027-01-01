"""Exact integer checks of LOCAL, with no numerical integrations."""
from collections import Counter
from itertools import combinations, permutations, product


def spin9_multiplicity(n):
    """Weyl alternating sum, with doubled weights."""
    weights = tuple(product((-1, 1), repeat=4))
    wt = Counter(tuple(map(sum, zip(*c))) if n else (0,) * 4
                 for c in combinations(weights, n))
    rho = (7, 5, 3, 1)
    ans = 0
    for p in permutations(range(4)):
        inversions = sum(i > j for i, j in combinations(p, 2))
        for signs in weights:
            delta = tuple(rho[i] - signs[i]*rho[j] for i, j in enumerate(p))
            ans += (-1)**(inversions + signs.count(-1)) * wt[delta]
    return ans


assert [spin9_multiplicity(n) for n in range(0, 9, 2)] == [1, 0, 0, 0, 1]

# b and f count fluctuating adjoints, n common odd. u and v count mixed
# ends. Use twice the weight so there is no floating-point threshold.
pure, mixed = set(), set()
for b, f, n, u, v in product(range(5), range(4), range(9), range(5), range(4)):
    if (f+n+v) % 2 or (u+v) % 2 or 2*(b+u)+3*(f+v)+n >= 8:
        continue
    if u+v == 0:
        pure.add((b, f, n))
        assert (b+f <= 2 and f+n in (0, 2, 4, 6)) or (b, f, n) == (3, 0, 0)
    else:
        mixed.add((b, f, n, u, v))
assert mixed == {(0, 0, 0, 2, 0), (1, 0, 0, 2, 0), (0, 0, 0, 0, 2),
                 (0, 0, 2, 2, 0), (0, 0, 1, 1, 1)}
print("Spin(9) and subquartic weights passed.", len(pure), "pure,", len(mixed), "mixed")

# Independent power count. Cancel off-block pairs and far frames.
# Each adjoint colour pair has two real gauge dimensions, eighteen real
# transverse off-block bosons and thirty-two off-block odd coefficients.
assert 2-18+32//2 == 0 and -4+8//2 == 0
for p, q in product(range(64), repeat=2):
    m = p+q-1
    if m < 0 or (p, q) == (1, 0):
        continue
    exponent = 4*m+6*q-8*m-8*q
    assert exponent == -4*m-2*q
    assert exponent + (2 if m else 0) <= -2
    if m > 0:
        assert 10*m - 16*m + 2 <= -4
print("Dyadic margins passed, including the solitary far root.")

# Four external legs. Disk with j legs costs 2j-4+2, annulus costs 2j.
def partitions(n, limit):
    if n == 0:
        yield ()
    for j in range(1, min(limit, n)+1):
        for rest in partitions(n-j, j):
            yield (j,) + rest


for sizes in partitions(4, 4):
    for loops in product((0, 1), repeat=len(sizes)):
        grade = sum(2*(j-1)+2*l for j, l in zip(sizes, loops))
        if grade < 2:
            assert sizes == (1,)*4 and not any(loops)
        if grade == 2:
            assert (sizes == (2, 1, 1) and not any(loops)) or (
                sizes == (1,)*4 and sum(loops) == 1)
print("Source topology passed.")
