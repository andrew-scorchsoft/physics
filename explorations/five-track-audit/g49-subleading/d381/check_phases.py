"""Full block assignments at fixed transverse norms. Exact rational arithmetic."""
from fractions import Fraction as Q
from itertools import product


def partitions(k, m):
    if not k:
        yield ()
    for i in range(1, min(k, m)+1):
        for rest in partitions(k-i, i):
            yield (i,)+rest


def derivative(n, gram):
    # gram is derivative of pairwise dot products with respect to s.
    # Each object selects a block with probability proportional to its size.
    k = sum(n)
    total = Q(0)
    for hits in product(range(len(n)), repeat=len(gram)):
        probability = Q(1)
        for i in hits:
            probability *= Q(n[i], k)
        total -= probability*sum(Q(gram[i][j], n[a])
                                 for i, a in enumerate(hits)
                                 for j, b in enumerate(hits) if a == b)
    return total


four = [[-1, 1], [1, -1]]  # the two Wick pairs
half = Q(1, 2)
mixed = [[-1, half, half], [half, 0, -half], [half, -half, 0]]
assert all(sum(row) == 0 for row in four+mixed)
cases = 0
for k in range(1, 13):
    for n in partitions(k, k):
        a, b = derivative(n, four), derivative(n, mixed)
        assert 3*a == 6*b and b == Q(len(n)-1, k)
        cases += 1
# k=2 critical relative slopes in units beta^2 gamma
assert Q(1, 2)*derivative((1, 1), mixed)/4/Q(3, 2) == Q(1, 24)
assert Q(1, 2)*derivative((1, 1), four)*3/4/Q(3, 2) == Q(1, 4)
print(cases, "exact block assignments by partition through k=12 passed.")

