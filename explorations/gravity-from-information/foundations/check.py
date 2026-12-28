"""Arithmetic checks for the limiting gauge on a non-symmetric spacetime box."""
from fractions import Fraction as Q
from itertools import combinations, product

# K has coordinates (-left_i, right_i).
left, right = (1, 3, 2, 1), (3, 1, 3, 2)
zero = (0, 0, 0, 0)


def faces(x, v):
    return [(Q(a, scale), Q(b, scale))
            for a, b, l, r in zip(x, v, left, right)
            for scale in (-l, r)]


def energy(x, v):
    # Exact integration by breaking at all pair crossings and support endpoints.
    lines = faces(x, v)
    cuts = sorted({(b - a) / (c - d)
                   for (a, c), (b, d) in combinations(lines + [(Q(1), Q(0))], 2)
                   if c != d})
    total = Q(0)
    for lo, hi in zip(cuts, cuts[1:]):
        t = (lo + hi) / 2
        value, slope = max((a + b*t, b) for a, b in lines)
        if value < 1:
            total += (hi - lo) * slope**2
    return total


def test():
    count = 0
    for spatial in [(1, 0, 0), (0, -1, 0), (Q(3, 5), Q(-4, 5), 0),
                    (Q(-1, 3), Q(2, 3), Q(2, 3))]:
        v = (1,) + spatial
        assert sum(i*i for i in spatial) == 1
        costs = [b for _, b in faces(zero, v)]
        bound = max(costs) - min(costs)
        assert energy(zero, v) == bound
        for offset in product([Q(-3, 2), Q(-1, 5), 0, Q(4, 5), 2], repeat=3):
            assert energy((0,) + offset, v) <= bound
            count += 1
    print("Central equalities and", count, "exact line checks passed.")


if __name__ == "__main__":
    test()
