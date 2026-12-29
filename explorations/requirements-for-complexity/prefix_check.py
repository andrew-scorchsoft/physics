"""Unregistered post-hoc algebra check for D216. No prediction is tested."""

from itertools import product
from math import log2


def prefix_classes(points, n):
    """Group indices by prefix, with weights for the two next signs."""
    for i in range(n):
        for prefix in {x[:i] for x in points}:
            plus = [j for j, x in enumerate(points) if x[:i] == prefix and x[i] == 1]
            minus = [j for j, x in enumerate(points) if x[:i] == prefix and x[i] == -1]
            if not (plus and minus):
                continue  # Both entropy and the variance increment vanish.
            count = len(plus) + len(minus)
            p = len(plus) / count
            entropy = -p * log2(p) - (1 - p) * log2(1 - p)
            yield i, plus, minus, p, entropy, count / len(points)


def main():
    n = 3
    tolerance = 1e-13
    states = list(product((-1, 1), repeat=n))
    runs = tight = 0
    for mask in range(1, 2 ** len(states)):
        points = [x for j, x in enumerate(states) if mask & (1 << j)]
        classes = list(prefix_classes(points, n))
        for cell in product((-1, 1), repeat=len(points)):
            variance = 1 - (sum(cell) / len(points)) ** 2
            scores = [0.0] * n
            increments = 0.0
            for i, plus, minus, p, entropy, mass in classes:
                u = sum(cell[j] for j in plus) / len(plus)
                v = sum(cell[j] for j in minus) / len(minus)
                increment = p * (1 - p) * (u - v) ** 2
                assert entropy * (1 - u * v) <= 1 + increment + tolerance
                scores[i] += mass * entropy * (1 - u * v)
                increments += mass * increment
            assert abs(increments - variance) < tolerance
            # An arbitrary set of incident rows can collect at most this excess.
            excess = sum(max(0, score - 1) for score in scores)
            assert excess <= variance + tolerance
            if variance > 0 and abs(excess - variance) < tolerance:
                tight += 1
            runs += 1
    print(f"{runs} cases, {tight} nonconstant cases attaining equality")


if __name__ == "__main__":
    main()
