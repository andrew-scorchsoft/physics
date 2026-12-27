"""Exact controls for the one-bend mixed difference, not asymptotic tests."""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod

P, Q = (0, 0, 0), (2002, 0, 0)
MARKS = ((1001, 1000, 0), (1001, 800, 600), (1001, 800, -600))
# One transverse dimension is suppressed. The unused coordinate is zero.


def sq(a, b):
    t, x, y = (v - u for u, v in zip(a, b))
    return t*t - x*x - y*y


def before(a, b):
    return a[0] < b[0] and sq(a, b) >= 0


def step(a, b, particles, k, cutoff):
    if not before(a, b) or sq(a, b) >= cutoff**2:
        return 0
    j = sum(before(a, z) and before(z, b) for z in particles)
    return F((-1)**j*(j+1), 2**j) if j >= k else 0


def signal(particles, starts, ends, k, cutoff):
    # Propagate all sources together, counting all sprinkled points.
    field = {}
    for b in sorted(particles):
        field[b] = starts.get(b, 0) + sum(
            field[a]*step(a, b, particles, k, cutoff) for a in field
        )
    return sum(w*field[b] for b, w in ends.items())


def path_sum(a, b, particles, k, cutoff):
    # Independently enumerate subsets of the open interval.
    interior = sorted(z for z in particles if before(a, z) and before(z, b))
    out = 0
    for size in range(len(interior)+1):
        for middle in combinations(interior, size):
            chain = (a, *middle, b)
            out += prod(step(x, y, particles, k, cutoff)
                        for x, y in zip(chain, chain[1:]))
    return out


def trial(k, cutoff=80, competitor=False):
    starts = {P: 2, (25, 0, 0): -3}
    ends = {Q: -5, (1980, 0, 0): 7}
    cloud = set(starts) | set(ends)
    # Insert points away from both tips. Perturbing one count
    # can alter an edge even when no path visits the inserted point.
    for m in MARKS:
        for j in range(k):
            frac = F(j+2, k+3)
            for a, b in [(P, m), (m, Q)]:
                cloud.add(tuple(x+frac*(y-x) for x, y in zip(a, b)))
    if competitor:
        starts[(0, 1, 0)] = 11
        cloud.update(starts)
    assert len(cloud & set(MARKS)) == 0
    for a, b in combinations(MARKS, 2):
        assert sq(a, b) < -80**2
    slopes = [starts[P]*ends[Q]*path_sum(P, m, cloud | {m}, k, cutoff)
              * path_sum(m, Q, cloud | {m}, k, cutoff) for m in MARKS]
    assert all(slopes)
    base = signal(cloud, starts, ends, k, cutoff)
    mismatches = 0
    for bits in product((0, 1), repeat=len(MARKS)):
        actual = signal(cloud | {m for m, on in zip(MARKS, bits) if on},
                        starts, ends, k, cutoff)
        expected = base + sum(x*y for x, y in zip(slopes, bits))
        mismatches += (actual != expected)
    return mismatches


if __name__ == "__main__":
    for k in range(4):
        assert trial(k) == 0
    # Removing the cutoff allows a bypass. A competitor at the same time
    # with a better null projection can also see a mark.
    assert trial(0, cutoff=3000) == 7
    assert trial(0, competitor=True) == 7
    print("32 exact cases passed. Both deliberate failures detected.")
