"""Reference calculation for PAIRED.md on small, supplied configurations.

readings(points, h, ell, R=4) returns the four readings at edge parameters
(0, 1/3, 2/3, 1), in that order. Supply all points in the causal hull in lab
window units, including those in the two cubes. No extra endpoints or random
draws are made. The order is exact for the supplied binary64 coordinates.
The weights and chain sums use floats. Cancellation, underflow and overflow
can limit accuracy. This is a small verification tool with quadratic storage,
not a simulation of the transition. Run directly for deterministic tests.
"""
from itertools import combinations
from math import (comb, exp, factorial, fsum, isclose, isfinite, log, log1p,
                  nextafter, pi, prod, sqrt)


B = tuple(a / 79403 for a in (80000, -893010, 2729690, -4341160, 3760800, -1336320))
KAPPA = 170737 * sqrt(6) / (8 * 79403)


def _pulse(p, shift):
    local = (p[0] - shift, p[1] - shift, p[2], p[3])
    if any(abs(t) >= 0.5 for t in local):
        return 0.0
    return exp(-fsum(log(0.25 - t*t)**2 for t in local))


def _count(n, eps):
    if eps == 1:
        return B[n] if n < len(B) else 0.0
    return eps * fsum(B[j] * comb(n, j) * eps**j * exp((n-j)*log1p(-eps))
                      for j in range(min(n+1, len(B))))


def _volume(s, h2, eps):
    # s and h2 use the same integer grid. Beyond this cut even the
    # polynomial times the exponential rounds to zero in binary64.
    if s > 128*h2:
        return 0.0
    v = pi * (s/h2)**2 / 24
    return eps * exp(-v) * fsum(b * v**j / factorial(j) for j, b in enumerate(B))


def _edges(points, h):
    """Yield (destination, [(origin, interval size, squared time), ...], h²)."""
    # All binary64 denominators are powers of two. Use one common lattice
    # for exact light-cone comparisons, independent of the input order.
    scale = max(x.as_integer_ratio()[1] for p in [*points, (h,)] for x in p)

    def integer(x):
        a, b = x.as_integer_ratio()
        return a * (scale // b)

    grid = [tuple(map(integer, p)) for p in points]
    h2 = integer(h)**2
    past = [0] * len(points)
    future = [0] * len(points)
    for j, q in enumerate(grid):
        incoming = []
        for i in range(j):
            p = grid[i]
            s = (q[0]-p[0])**2 - sum((q[k]-p[k])**2 for k in (1, 2, 3))
            if s > 0:
                past[j] |= 1 << i
                future[i] |= 1 << j
                incoming.append((i, s))
        yield j, [(i, (future[i] & past[j]).bit_count(), s)
                  for i, s in incoming], h2


def readings(points, h, ell, R=4, thetas=(0, 1/3, 2/3, 1)):
    """Compute S^[theta] for each requested theta on a common (t,x,y,z) list."""
    h, ell, R = map(float, (h, ell, R))
    thetas = tuple(map(float, thetas))
    if not (all(map(isfinite, (h, ell, R, *thetas))) and 0 < ell <= h and R >= 4):
        raise ValueError("Require finite parameters, 0 < ell <= h and R >= 4")
    points = sorted(tuple(map(float, p)) for p in points)
    if any(len(p) != 4 or not all(map(isfinite, p)) for p in points):
        raise ValueError("Each point needs four finite coordinates")
    if len(set(points)) != len(points):
        raise ValueError("Supply distinct points")
    eps = (ell/h)**4
    normalisation = KAPPA * h**2 * ell**4
    if not eps or not 0 < normalisation < float('inf'):
        raise ArithmeticError("Parameters exceed the usable floating-point range")

    # Sum chains ending at each point, then pair with the receiver.
    fields = [[] for _ in thetas]
    for j, incoming, h2 in _edges(points, h):
        edges = [(i, _volume(s, h2, eps), _count(n, eps)) for i, n, s in incoming]
        source = _pulse(points[j], 0)
        for a, field in zip(thetas, fields):
            terms = [field[i] * ((1-a)*volume + a*count)
                     for i, volume, count in edges]
            field.append(fsum([source, *terms]))
    receiver = [_pulse(p, R) for p in points]
    return tuple(normalisation * fsum(w*f for w, f in zip(receiver, field))
                 for field in fields)


def _brute(points, h, ell, theta):
    """Exhaust the chains and all retained subsets in each binomial mean."""
    points = sorted(points)
    eps = (ell/h)**4

    def square(p, q):
        return (q[0]-p[0])**2 - sum((q[k]-p[k])**2 for k in (1, 2, 3))

    def before(p, q):
        return p[0] < q[0] and square(p, q) > 0

    weights = {}
    for p, q in combinations(points, 2):
        if before(p, q):
            n = sum(before(p, r) and before(r, q) for r in points)
            count = fsum(B[k] * eps**k * (1-eps)**(n-k)
                         for mask in range(1 << n) if (k := mask.bit_count()) < 6)
            v = pi * square(p, q)**2 / (24*h**4)
            volume = exp(-v) * sum(b*v**j/factorial(j) for j, b in enumerate(B))
            weights[p, q] = eps * ((1-theta)*volume + theta*count)
    chains = (chain for k in range(1, len(points)+1) for chain in combinations(points, k))
    return KAPPA * h**2 * ell**4 * fsum(
        _pulse(c[0], 0) * _pulse(c[-1], 4) *
        prod(weights.get(pair, 0) for pair in zip(c, c[1:])) for c in chains)


def _check():
    # The cube centres are exactly null. Other points form timelike chains,
    # spacelike branches and an open interval containing more than five points.
    points = [(0, 0, 0, 0), (4, 4, 0, 0), (-0.25, 0.25, 0, 0),
              (4.25, 3.75, 0, 0), (2, 2, 0.25, 0), (2, 2, 0, -0.25),
              (1, 1, 0, 0), (3, 3, 0, 0), (1.5, 1.5, 0, 0), (2.5, 2.5, 0, 0)]
    assert readings(points[:2], 1, 1) == (0,)*4
    assert readings([], 1, 1) == (0,)*4
    for t in (nextafter(4, 3), nextafter(4, 5)):
        expected = KAPPA * B[0] * exp(-8*log(0.25)**2) if t > 4 else 0
        count = readings([points[0], (t, 4, 0, 0)], 1, 1)[-1]
        assert isclose(count, expected, rel_tol=2e-14)
    for ell in (0.5, 0.75, 1):
        theta = (0, 1/3, 2/3, 1, -0.1)
        got = readings(reversed(points), 1, ell, thetas=theta)
        for a, value in zip(theta, got):
            assert isclose(value, _brute(points, 1, ell, a), rel_tol=2e-12)
        assert got[0] != got[3]
    # Independently average count weights against Poisson probabilities.
    for eps in (0.125, 0.5, 1):
        for s in (1, 3, 5):
            mean = pi*s*s/(24*eps)
            average = fsum(_count(n, eps) * exp(-mean) * mean**n / factorial(n)
                           for n in range(150))
            assert isclose(average, _volume(s, 1, eps), rel_tol=2e-12)
    print("Passed 15 exhaustive chain comparisons, 9 Poisson means and null/empty checks.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    _check()
