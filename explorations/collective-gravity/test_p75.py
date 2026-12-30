"""Exact frozen P75 test. Run on Linux with python -B test_p75.py."""

if __name__ == "__main__":
    import os
    import resource
    import signal
    import time

    start = time.monotonic()
    signal.alarm(120)
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_AS, (2**30, 2**30))
    resource.setrlimit(resource.RLIMIT_CPU, (120, 120))

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


GRIDS = [(Q(5, 4), Q(3, 2), Q(2)), (Q(6, 5), Q(2), Q(8)),
         (Q(11, 10), Q(7, 5), Q(10)), (Q(3, 2), Q(4), Q(5))]
SIGNS = [*product((-1, 1), repeat=3), (-1, -1, 0)]
SPINS = range(25)
ONES = (Q(1),) * 3


def require(ok, message):
    if not ok:
        raise RuntimeError("FAIL " + message)


def basis(g):
    """Compute P_j/E by recurrence and check against the explicit polynomials."""
    p = [Q(1), g]
    for j in range(2, len(SPINS)):
        p.append(((2*j-1)*g*p[-1] - (j-1)*p[-2])/j)
    for j in SPINS:
        direct = sum(comb(j, k)**2 * (g+1)**k * (g-1)**(j-k)
                     for k in range(j+1)) / 2**j
        require(p[j] == direct, f"Legendre polynomial at {g}, spin {j}")
    return [v/(2*g*g-1) for v in p]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def minimise(columns):
    """Return primal strengths and a lower-bound witness using only the columns."""
    pairs = {(i, j): cross(columns[i], columns[j]) for i, j in combinations(SPINS, 2)}
    # Try to reproduce (1,1,1) directly, scanning triples by highest spin.
    for k in SPINS:
        for i, j in combinations(range(k), 2):
            det = dot(pairs[i, j], columns[k])
            if not det:
                continue
            weights = (sum(pairs[j, k])/det, -sum(pairs[i, k])/det, sum(pairs[i, j])/det)
            if min(weights) >= 0:
                return dict(zip((i, j, k), weights)), (Q(0),)*3

    # A plane through two rays can separate the target from the cone.
    # Touch the plane with the error cube, then test if the contact point
    # lies in the nonnegative span of the rays.
    for (i, j), normal in pairs.items():
        if not all(normal) or not sum(normal):
            continue
        scale = sum(map(abs, normal)) * (1 if sum(normal) < 0 else -1)
        q = tuple(v/scale for v in normal)
        if any(dot(q, col) < 0 for col in columns):
            continue
        radius = -sum(q)
        point = tuple(1 + (radius if v > 0 else -radius) for v in q)
        a = cross(point, columns[j])[2] / normal[2]
        b = cross(columns[i], point)[2] / normal[2]
        if min(a, b) >= 0:
            return {i: a, j: b}, q
    raise RuntimeError("FAIL no certificate found")


def verify(columns, strengths, q):
    """Check the full unscaled primal and dual, with zero tolerance."""
    w = [strengths.get(j, Q(0)) for j in SPINS]
    require(min(w) >= 0, "negative strength")
    errors = tuple(dot(w, row) - 1 for row in zip(*columns, strict=True))
    require(sum(map(abs, q)) <= 1, "dual norm")
    require(all(dot(q, col) >= 0 for col in columns), "dual inequality")
    require(max(map(abs, errors)) == -dot(q, ONES), "duality gap")
    return errors


def compare(grid, signs, strengths, errors):
    """Only after certification, compare to the frozen prediction."""
    if signs[1:] not in ((-1, 1), (-1, 0)):
        require(errors == (0, 0, 0), "expected zero optimum")
        require(sum(w > 0 for w in strengths.values()) <= 3, "spin count")
        return "zero"
    x, y, z = grid
    lx, ly, lz = [(3*g**2-1)/2 for g in grid]
    hx, hy, hz = [(35*g**4-30*g**2+3)/8 for g in grid]
    ex, ey, ez = [2*g**2-1 for g in grid]
    c = (lx*hy-ly*hx)/(ly*hz-lz*hy)
    b0 = (lx+c*lz)/ly
    require(lx-b0*ly+c*lz == hx-b0*hy+c*hz == 0, "annihilator")
    branch = "fixed"
    if signs[0] == -1:
        other = (x*ly-y*lx)/(signs[2]*z*ly+y*lz)
        branch = "C0" if c > other else "other" if other > c else "tie"
        c = max(c, other)
    b = (lx+c*lz)/ly
    expected = (1-b+c)/(3*(ex+b*ey+c*ez))
    require(expected > 0 and errors == (expected, -expected, expected), "signed errors")
    return branch


def main():
    branches = []
    for grid in GRIDS:
        rows = [basis(g) for g in grid]
        for signs in SIGNS:
            print(" ".join(map(str, grid)), "".join({1: "+", -1: "-", 0: "0"}[s]
                                                   for s in signs), end=" ", flush=True)
            columns = [tuple(row[j]*(s if j % 2 else 1) for row, s in zip(rows, signs))
                       for j in SPINS]
            strengths, q = minimise(columns)
            errors = verify(columns, strengths, q)
            branch = compare(grid, signs, strengths, errors)
            branches.append(branch)
            print(branch, "radius", max(map(abs, errors)), "strengths",
                  " ".join(f"{j}={w}" for j, w in strengths.items() if w),
                  "dual", *q)
    require(len(branches) == 36 and branches.count("zero") == 24, "fit count")
    require({"C0", "other"} <= set(branches), "strict maxima")


if __name__ == "__main__":
    main()
    usage = resource.getrusage(resource.RUSAGE_SELF)
    elapsed = time.monotonic() - start
    cpu = usage.ru_utime + usage.ru_stime
    require(len(os.sched_getaffinity(0)) == 1 and usage.ru_maxrss <= 2**20
            and max(elapsed, cpu) <= 120, "resources")
    print(f"PASS 36 fits, {elapsed:.3f}s elapsed, {cpu:.3f}s CPU, {usage.ru_maxrss} KiB peak RSS")
