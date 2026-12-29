"""Reproduce P30 (formerly P28) from FREEZE.md. Run with Python 3.10+ and NumPy."""

from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations
from math import comb, exp, log, log10, pi

import numpy as np


MASKS = tuple(j for j in range(64) if 2 <= j.bit_count() <= 5)
NODES = tuple(F(57 + j, 57) for j in range(1, 57))
# cos(n*pi/6) = (c + d*sqrt(3))/2. Both components are exact.
COS = ((2, 0), (0, 1), (1, 0), (0, 0), (-1, 0), (0, -1),
       (-2, 0), (0, -1), (-1, 0), (0, 0), (1, 0), (0, 1))


def interpolate(values):
    """Newton divided differences, expanded in ascending powers of U."""
    row = list(values)
    p = [F(0)] * len(row)
    basis = [F(1)]
    for r, x in enumerate(NODES):
        for j, value in enumerate(basis):
            p[j] += row[0] * value
        row = [(b - a) / (NODES[j+r+1] - NODES[j])
               for j, (a, b) in enumerate(zip(row, row[1:]))]
        basis = [a - x*b for a, b in zip([0] + basis, basis + [0])]
    return p


def wave():
    """H coefficients keyed by (source i, harmonic k, u power r)."""
    coeff = {}
    for i in range(6):
        p = interpolate((-1 if mask & (1 << i) else 1) / u
                        for mask, u in zip(MASKS, NODES))
        for r, value in enumerate(p):
            for k in range(2, 8):
                coeff[i, k, r] = value * (r+k+1) * comb(r+k, k) / 6
    return coeff


def projected(coeff, angle):
    """Insert the azimuth in units of pi/6. Keep the radial power k."""
    terms = {}
    for (i, k, r), value in coeff.items():
        for component, factor in enumerate(COS[k*(angle-2*i) % 12]):
            if factor:
                key = (component, k, r)
                terms[key] = terms.get(key, 0) + factor * value / 2
    return terms


def integral(terms, u):
    """Expand the full integrand in s along (u*s, (1-s)*exp(i theta))."""
    poly = [[F(0)] * 63 for _ in range(2)]
    powers = [u**(r+1) for r in range(56)]  # includes du = U ds
    for (component, k, r), h in terms.items():
        if h:
            value = h * powers[r]
            for j in range(k+1):
                poly[component][r+j] += (-1)**j * comb(k, j) * value
    return tuple(sum(c/(d+1) for d, c in enumerate(row)) for row in poly)


def rays(coeff):
    order = np.zeros((62, 62), dtype=bool)
    training, withheld = Counter(), Counter()
    pairs = {9, 18, 36}
    complements = {63 ^ mask for mask in pairs}
    for angle in range(12):
        terms = projected(coeff, angle)
        for j, (mask, u) in enumerate(zip(MASKS, NODES)):
            if angle % 2 and mask not in pairs | complements:
                continue
            result = integral(terms, u)
            if angle % 2:
                expected = F(-1 if mask in pairs else 1, 3)
                withheld[str(result[0])] += 1
            else:
                i = angle // 2
                expected = -1 if mask & (1 << i) else 1
                training[str(result[0])] += 1
                order[i, 6+j] = result[0] < 0
            if result != (expected, 0):
                raise AssertionError((angle, mask, result, expected))
    assert sum(training.values()) == 336 and sum(withheld.values()) == 36
    print("Training", dict(training), "withheld", dict(withheld))
    return order


def budget(coeff):
    # Each complex monomial gives one transverse gradient of norm at most
    # k |z|^(k-1). Add that bound to the one for its u derivative.
    M = L = F(0)
    for (_, k, r), h in coeff.items():
        M += abs(h) * 12**(r+k)
        L += abs(h) * (r+k) * 12**(r+k-1)
    M, L = max(M, 1), max(L, 1)
    a = min(F(1, 16)/M, F(1, 54)/L**2)
    b = min(a/1000, F(1, 100), F(1, 5700))
    assert a*M <= F(1, 16) and 27*a*a*L*L/4 <= a/8
    assert (20 + 2*a*M + 6*a*L)*b < a/20

    def lg(q):
        return log10(q.numerator) - log10(q.denominator)

    lv = log10(pi**2/2) + 4*lg(b)
    lrho = log10(log(62/0.05)/0.25) - lv
    # Certify an upward-rounded power of ten even without float log accuracy.
    # log(1240) < 8 and pi > 3 give rho_min < 64/(9*b^4).
    exponent = int(lrho) + 1
    assert 9*b**4 * 10**exponent >= 64
    for name, value in zip(("M", "L", "a", "b", "v*", "rho_suff"),
                           (lg(M), lg(L), lg(a), lg(b), lv, lrho)):
        print(f"log10 {name} = {value:.9f}")
    print(f"Sufficient intensity 10^{exponent}")


def detects(order):
    """Input is the strict transitive order only, with earlier events in rows."""
    # Distinct requested masks need distinct witnesses. Each chosen anchor
    # must have at least 5+10+10+5 successors among those witnesses.
    candidates = np.flatnonzero(order.sum(axis=1) >= 30)
    for choice in combinations(candidates, 6):
        anchors = list(choice)
        rows = order[anchors, :]
        if rows[:, anchors].any():
            continue
        profiles = (1 << np.arange(6)) @ rows
        if set(MASKS).issubset(profiles):
            return True
    return False


def losses(order):
    rng = np.random.default_rng(29122026)
    found, incomplete = 0, []
    for trial in range(1, 1025):
        low = rng.poisson(2.5, 62)
        high = rng.poisson(7.5, 62)
        # One event per occupied ball. All choices have the same cross-order.
        occupied = np.flatnonzero(low + high)
        names = rng.permutation(occupied)
        hit = detects(order[np.ix_(names, names)])
        assert hit == (len(names) == 62), trial
        found += hit
        if len(names) < 62:
            incomplete.append((trial, sorted(set(range(62)) - set(names))))
    print("Complete coverage probability", (1 - exp(-10))**62)
    print("Detections", found, "incomplete (trial, absent events)", incomplete)
    assert found >= 1000
    for j in range(6, 62):
        keep = np.arange(62) != j
        assert not detects(order[np.ix_(keep, keep)]), j
    print("Single-query deletions: 0/56")


def chronology(points, conformal=False):
    delta = points[None, :, :] - points[:, None, :]
    dt = delta[:, :, 0]
    interval = (delta[:, :, 1:]**2).sum(axis=2) - dt**2
    if conformal:
        # Every tangent cone is unchanged. Certify the same signs at launch
        # with the exact factor, clearing the positive denominator 10^8.
        interval *= (10000 + points[:, 0:1]**2)**2
    return (dt > 0) & (interval < 0)


def controls():
    rng = np.random.default_rng(29122027)
    sizes, flat, gated = [], 0, 0
    for _ in range(32):
        points = rng.integers(-100, 101, size=(80, 4), dtype=np.int64)
        original = chronology(points)
        flat += detects(original)
        keep = ~((points[:, 1] < 0) & (points[:, 2] % 2 == 1))
        changed = chronology(points[keep], conformal=True)
        assert np.array_equal(changed, original[np.ix_(keep, keep)])
        sizes.append(len(changed))
        gated += detects(changed)
    print("Flat and gated detections", flat, gated, "retained", sum(sizes),
          "range", min(sizes), max(sizes))
    assert flat == gated == 0
    tree = np.zeros((63, 63), dtype=bool)
    for node in range(1, 63):
        step = node
        while step:
            step = (step-1)//2
            tree[step, node] = True
    complete = np.zeros((62, 62), dtype=bool)
    complete[:6, 6:] = True
    for example in (tree, complete):
        names = (17*np.arange(len(example)) + 3) % len(example)
        assert not detects(example[np.ix_(names, names)])
    print("Tree and complete two-layer order: neither detected")


def graphs():
    radii = (1, 3, 8, 12)
    for width, height in ((64, 64), (8, 512)):
        def neighbours(x, y):
            return (((x+1) % width, y), ((x-1) % width, y),
                    (x, (y+1) % height), (x, (y-1) % height))

        origin = (0, 0)
        dist = {origin: 0}
        queue = deque([origin])
        while queue:
            here = queue.popleft()
            for there in neighbours(*here):
                if there not in dist:
                    dist[there] = dist[here] + 1
                    queue.append(there)
        assert len(dist) == 4096
        sizes = [sum(d <= r for d in dist.values()) for r in radii]
        expected = [1 + 2*r*(r+1) if 2*r < width
                    else width*(2*r+1) - width**2//2 for r in radii]
        assert sizes == expected
        pulse = origin
        returns = []
        for tick in range(1, 9):
            pulse = neighbours(*pulse)[0]
            if pulse == origin:
                returns.append(tick)
        assert returns == ([8] if width == 8 else [])
        print((width, height), "balls", sizes, "return ticks", returns)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to keep test assertions enabled")
    coeff = wave()
    order = rays(coeff)
    budget(coeff)
    losses(order)
    controls()
    graphs()
