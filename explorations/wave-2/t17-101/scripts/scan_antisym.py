"""Antisymmetric multiplets of SL(n,C) with V = (2,1) + 5 + singlets: exact integer search
for anomaly-free sets with three families.  Also recovers Georgi's SU(11) set.
Run:  python scan_antisym.py     (a few seconds)
"""
from itertools import product
from math import comb, factorial


def cubic(n, r):
    if not 0 < r < n - 0 or n - r - 1 < 0:
        return 0
    return (n - 2 * r) * factorial(n - 3) // (factorial(n - r - 1) * factorial(r - 1))


def net(dim5, s):
    """Net (10, 5bar) in Lambda^s of 5 + (dim5 - 5) singlets."""
    c = lambda i: comb(dim5 - 5, i) if 0 <= i <= dim5 - 5 else 0
    return c(s - 2) - c(s - 3), c(s - 4) - c(s - 1)


def search(n, most, lorentz):
    """Net numbers c_r of Lambda^r with |c_r| <= most; negative means duals."""
    h = (n - 1) // 2
    vec = [(cubic(n, r),) + (net(n - 2, r - 1) if lorentz else net(n, r)) for r in range(1, h + 1)]
    dot = lambda c, v: tuple(sum(x * y[i] for x, y in zip(c, v)) for i in range(3))
    k, left, out = h // 2, {}, []
    rng = range(-most, most + 1)
    for c in product(rng, repeat=k):
        left.setdefault(dot(c, vec), []).append(c)
    for c in product(rng, repeat=h - k):
        t = dot(c, vec[k:])
        out += [l + c for l in left.get((-t[0], 3 - t[1], 3 - t[2]), [])]
    return sorted(out, key=lambda c: sum(map(abs, c)))


print('compact SU(n), no repeats:', {n: search(n, 1, False)[:2] for n in range(5, 12)})
print('SL(n,C), no repeats, n = 7 to 26:', {n: s for n in range(7, 27) if (s := search(n, 1, True))})
print('SL(n,C), at most two copies, n = 7 to 18:', {n: s for n in range(7, 19) if (s := search(n, 2, True))})
