"""Exact labelled order, conditional errors and independent wave sanity checks."""

from itertools import product
from fractions import Fraction as F
from collections import Counter
import math
import mpmath as mp

vertices = [v for v in product((1, -1), repeat=3) if math.prod(v) == 1]
zero = (0, 0, 0)
L = 10000


def norm(x):
    return sum(u * u for u in x)


def dist(x, y):
    return norm([a - b for a, b in zip(x, y)])


def sign(z):
    return (z > 0) - (z < 0)


def interval(P, Q):
    # Points represented by scaled position, signed square of scaled time.
    # sign(|dx|^2 - (dt)^2) = sign(D + 2 sign(pq) sqrt(|pq|)).
    x, p = P
    y, q = Q
    D = dist(x, y) - abs(p) - abs(q)
    if D * p * q >= 0:
        return sign(D) or sign(p * q)
    return sign(D) * sign(D * D - 4 * abs(p * q))


def geometry(m=1, b=2):
    pts = [(tuple(L * t for t in v), 0) for v in vertices + [zero]]
    rows = []
    for s, mask in product((-1, 1), range(32)):
        if mask.bit_count() not in ([2, 3] if s < 0 else [2, 3, 4]):
            continue
        x = tuple(
            b * sum(v[j] for i, v in enumerate(vertices) if (mask >> i) & 1)
            for j in range(3)
        )
        if mask == 15:
            r = F(4)
        else:
            r = norm(x) + (1 if mask & 16 else (-F(1, 2) if b == 2 else -1))
        assert r > 0 and int(r * L * L) == r * L * L
        for h in range(m):
            pts.append(((L * x[0] + h, L * x[1], L * x[2]), s * int(r * L * L)))
            rows.append((s, mask))
    assert len(set(pts)) == len(pts) == 45 * m + 5
    rel = [set() for _ in pts]
    nulls = 0
    for i, p in enumerate(pts):
        for j, q in enumerate(pts[:i]):
            S = interval(p, q)
            if S == 0:
                nulls += 1
            if S < 0:
                assert p[1] != q[1]
                if p[1] < q[1]:
                    rel[i].add(j)
                else:
                    rel[j].add(i)

    def check():
        assert all(
            i not in nxt and all(rel[j] <= nxt for j in nxt)
            for i, nxt in enumerate(rel)
        )
        return sum(map(len, rel))

    pre = check()
    errors = []
    margins = []
    for w, (s, mask) in enumerate(rows, 5):
        for i in range(5):
            margins.append(F(abs(dist(pts[i][0], pts[w][0]) - abs(pts[w][1])), L * L))
            yes = i in rel[w] if s < 0 else w in rel[i]
            if yes != bool(mask & (1 << i)):
                errors.append((i, w))
    assert min(margins) > 0
    assert errors == [(4, w) for w, (s, mask) in enumerate(rows, 5) if mask == 15]
    assert len(errors) == m
    for i, w in errors:
        assert w in rel[i] and not any(w in rel[k] for k in rel[i])
        rel[i].remove(w)
    post = check()
    same = [
        (i, j)
        for i in range(5, len(rel))
        for j in rel[i]
        if j >= 5 and rows[i - 5][0] == rows[j - 5][0]
    ]
    print(
        f"{b=} {m=} events={len(pts)} queries={len(margins)} min_margin={min(margins)} errors={errors} null_pairs={nulls} transitive_counts={pre}->{post} comparable_same_side={len(same)}"
    )
    if m == 1 and b == 2:
        assert min(margins) == F(1, 2)
        assert min(p[1] for p in pts if p[1] > 4 * L * L) == F(23, 2) * L * L
        assert same and post != 620
        print(
            "matched partial, but witness rows",
            [(rows[i - 5], rows[j - 5]) for i, j in same[:2]],
            "are ordered",
        )
    return pts


geometry()
geometry(6)
geometry(1, 3)
geometry(6, 3)


def hidden(delta, m):
    goal = [1, 1, 1, 1, 0]
    histories = [Counter() for j in goal]
    accept = F(0)
    for z in range(6):
        pr = (1 - delta) ** z * (delta if z < 5 else 1)
        x = tuple(-2 * t for t in vertices[z]) if z < 4 else zero
        r = F(23, 2) if z < 4 else 4
        truth = [int(dist(v, x) < r) for v in vertices + [zero]]
        answers = goal if z < 5 else truth
        assert [i for i in range(5) if answers[i] != truth[i]] == ([z] if z < 5 else [])
        if answers == goal:
            accept += pr
        for i in range(5):
            past = tuple(zip(truth[:i], answers[:i]))
            histories[i][past, answers[i] != truth[i]] += pr
    cond = [
        H[p, True] / (H[p, False] + H[p, True])
        for H in histories
        for p in {x[0] for x in H}
    ]
    assert max(cond) == delta
    assert accept == 1 - (1 - delta) ** 5 and accept**m > delta**m
    print(
        "max conditional error given past truths and reports",
        max(cond),
        "m",
        m,
        "accept",
        float(accept**m),
        "delta^m",
        float(delta**m),
    )


hidden(F(1, 100), 6)
hidden(F(1, 5), 2)

mp.mp.dps = 60
for a in map(mp.mpf, ["1e-8", ".01", ".4999"]):
    # W=M=1. Endpoint Dirichlet actions from y'' = +/- a T^2 y.
    worst = 0
    grid = [(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1), ("0.6", "0.8")]
    for x, y, dt in product(grid, grid, ["1e-3", ".3", "1"]):
        t = mp.mpf(dt)
        z = mp.sqrt(a) * t
        diff = mp.mpf(0)
        for u, v, c, s in zip(x, y, [mp.cosh, mp.cos], [mp.sinh, mp.sin]):
            u, v = mp.mpf(u), mp.mpf(v)
            diff += z * ((u * u + v * v) * c(z) - 2 * u * v) / s(z) - (u - v) ** 2
        worst = max(worst, abs(diff) / (2 * a * t * t))
    eps = 2 * a
    R = mp.mpf(2)

    def shell(r):
        return 8 * mp.pi * r * r * (mp.sqrt(r * r + eps) - mp.sqrt(max(0, r * r - eps)))

    def volume():
        return mp.quad(shell, [0, mp.sqrt(eps), R])

    vol = volume()
    with mp.workdps(90):
        err = abs(volume() - vol)
    bound = 8 * mp.pi * R**2 * eps + 8 * mp.sqrt(2) * mp.pi * eps**2 / 3
    print(
        "a",
        a,
        "worst action fraction",
        mp.nstr(worst, 12),
        "near-null exact/bound",
        mp.nstr(vol / bound, 12),
        "60/90 dps abs diff",
        mp.nstr(err, 4),
    )
    assert worst <= 1 and vol <= bound and err < mp.mpf("1e-48")
