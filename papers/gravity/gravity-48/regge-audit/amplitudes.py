from flint import fmpz_mpoly_ctx
from vertices import EH, prod, permutations, current
from collections import Counter, defaultdict
import itertools as it
from functools import lru_cache

# x=|k|^2, b=-t/4, E^2=1+x, D^2=b(x-b), m=1. z scaled by sqrt x
ctx = fmpz_mpoly_ctx.get(("x", "b", "E", "D", "i", "j", "k", "l", "R", "delta", "C"))
x, b, E, D, *zz = ctx.gens()
z = zz[:4]
R, delta, C = zz[4:]
one = x**0
zero = 0 * x


def reduce(f):
    out = defaultdict(int)
    from math import comb

    for m, v in f.terms():
        h, g, e, d, *rest = m
        for i in range(e // 2 + 1):
            for j in range(d // 2 + 1):
                out[h + i + j, g + d // 2 + d // 2 - j, e % 2, d % 2, *rest] += (
                    v * comb(e // 2, i) * comb(d // 2, j) * (-1) ** (d // 2 - j)
                )
    return ctx.from_dict(dict(out))


@lru_cache(None)
def dot(i, j):
    if i > j:
        return dot(j, i)
    if i == j:
        return -one if i >= 10 else zero
    a, c = i % 10, j % 10
    if a == c:
        return zero
    sign = lambda u: 1 if u < 2 else -1
    r = 1 if a % 2 == c % 2 else -1
    co = r * (x if a // 2 == c // 2 else x - 2 * b)
    si = r * (c // 2 - a // 2) * 2 * D
    if i >= 10:
        return sign(a) * sign(c) * (co - x - 1)
    t = 1 - z[a] ** 2
    u = 1 + z[a] ** 2
    w = 2 * z[a]
    if j >= 10:
        return sign(c) * (t * si + w * E * (co - x))
    T = 1 - z[c] ** 2
    U = 1 + z[c] ** 2
    W = 2 * z[c]
    return (
        t * T * co
        - u * U * x
        + (t * W - w * T) * si * E
        + w * W * ((x + 1) * co - x * x)
    )


def quartic():
    h = sum(
        int(v * 128) * prod(dot(i, j) for i, j in pairs) for pairs, v in EH(4).items()
    )
    tr4 = tr22 = zero
    for i, j, k, l in permutations(range(4)):
        tr4 += dot(i, j) * dot(j, k) * dot(k, l) * dot(l, i)
        tr22 += dot(i, j) ** 2 * dot(k, l) ** 2
    return reduce(
        (1 + R**2) * h - 2 * (C + 14 * R**2 + 8) * tr4 + (C + 11 * R**2 + 4) * tr22
    )


J = current()


def vertex(i, j, kind):
    # rank-two current represented as coeffs of symmetrised outer products, or () for eta
    A, B, Z, L = dot(i, j + 10), dot(j, i + 10), dot(i, j), dot(i + 10, j + 10)
    d = defaultdict(lambda: zero)
    ids = [i, j, i + 10, j + 10]
    if kind.startswith("nb") or kind in ["square", "mass", "massNB"]:
        # notebook g1,g2,g3 = 1,2,2 (or raw 1,2,1). scale to match GHH on shell
        factor = 1 if kind == "nbraw" else 2
        d[i + 10, i + 10] = d[j + 10, j + 10] = 2 * Z**2
        d[j, i + 10] = 4 * Z * A
        d[i, i + 10] = -4 * Z * B
        d[j, j + 10] = -4 * Z * A
        d[i, j + 10] = 4 * Z * B
        d[i, i] = 2 * factor * B**2
        d[j, j] = 2 * factor * A**2
        d[i, j] = -4 * factor * A * B
        if kind in ["square", "mass"]:
            d[i + 10, i + 10] -= Z**2
            d[j + 10, j + 10] -= Z**2
            d[i + 10, j + 10] = -2 * Z**2
        return d
    for m, v in J.terms():
        key = tuple(t for t, n in zip(ids, m[:4]) for _ in range(n))
        d[key] += int(v * 8) * prod(a**n for a, n in zip((A, B, Z, L), m[5:]))
    if kind == "G":
        d[i, j] += 8 * Z
        d[()] -= 2 * Z**2
    else:
        for k in d:
            d[k] *= R
        d[i, j] += 2 * (delta + 6 * R) * Z
        d[()] -= (delta + 5 * R) * Z**2
    return d


channels = [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]


def exchange(kind):
    nums = []
    dens = []
    for i, j, k, l in channels:
        M = int(kind in ["H", "mass", "massNB"])
        n = 2 + M
        q2 = 2 * (dot(i + 10, j + 10) - 1)

        def q(a):
            return dot(a, i + 10) + dot(a, j + 10)

        def P(a, c):
            return dot(a, c) + M * q(a) * q(c)

        def trace(a):
            return P(*a) if a else 4 + M * q2

        def pair(a, c):
            if not a and not c:
                return 4 + M * (2 * q2 + q2**2)
            if not a or not c:
                u, v = a or c
                return dot(u, v) + M * (2 + q2) * q(u) * q(v)
            u, v = a
            w, y = c
            return P(u, w) * P(v, y) + P(u, y) * P(v, w)  # twice

        s = zero
        for a, m in vertex(i, j, kind).items():
            for c, v in vertex(k, l, kind).items():
                s += (
                    m
                    * v
                    * (n * (1 if a and c else 2) * pair(a, c) - 2 * trace(a) * trace(c))
                )
        # overall 384 times amplitude. vertices scaled by 8, propagator 2/(q2+M)
        nums.append(reduce(s) * (6 // n))
        dens.append(q2 + M)
    return sum(f * prod(dens[:i] + dens[i + 1 :]) for i, f in enumerate(nums)), prod(
        dens
    )


def report(num, den, tag):
    assert not any(den.degrees()[2:])
    deg = den.degrees()[0] + 4
    counts = defaultdict(lambda: -100)
    high = defaultdict(int)
    for m, v in num.terms():
        X, B, e, d, *rest = m
        key = tuple(rest[:4])
        p = 2 * (X - deg) + d + e
        counts[key] = max(counts[key], p)
        if p > 4:
            high[m] = v
    print(
        tag,
        "terms",
        len(num),
        "den degree",
        deg - 4,
        "powers",
        Counter(int(v) / 2 for v in counts.values()),
        "zero",
        625 - len(counts),
    )
    print("high terms", len(high), "examples", list(high.items())[:3])
    return counts


def action():
    Q = quartic() * 3
    print("quartic", len(Q))
    g, dg = exchange("G")
    h, dh = exchange("H")
    print("exchanges", len(g), len(h))
    F = (Q * dg + g) * dh + h * dg
    den = dg * dh
    return Q, g, dg, h, dh, F


if __name__ == "__main__":
    Q, g, dg, h, dh, F = action()
    den = dg * dh
    report(F, den, "full")
    report(F.subs({"delta": 0}), den, "tuned")
    report(F.subs({"delta": 0, "R": 0, "C": 0}), den, "tuned equal")
    report(F.subs({"delta": 2, "R": 0, "C": 4}), den, "detuned equal")
    for kind in ["nb", "nbraw"]:
        v, d = exchange(kind)
        report((v - g), d, kind + " minus G")
        report((v + Q.subs({"R": 0, "C": 0}) * d), d, kind + " plus action quartic")
    import csv

    with open("powers.csv", "w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(
            [
                "h1",
                "h2",
                "h3",
                "h4",
                "generic",
                "beta1=beta3",
                "equal Planck beta1=beta3=0",
                "equal Planck beta1=1 beta3=0",
            ]
        )
        allcounts = [
            report(f, den, "CSV")
            for f in (
                F,
                F.subs({"delta": 0}),
                F.subs({"delta": 0, "R": 0, "C": 0}),
                F.subs({"delta": 2, "R": 0, "C": 4}),
            )
        ]
        assert (
            max(allcounts[1].values()) == 4
            and sum(v == 6 for v in allcounts[0].values()) == 12
        )
        for i, j, k, l in it.product(range(5), repeat=4):
            w.writerow(
                [2 - i, 2 - j, k - 2, l - 2]
                + [
                    int(cc[i, j, k, l]) / 2 if (i, j, k, l) in cc else "zero"
                    for cc in allcounts
                ]
            )
