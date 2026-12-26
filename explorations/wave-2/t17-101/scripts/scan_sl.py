"""Exact search: every V of SL(n,C) with n <= NMAX, with any Lorentz content.

Matter: any whole numbers of V, Lambda^2 V, S^2 V, V x V-bar and their duals, so no limit
on copies.  With p = al+be, q = al-be and net number de of V x V-bar, the cubic condition
fixes the number of V, and the unpaired part is linear in (p, q, de).  So each V needs
only a small exact linear solve.

Stage 1 ignores hypercharge.  Stage 2 puts hypercharges on the survivors, in steps of
1/6 up to YMAX/6, with zero trace.
Run:  python scan_sl.py [NMAX] [YMAX] [-v]   (defaults 11 and 6; NMAX = 12 takes 90 seconds)
"""
import sys
from fractions import Fraction
from itertools import combinations_with_replacement as cwr, product
from core import *

ARGS = [int(x) for x in sys.argv[1:] if x.isdigit()]
NMAX, YMAX = (ARGS + [11, 6][len(ARGS):])[:2]
TARGET3 = scale(3, CLEAN)


def su3(p, q):
    """Weights of an SU(3) multiplet for the few needed here."""
    c3, c3b = {w: 1 for w in COL['3']}, {w: 1 for w in COL['3b']}
    m2 = lambda x, y: _m(x, y)
    if (p, q) == (0, 0): return {(0, 0): 1}
    if (p, q) == (1, 0): return c3
    if (p, q) == (0, 1): return c3b
    if (p, q) == (1, 1): return _s(m2(c3, c3b), {(0, 0): 1})
    if (p, q) == (2, 0): return _s(m2(c3, c3), c3b)
    if (p, q) == (0, 2): return _s(m2(c3b, c3b), c3)
    if (p, q) == (3, 0): return _s(m2(su3(2, 0), c3), su3(1, 1))
    if (p, q) == (0, 3): return {(-a, -b): v for (a, b), v in su3(3, 0).items()}


def _m(x, y):
    o = Counter()
    for (a, b), v in x.items():
        for (c, d), u in y.items():
            o[a + c, b + d] += v * u
    return dict(o)


def _s(x, y):
    o = Counter(x)
    o.subtract(y)
    return {k: v for k, v in o.items() if v}


COLOURS = {c: su3(*c) for c in [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (3, 0), (0, 3)]}


def piece(lor, col, weak, y):
    ja, jb = lor
    st = lambda d: range(-(d - 1), d, 2)
    return {(a, b, c[0], c[1], w, y): m for a in st(ja) for b in st(jb)
            for c, m in COLOURS[col].items() for w in st(weak)}


def basis(V):
    """The unpaired part as p*X + q*Y + de*Z with the cubic condition built in."""
    n, W = dim(V), conj(V)
    O = sub(V, dual(V))
    OO, SS = add(O, conj(O)), None
    v2 = sub(mul(V, V), dual(mul(V, V)))
    ps = sub(adams(V), dual(adams(V)))
    # al*L2 + be*S2 = (p V^2 - q psi2)/2;  copies of V = 4q - p n - de n
    X = add(v2, conj(v2), scale(-2 * n, OO))                   # times p/2
    Y = add(scale(-1, add(ps, conj(ps))), scale(8, OO))        # times q/2
    vv = mul(V, W)
    Z = add(scale(2, sub(vv, dual(vv))), scale(-2 * n, OO))    # times de/2
    return X, Y, Z


def solve(V, target):
    """Rational (p, q, de) with p X + q Y + de Z = 2 target, one solution plus nullity."""
    B = basis(V)
    keys = set().union(*B, target)
    rows = []
    for key in keys:
        r = [Fraction(b.get(key, 0)) for b in B] + [Fraction(2 * target.get(key, 0))]
        if any(r) and r not in rows:
            rows.append(r)
    r, piv = 0, []
    for c in range(3):
        i = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if i is None:
            continue
        rows[r], rows[i] = rows[i], rows[r]
        rows[r] = [x / rows[r][c] for x in rows[r]]
        for j in range(len(rows)):
            if j != r and rows[j][c]:
                rows[j] = [x - rows[j][c] * y for x, y in zip(rows[j], rows[r])]
        piv.append(c)
        r += 1
    if any(row[3] for row in rows[r:]):
        return None
    free = [c for c in range(3) if c not in piv]
    sol = [Fraction(0)] * 3
    for i, c in enumerate(piv):
        sol[c] = rows[i][3]
    return sol, {c: [rows[i][f] for f in free] for i, c in enumerate(piv)}, free


def small_integer_solutions(sol, dep, free, box=12):
    """Whole-number (p, q, de) with p = q mod 2 and free unknowns in a box."""
    out = []
    for vals in product(range(-box, box + 1), repeat=len(free)):
        x = list(sol)
        for f, v in zip(free, vals):
            x[f] = Fraction(v)
        for c, co in dep.items():
            x[c] = sol[c] - sum(a * v for a, v in zip(co, vals))
        if all(t.denominator == 1 for t in x) and (x[0] - x[1]) % 2 == 0:
            out.append(tuple(int(t) for t in x))
    return out


def shapes(nmax):
    """All V without hypercharge.  Each entry is (dimension, Lorentz, colour, weak)."""
    types = []
    for lor in product(range(1, nmax + 1), repeat=2):
        for col in COLOURS:
            for weak in range(1, nmax + 1):
                d = sum(COLOURS[col].values()) * weak * lor[0] * lor[1]
                if d <= nmax and (lor, col, weak) != ((1, 1), (0, 0), 1):
                    types.append((d, lor, col, weak))
    types.sort()

    def rec(start, left):
        yield ()
        for i in range(start, len(types)):
            if types[i][0] > left:
                break
            for rest in rec(i, left - types[i][0]):
                yield (types[i],) + rest
    for s in rec(0, nmax):
        used = sum(t[0] for t in s)
        if (any(t[1] != (1, 1) for t in s) and any(t[2] != (0, 0) for t in s)
                and any(t[3] > 1 for t in s)):
            for singles in range(nmax - used + 1):
                yield s, singles


def flat(x):
    return add(*[{w[:5] + (0,): v} for w, v in x.items()]) if x else {}


def main():
    tgt = flat(TARGET3)
    seen, live = 0, []
    for s, singles in shapes(NMAX):
        seen += 1
        V = add(*[piece(l, c, w, 0) for _, l, c, w in s], scale(singles, ONE))
        if solve(V, tgt):
            live.append((s, singles))
    for item in live:
        print('  survivor:', item) if '-v' in sys.argv else None
    print(f'stage 1: {seen} shapes with n <= {NMAX}, {len(live)} survive without hypercharge')
    found, tried = {}, 0
    for s, singles in live:
        items = list(s) + [(1, (1, 1), (0, 0), 1)] * singles
        groups = Counter(items)
        lists = [list(cwr(range(-YMAX, YMAX + 1), m)) for m in groups.values()]
        gs = list(groups)
        for ys in product(*lists):
            tr = sum(g[0] * sum(y) for g, y in zip(gs, ys))
            if tr or not any(any(y) for y in ys):
                continue
            tried += 1
            V = add(*[piece(g[1], g[2], g[3], y) for g, yy in zip(gs, ys) for y in yy])
            res = solve(V, TARGET3)
            if res:
                ints = small_integer_solutions(*res)
                if ints:
                    key = tuple(sorted((g[1], g[2], g[3], y) for g, yy in zip(gs, ys) for y in yy))
                    found[key] = (dim(V), len(ints), ints[:3])
    print(f'stage 2: {tried} hypercharge choices, {len(found)} three-family solutions')
    for key, val in sorted(found.items(), key=lambda t: t[1][0]):
        print('  n =', val[0], key, 'solutions (p,q,de):', val[2])


if __name__ == '__main__':
    main()
