"""Decisive checks for T17-101 and T17-102.  Exact integers and fractions.  About a second.
Letters match PROOF.md.  Run:  python verify.py"""
import random
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr, product
from math import comb, factorial
from core import *

random.seed(7)
bad = 0


def check(label, ok):
    global bad
    bad += not ok
    print(('PASS ' if ok else 'FAIL ') + label)


# ---------------------------------------------------------------- building blocks
N1 = k('1', 1, 0)
DW = k('1', 2, 0)                                     # weak doublet, no hypercharge
R2 = add(k('1', 1, 3), k('1', 1, -3))                 # Pati-Salam SU(2)_R doublet
P4 = add(k('3', 1, 1), k('1', 1, -3))                 # Pati-Salam SU(4) quartet
F5 = add(k('3', 1, -2), k('1', 2, 3))                 # SU(5) five
F16 = add(FAMILY, N1)
SIX = add(k('3', 1, -2), k('3b', 1, 2))
TEN = add(SIX, k('1', 2, 3), k('1', 2, -3))
SIGNED = lambda n, x: scale(n, x) if n >= 0 else scale(-n, dual(x))


def index3(n, r):
    """Cubic coefficient of Lambda^r of SL(n), vector = 1."""
    if not 0 < r < n:
        return 0
    x, y = (n - 2 * r) * factorial(n - 3), factorial(n - r - 1) * factorial(r - 1)
    return x // y if n - r - 1 >= 0 and x % y == 0 else F(x, y)


def wedge(V, rmax):
    out = [ONE] + [{} for _ in range(rmax)]
    for wt, m in V.items():
        for _ in range(m):
            for r in range(rmax, 0, -1):
                out[r] = add(out[r], mul(out[r - 1], {wt: 1}))
    return out


def rank2(V, al, be, ga, de=0):
    """Cubic coefficient and family number for al L2 + be S2 + ga V + de V x V-bar."""
    n, vv = dim(V), mul(V, conj(V))
    m = add(real(add(SIGNED(al, alt2(V)), SIGNED(be, sym2(V)), SIGNED(ga, V))), SIGNED(de, vv))
    return al * (n - 4) + be * (n + 4) + ga + de * n, families(m)


print('A. One family and the product formula')
prod = ONE
for wt in [w for w in TEN if w in k('3', 1, -2) or w in k('1', 2, 3)]:
    prod = mul(prod, {wt: 1, ZERO: -1})
shift = {tuple(-i // 2 for i in map(sum, zip(*[w for w in TEN if w in k('3', 1, -2) or w in k('1', 2, 3)]))): 1}
check('F - F* is the product over five weights of the 10', mul(prod, shift) in (E, scale(-1, E)))

print('B. SO(14,C): one complex half-spinor plus its conjugate')
VS = {'10 + (2,1)(1,2), the usual one': (add(TEN, irr(2, 2, '1', 1, 0)), 2),
      '10 + 2(2,1)': (add(TEN, scale(2, LA)), 1),
      '10 + (2,1) x weak doublet': (add(TEN, mul(LA, DW)), 1),
      '10 + (2,1) with charges +1/2, -1/2': (add(TEN, mul(LA, R2)), 1),
      '10 + (2,1) with charges +1/6, -1/6': (add(TEN, mul(LA, add(k('1', 1, 1), k('1', 1, -1)))), 1),
      '6 + (2,1) x weak + (1,2) x (charges +-1/2)': (add(SIX, mul(LA, DW), mul(LB, R2)), 1)}
for name, (V, want) in VS.items():
    got = [families(real(s)) for s in spinors(V)]
    check(f'{name}: families {got}', sorted(got) == [-want, want] and dim(V) == 14)
broken = add(SIX, mul(LA, DW), mul(LB, add(k('1', 1, 2), k('1', 1, -2))))
check('planted failure (one charge changed) is rejected', families(real(spinors(broken)[0])) is None)

print('C. SO(14,C): every 8-dimensional complement of the colour 6')


def blocks():
    st = lambda d: range(-(d - 1), d, 2)
    for ja, jb, jw in product(range(1, 9), repeat=3):
        for y in range(0, 13):
            d = ja * jb * jw
            real_type = y == 0 and (ja + jb + jw - 3) % 2 == 0
            size = d if real_type else 2 * d
            if size > 8:
                continue
            ws = [(a, b, w, y) for a in st(ja) for b in st(jb) for w in st(jw)]
            if not real_type:
                ws += [tuple(-i for i in w) for w in ws]
            if (0, 0, 0, 0) not in ws:
                yield size, (ja, jb, jw, y), ws


def quartic(ws, pt):
    todo, val = Counter(ws), F(1)
    for w in sorted(ws):
        while todo[w] > 0:
            val *= sum(i * x for i, x in zip(w, pt))
            todo[w] -= 1
            todo[tuple(-i for i in w)] -= 1
    return val


B8, good, count = sorted(blocks()), [], 0
pts = [tuple(F(random.randint(-30, 30), random.randint(1, 7)) for _ in range(4)) for _ in range(6)]


def fill(start, left, chosen):
    if left == 0:
        yield chosen
    for i in range(start, len(B8)):
        if B8[i][0] > left:
            break
        yield from fill(i, left - B8[i][0], chosen + [B8[i]])


for ch in fill(0, 8, []):
    if not any(c[1][2] > 1 for c in ch) or not any(c[1][0] > 1 or c[1][1] > 1 for c in ch):
        continue
    count += 1
    ws = [w for c in ch for w in c[2]]
    rows = []
    for a, b, w, y in pts:
        rows.append((quartic(ws, (a, b, w, y)), quartic(ws, (b, a, w, y)),
                     (a * a - b * b) * (w * w - 9 * y * y)))
    ok = False                                        # solve c1 p + c2 p' = target
    for i in range(1, len(rows)):
        det = rows[0][0] * rows[i][1] - rows[0][1] * rows[i][0]
        if det:
            c1 = (rows[0][2] * rows[i][1] - rows[0][1] * rows[i][2]) / det
            c2 = (rows[0][0] * rows[i][2] - rows[0][2] * rows[i][0]) / det
            ok = all(c1 * r[0] + c2 * r[1] == r[2] for r in rows)
            break
    else:                                             # p and p' proportional
        ok = all(r[0] * rows[0][2] == rows[0][0] * r[2] for r in rows) and rows[0][0] != 0
    if ok:
        good.append(tuple(sorted(c[1] for c in ch)))
shape = Counter()
for g in good:
    if any(c[:3] == (2, 2, 1) for c in g): shape['usual'] += 1
    elif (1, 1, 2, 3) in g: shape['10 + (Lorentz doublet, tau)'] += 1
    else: shape['left-right'] += 1
print(f'   {count} candidates with charges up to 2; {len(good)} pass: {dict(shape)}')
check('only the listed embeddings pass (1 usual, 2 x 14, 2 left-right)',
      dict(shape) == {'usual': 1, '10 + (Lorentz doublet, tau)': 28, 'left-right': 2})

print('D. SO(14,C): irreducible multiplets, the left-right embedding')


def rank(rows):
    rows, r = [list(x) for x in rows], 0
    for c in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(r + 1, len(rows)):
            f = rows[i][c] / rows[r][c]
            rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


rows = []
for _ in range(200):
    x1, x2, x3, a, b = (F(random.randint(-9, 9) * random.choice((1, 3, 10))) for _ in range(5))
    q, w = -(x1 + x2 + x3), b
    col = [abs(x1), abs(x2), abs(x3)]
    s = sorted(col + [abs(a + w) / 2, abs(a - w) / 2, abs(b + q) / 2, abs(b - q) / 2], reverse=True)
    t = sorted(col + [abs(b + w) / 2, abs(b - w) / 2, abs(a + q) / 2, abs(a - q) / 2], reverse=True)
    rows.append([i - j for i, j in zip(s, t)])
check('the sorted-weight differences span all 7 dimensions, so A = B', rank(rows) == 7)

print('E. E6(C)')
t27 = add(mul(LA, dual(add(k('3', 1, 1), k('1', 2, -3), k('1', 1, 3)))),
          alt2(add(k('3', 1, 1), k('1', 2, -3), k('1', 1, 3))))
check('27 of E6 under SL(2) x SL(6)', dim(t27) == 27)


def power(ws, pt, r):
    return sum(m * sum(i * x for i, x in zip(w, pt)) ** r for w, m in ws.items())


ok = True
for _ in range(20):
    al, be = F(random.randint(-9, 9), 3), F(random.randint(-9, 9), 5)
    ts = [F(random.randint(-9, 9)) for _ in range(2)]
    ts.append(-sum(ts))
    w, a, b = (F(random.randint(1, 9)) for _ in range(3))
    six = [t + al for t in ts] + [w + be, -w + be, -(3 * al + 2 * be)]
    p = lambda r: sum(x ** r for x in six)
    I = lambda s, r: sum((-x + e * s) ** r for x in six for e in (1, -1)) + sum(
        (six[i] + six[j]) ** r for i in range(6) for j in range(i))
    ok &= I(a, 5) == 10 * p(2) * p(3) - 12 * p(5) - 20 * a * a * p(3)
    ok &= I(a, 2) == 6 * p(2) + 12 * a * a
    ok &= I(a, 5) * I(b, 2) - I(b, 5) * I(a, 2) == 144 * (a * a - b * b) * (p(5) - F(5, 3) * p(2) * p(3))
check('quintic and quadratic of the 27, and their degree-7 combination', ok)
ts = [F(1), F(2), F(-3)]
six = ts + [0, 0, 0]
p = lambda r: sum(x ** r for x in six)
check('on colour alone that combination is not zero, but a family needs zero',
      p(5) - F(5, 3) * p(2) * p(3) != 0)
spins = lambda x: [sum(m for w, m in x.items() if w[0] == s) for s in (0, 1, 2)]
six = add(LA, scale(4, N1))                           # the second A1 inside SL(6)
e78 = add(irr(3, 1, '1', 1, 0), sub(mul(six, six), N1), mul(LA, wedge(six, 3)[3]))
z, h1, h2 = spins(e78)
check('diagonal A1 + A1: 78 has 22 singlets, 16 doublets, 8 triplets', (z - h2, h1, h2) == (22, 16, 8))

print('F. SL(n,C), rank at most two: explicit sets')
V12 = add(mul(LA, DW), mul(LB, R2), P4)
V20 = add(V12, scale(2, P4))
SETS = [('SL(12,C): 6 L2 + 3 S2*', V12, (6, -3, 0), 3),
        ('SL(12,C): 2 L2 + S2*', V12, (2, -1, 0), 1),
        ('SL(12,C): L2* + 2 S2 + 2 (V x V-bar)*, no multiplet three times', V12, (-1, 2, 0, -2), 3),
        ('SL(20,C): 3 L2 + 2 S2*', V20, (3, -2, 0), 3),
        ('SL(20,C): L2 + 16 V*', V20, (1, 0, -16), 3),
        ('SL(21,C): L2 + 17 V*', add(scale(3, LA), FAMILY), (1, 0, -17), 3),
        ('SL(22,C): L2 + 18 V*', add(scale(3, LA), F16), (1, 0, -18), 3)]
for name, V, c, want in SETS:
    check(f'{name}: cubic sum and families {rank2(V, *c)}', rank2(V, *c) == (0, want))
wrong = add(mul(LA, DW), mul(LB, add(k('1', 1, 2), k('1', 1, -2))), P4)
check('planted failure: one charge changed', rank2(wrong, 6, -3, 0)[1] is None)
check('planted failure: one multiplet missing', rank2(V12, 5, -3, 0) != (0, 3))

VR = add(mul(LA, F16), mul(LB, dual(F16)))            # a real representation, for SL(64,R)
m = add(alt2(VR), SIGNED(-60, VR))
check('SL(64,R): L2 + 60 V* is anomaly-free with 60 families, a multiple of 4', families(m) == -60)
VU = add(mul(LA, F16), mul(LB, F16))                  # V* = conjugate of V, for SU(32,32)
check('SU(32,32): 0 families for V, L2 and S2', {families(real(x)) for x in (VU, alt2(VU), sym2(VU))} == {0})

print('G. SL(n,C), higher rank antisymmetric multiplets, SU(5) unbroken')
for name, V, c, want in [('SL(7,C): V + L2* + L3', add(LA, F5), (1, -1, 1), 1),
                         ('SL(16,C): V + L2 + L3 + L4 + 2 L5* + L6', add(LA, F5, scale(9, N1)), (1, 1, 1, 1, -2, 1), 3)]:
    L = wedge(V, len(c))
    cub = sum(x * index3(dim(V), r) for r, x in enumerate(c, 1))
    m = add(*[real(SIGNED(x, L[r])) for r, x in enumerate(c, 1)])
    check(f'{name}: cubic sum {cub}, families {families(m)}', cub == 0 and families(m) == want)

print('H. No set with at most two copies of each: the counting bound')
best, hits = 0, []
for al, be, ga in product(range(-2, 3), repeat=3):
    for n in range(7, 400):
        if al * (n - 4) + be * (n + 4) + ga == 0 and (al, be, ga) != (0, 0, 0):
            hits.append((n, al, be, ga))
            top = max(abs(al + be) * s * (n - 2 * s) + abs(ga) * s for s in range(1, n // 2 + 1))
            best = max(best, top)
print('   n that can cancel:', sorted({h[0] for h in hits}), ' most spin-1/2 states:', best, ' needed: 45')
check('bound below 45', best == 32)

print('I. Reproducing published compact results')
sig = k('1', 1, -3)
C6 = k('3', 1, 1)


def compact(V, al, be, ga=0):
    d = excess(add(SIGNED(al, alt2(V)), SIGNED(be, sym2(V)), SIGNED(ga, V)))
    n = dim(V)
    m = next((x for x in range(-6, 7) if d == scale(x, E)), None)
    return al * (n - 4) + be * (n + 4) + ga, m


check('SU(5), 3(10 + 5bar)', compact(F5, 3, 0, -3) == (0, 3))
check('SU(12), 6 L2 + 3 S2* (2611.24671)', compact(add(scale(2, C6), dual(C6), DW, sig), 6, -3) == (0, 3))
check('SU(20), 3 L2 + 2 S2* (2611.24671)', compact(add(scale(4, C6), dual(C6), DW, scale(3, sig)), 3, -2) == (0, 3))
L = wedge(add(F5, scale(6, N1)), 4)
d = excess(add(L[4], dual(L[3]), dual(L[2]), dual(L[1])))
check('SU(11), [4] + [8] + [9] + [10] gives three (Georgi)', d == scale(3, E)
      and index3(11, 4) - index3(11, 3) - index3(11, 2) - index3(11, 1) == 0)

print('\nALL PASS' if not bad else f'\n{bad} FAILED')
raise SystemExit(bool(bad))
