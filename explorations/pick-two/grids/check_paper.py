"""Does the construction give back what the paper states?"""
import itertools, math
from grids import *
mv = lambda a, *l: tuple(sum(c) for c in zip(a, *l))
neg = lambda l: tuple(-c for c in l)
xp, xm, yp, ym, zp, zm = LINKS[:6]
O = (0, 0, 0, 0); X = (0, 1)
F = [a for a in itertools.product(range(-8, 9), repeat=4) if sum(a) % 2 == 0]
# Rule 2 and Rule 3 (paths on F left, on F' right), for every shared vertex in the box
sh = [a for a in F if shared(a, X)]
for a in sh:
    b = cross(a, X)
    assert cross(mv(a, xp, xp), X) == mv(b, xp)
    assert cross(mv(a, xm), X) == mv(b, xm, xm)
    assert cross(mv(a, yp, neg(zp)), X) == mv(b, yp, neg(zp))
    assert cross(mv(a, ym, neg(zp)), X) == mv(b, ym, neg(zp))
    M = boost(X)
    assert tuple(sum(M[r][c] * b[c] for c in range(4)) for r in range(4)) == a
# conversely the rules from O reach every shared vertex in a smaller box (so "u=0 mod 4" is exact)
gens = [mv(xp, xp), xm, mv(yp, neg(zp)), mv(ym, neg(zp))]; gens += [neg(g) for g in gens]
seen, fr = {O}, [O]
while fr:
    fr = [q for p in fr for g in gens for q in [mv(p, g)] if q not in seen and max(map(abs, q)) <= 8 and not seen.add(q)]
assert {a for a in sh if max(map(abs, a)) <= 5} == {a for a in seen if max(map(abs, a)) <= 5}
print("Rules 2-4 reproduced; shared fraction of F:", sum(shared(a, X) for a in itertools.product(range(4), repeat=4) if sum(a) % 2 == 0) / 128)
print("grids in M1, M2 (paper: 7, 37):", ngrids(1), ngrids(2), "| rapidity", math.acosh(5/4), "= ln2", math.log(2))
# "maximal number of steps along light-like edges ... is just two" (paper p.21), forward in time
worst = 0; worst_u = 0
for a in itertools.product(range(4), repeat=4):
    if sum(a) % 2: continue
    for und in (0, 1):
        k, layer = 0, {a}
        steps = LINKS[:6] + ([neg(l) for l in LINKS[:6]] if und else [])
        while not any(shared(b, X) for b in layer):
            layer = {mv(b, l) for b in layer for l in steps}; k += 1
        if und: worst_u = max(worst_u, k)
        else: worst = max(worst, k)
print("worst light-like steps to a shared vertex: forward", worst, "(paper: two); either way", worst_u)
# ten light directions for two interlaced grids (paper p.21)
def null_dirs(M):
    out = set()
    for l in LINKS[:6]:
        v = [sum(M[r][c] * l[c] for c in range(4)) for r in range(4)]
        out.add(tuple(c / v[3] for c in v[:3]))
    return out
I = [[Fr(int(r == c)) for c in range(4)] for r in range(4)]
print("light directions of two interlaced grids (paper: ten):", len(null_dirs(I) | null_dirs(boost(X))))
c = 299792458; LP = 1.616255e-35
for name, s in (("metre", 1 / LP), ("parsec", 3.0857e16 / LP), ("angstrom", 1e-10 / LP)):
    print("Theorem 3.3 bound for one", name, c * 150 * (math.log2(s) + 6) / s, "m/s")
# exclusive events: within how many undirected steps of any event is there one on no other grid?
excl = lambda a: not any(shared(a, d) for d in DIRS)
w = 0
for a in itertools.product(range(4), repeat=4):
    if sum(a) % 2: continue
    k, layer = 0, {a}
    while not any(excl(b) for b in layer):
        layer = {mv(b, l) for b in layer for l in LINKS + [neg(x) for x in LINKS]}; k += 1
    w = max(w, k)
print("steps to an event lying on this grid only: at most", w)
