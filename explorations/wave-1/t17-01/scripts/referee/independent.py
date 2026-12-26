"""Referee's own checks for T17-01, written before opening the author's proof.

Exact integer arithmetic on weights; nothing is imported from the author's scripts.
Torus coordinates (a,b,c1,c2,w,y): a,b are TWICE the spins under the two
halves of SL(2,C); c1,c2 the colour labels; w twice the weak isospin; y = 6Y.
"""
from collections import Counter
from itertools import product, combinations
from math import comb
import random
import numpy as np

COL = [(1, 0), (-1, 1), (0, -1)]
neg = lambda x: tuple(-t for t in x)
add = lambda x, z: tuple(s + t for s, t in zip(x, z))

def spinor_index(half):
    """chi(S+) - chi(S-) = prod(e^{x/2}-e^{-x/2}), exponents doubled to stay integral."""
    out = Counter({(0,) * 6: 1})
    for x in half:
        new = Counter()
        for k, v in out.items():
            new[add(k, x)] += v
            new[add(k, neg(x))] -= v
        out = Counter({k: v for k, v in new.items() if v})
    return Counter({tuple(t // 2 for t in k): v for k, v in out.items()}) if all(
        t % 2 == 0 for k in out for t in k) else out

four = [(1, 1, 0, 0, 0, 0), (1, -1, 0, 0, 0, 0)]
ten = [(0, 0, *c, 0, -2) for c in COL] + [(0, 0, 0, 0, s, 3) for s in (1, -1)]

def family():
    """16 - 16bar written out from the particle table (left-handed fields)."""
    f = Counter()
    def put(col, weak, y):
        for c in col:
            for w in weak:
                f[(*c, w, y)] += 1
                f[(*[-t for t in c], -w, -y)] -= 1
    anti = [neg(c) for c in COL]; one = [(0, 0)]
    put(COL, (1, -1), 1); put(anti, (0,), -4); put(anti, (0,), 2)
    put(one, (1, -1), -3); put(one, (0,), 6); put(one, (0,), 0)
    return Counter({k: v for k, v in f.items() if v})

def spin_parts(F):
    """Decompose in irreps of the two SL2's: {(2jL,2jR): gauge character}."""
    F = Counter(F); res = {}
    while True:
        F = Counter({k: v for k, v in F.items() if v})
        if not F: return res
        top = max(F, key=lambda k: (k[0] + k[1], k[0]))[:2]
        g = Counter({k[2:]: v for k, v in F.items() if k[:2] == top}); res[top] = g
        for i in range(-top[0], top[0] + 1, 2):
            for j in range(-top[1], top[1] + 1, 2):
                for k, v in g.items(): F[(i, j, *k)] -= v

def show(name, half):
    parts, fam = spin_parts(spinor_index(half)), family()
    print(name, "dim", 2 * len(half))
    for s, g in sorted(parts.items()):
        k = next(iter(fam)); r = g[k] / fam[k]
        ok = all(g[z] == r * fam[z] for z in set(g) | set(fam))
        print("   spin (%d/2,%d/2):" % s, f"{r:+g} families" if ok else "not a multiple of a family")
    return parts

print("1. spinor index of three vectors")
p = show("4+10", four + ten); assert set(p) == {(1, 0), (0, 1)}
dbl = [(1, 0, 0, 0, 0, 0)] * 2 + [(0, 1, 0, 0, 0, 0)] * 2
show("4+10+2(1/2,0)+2(0,1/2)  -> SO(7,15)", four + ten + dbl)
show("4+4+4+10                -> SO(3,19)", four * 3 + ten)

print("2. exhaustive hunt in SO(18), SO(22) for spin-1/2 counts, extra weights with no gauge charge")
# weights l,r half-spin lattice: allowed non-zero (a,b)-content of an SM-neutral real vector
def irr(i, j): return Counter({(a, b): 1 for a in range(-i, i + 1, 2) for b in range(-j, j + 1, 2)})
blocks = {}
for i in range(0, 8):
    for j in range(0, i + 1):
        if (i + j) % 2 == 0 and i % 2 == 0: continue      # has a zero weight -> index dies
        mult = 1 if (i + j) % 2 == 0 else 2                # symplectic rep needs an even number
        ch = Counter()
        for _ in range(mult):
            ch.update(irr(i, j))
            if i != j: ch.update(irr(j, i))
        if sum(ch.values()) <= 16: blocks[(i, j, mult)] = ch
def half(ch):
    out = []
    for k, v in ch.items():
        if k > (0, 0): out += [(*k, 0, 0, 0, 0)] * v
    return out
from itertools import combinations_with_replacement as cwr
for r in range(0, 5):
    for combo in cwr(sorted(blocks), r):
        d = sum(sum(blocks[c].values()) for c in combo)
        if d > 16: continue
        h = sum((half(blocks[c]) for c in combo), [])
        F = spinor_index(four + h); parts = spin_parts(F)
        n = parts.get((1, 0), Counter()).get((0, 0, 0, 0), 0)
        if n: print("   extra", combo, "SO(%d)" % (14 + d), "spin-1/2 families", abs(n), "only spin-1/2:", set(parts) == {(1, 0), (0, 1)})

print("3. general irreps of so(14): F(lambda)/F(64) at random points (should be an Sp(14) character)")
rng = np.random.default_rng(1)
def altdet(l, x, f): return np.linalg.det(np.array([[f(li * xj) for li in l] for xj in x]))
rho = np.arange(6, -1, -1.0)
def F_ratio(lam, x):
    # chi_lam - chi_lam' = det(sinh(x_j l_i)) / det-denominator ; the denominator cancels in the ratio
    l0 = rho + .5
    return altdet(np.array(lam) + rho, x, np.sinh) / altdet(l0, x, np.sinh)
for name, lam in [("64", [.5] * 7), ("832", [1.5] + [.5] * 6), ("4928", [1.5, 1.5] + [.5] * 5), ("half-form", [1.0] * 7)]:
    vals = []
    for _ in range(3):
        c = rng.normal(size=2) * .5; l, r, w, y = rng.normal(size=4) * .5
        x = np.array([l + r, l - r, c[0] - y / 3, c[1] - y / 3, -c.sum() - y / 3, w + y / 2, -w + y / 2])
        vals.append(F_ratio(lam, x))
    print("  ", name, np.round(vals, 4))

print("4. does the 64 of Spin(p,q) admit a reality condition? (real: 1 set of fields, quaternionic: 2)")
s = [np.array(m, complex) for m in ([[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
def kron(*m):
    o = np.eye(1, dtype=complex)
    for k in m: o = np.kron(o, k)
    return o
def gammas(p, q):
    n = (p + q) // 2; g = []
    for k in range(n):
        for t in (1, 2): g.append(kron(*[s[3]] * k, s[t], *[s[0]] * (n - k - 1)))
    return [g[i] * (1 if i < p else 1j) for i in range(p + q)]
def reality(p, q):
    g = gammas(p, q); d = len(g[0]); chir = np.eye(d, dtype=complex)
    for m in g: chir = chir @ m
    chir = chir / chir[0, 0]
    # B with B conj(g) B^-1 = +g : product of the gammas that are real / imaginary in this basis
    im = [m for m in g if np.allclose(m.conj(), -m)]; re = [m for m in g if np.allclose(m.conj(), m)]
    for S in (im, re):
        B = np.eye(d, dtype=complex)
        for m in S: B = B @ m
        Bi = np.linalg.inv(B)
        if all(np.allclose(B @ (g[0] @ m).conj() @ Bi, g[0] @ m) for m in g[1:]):
            keep = np.allclose(B @ chir.conj() @ Bi, chir)
            sq = (B @ B.conj())[0, 0].real
            return ("real" if sq > 0 else "quaternionic") if keep else "complex (swaps 64 and 64bar)"
for p, q in [(3, 11), (7, 7), (1, 13), (5, 9), (11, 3), (13, 1), (9, 5)]: print("  ", (p, q), reality(p, q))
