"""Blind referee code, written from the TeX of arXiv:2408.04741 only.

An inequality is a dict {frozenset of parties: coefficient}, meaning sum coeff*S >= 0.
All parties together (purifier included) are pure, so X and its complement are the same key.
"""
from itertools import product, permutations
from fractions import Fraction as F
from collections import defaultdict


def run(g, i, k):
    n = len(g)
    return [g[(i + s) % n] for s in range(k)]


class Ineq:
    def __init__(self, parties):
        self.P = tuple(parties)
        self.all = frozenset(parties)
        self.c = defaultdict(F)

    def key(self, X):
        X = frozenset(X)
        Y = self.all - X
        # representative: the one without the last party
        return Y if self.P[-1] in X else X

    def add(self, X, v):
        k = self.key(X)
        if k:
            self.c[k] += v
            if self.c[k] == 0:
                del self.c[k]
        return self

    def addI(self, other, v):
        for k, w in other.c.items():
            self.add(k, F(v) * w)
        return self


def groups(sizes_a, sizes_b):
    """alpha-type groups first, then beta-type; parties are (group, index)."""
    out, g = [], 0
    for n in list(sizes_a) + list(sizes_b):
        out.append([(g, i) for i in range(n)])
        g += 1
    return out, len(sizes_a)


def conj(sizes_a, sizes_b, chi):
    """C.E. - sum chi_U S_U, with chi: {tuple of group numbers: coeff}. The source's left minus right."""
    gs, na = groups(sizes_a, sizes_b)
    I = Ineq([p for g in gs for p in g])
    for idx in product(*[range(len(g)) for g in gs]):
        L, R = [], []
        for t, (g, i) in enumerate(zip(gs, idx)):
            n = len(g)
            L += run(g, i, (n + 1) // 2 if t < na else (n - 1) // 2)
            R += run(g, i, (n - 1) // 2)
        I.add(L, 1)
        I.add(R, -1)
    for U, v in chi.items():
        I.add([p for u in U for p in gs[u]], -F(v))
    return I, gs


def balanced_B(al, be, chiC):
    """Source case ii), purifier in B: C.E. >= -(a1-x)S_A + (a1-x)S_B + x S_C."""
    x = F(chiC)
    return conj([al, 1], [be], {(0,): -(al - x), (1,): al - x, (2,): x})


def pair_sum(I, x, y):
    return sum(v for k, v in I.c.items() if (x in k) != (y in k))


def balanced(I, pur):
    return all(pair_sum(I, x, pur) == 0 for x in I.P if x != pur)


def superbalanced(I):
    P = I.P
    return all(pair_sum(I, P[i], P[j]) == 0 for i in range(len(P)) for j in range(i))


def star(I, w):
    W = sum(w.values())
    s = 0
    for k, v in I.c.items():
        a = sum(w[p] for p in k)
        s += v * min(a, W - a)
    return s
