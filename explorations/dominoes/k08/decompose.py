"""Exact proofs that a balanced (al,1;be) member is a non-negative sum of known inequalities.

Building blocks, with parties merged into blocks or left out (= joined to the last block):
  I  subadditivity  S(a)+S(c)-S(ac), one a and one c
  M  MMI, all ways of merging the parties into four blocks
  C  cyclic inequality on the be regions c_j, with each a_i and b put on any c_j or left out
  A  cyclic inequality on the al regions a_i, with each c_j and b put on any a_i or left out
  T  toric (al;be) inequality on the a_i and c_j, with b put on one of them
The linear programme works on orbits of sets under D_al x D_be. Its answer is then solved again in
fractions on its support and the identity is checked exactly, set by set, on all 2^(N+1) sets.
Usage: python decompose.py al be chi classes [out.json]
"""
import json
import sys
from fractions import Fraction as F
from itertools import product
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
from rcm import balanced, dihedral


def toric(m, n):
    """sum S(A+B-) - S(A-B-) - S(A) >= 0 on blocks 0..m-1 (A) and m..m+n-1 (B)."""
    d = {}

    def add(s, c):
        s = frozenset(s)
        if s:
            d[s] = d.get(s, 0) + c
    for i in range(m):
        for j in range(n):
            B = [m + (j + k) % n for k in range((n - 1) // 2)]
            add([(i + k) % m for k in range((m + 1) // 2)] + B, 1)
            add([(i + k) % m for k in range((m - 1) // 2)] + B, -1)
    add(range(m), -1)
    return d


TERMS = {"I": lambda al, be: {frozenset([0]): 1, frozenset([1]): 1, frozenset([0, 1]): -1},
         "M": lambda al, be: toric(3, 1), "C": lambda al, be: toric(be, 1),
         "A": lambda al, be: toric(al, 1), "T": toric}


class Orbits:
    def __init__(self, al, be):
        q = balanced(al, be, 1)
        self.P = P = q.parties
        A, C = P[:al], P[al:al + be]
        G, seen = [{p: p for p in P}], {tuple(P)}
        for g in G:
            for h in dihedral(A) + dihedral(C):
                w = {p: h.get(g[p], g[p]) for p in P}
                k = tuple(w[p] for p in P)
                if k not in seen:
                    seen.add(k)
                    G.append(w)
        n = len(P)
        self.full = (1 << n) - 1
        self.bit = {p: 1 << i for i, p in enumerate(P)}
        xs = np.arange(1 << n)
        xs = np.minimum(xs, self.full ^ xs)
        can = xs.copy()
        for g in G:
            y = np.zeros_like(xs)
            for i, p in enumerate(P):
                y |= ((xs >> i) & 1) * self.bit[g[p]]
            can = np.minimum(can, np.minimum(y, self.full ^ y))
        self.reps, self.ids = np.unique(can, return_inverse=True)
        self.dim, self.zero = len(self.reps), int(self.ids[0])

    def mask(self, s):
        return sum(self.bit[p] for p in s)

    def names(self, m):
        return " ".join(p for p in self.P if m & self.bit[p])


def columns(o, al, be, classes):
    A, C, B = o.P[:al], o.P[al:al + be], ["b"]
    a, c = [o.bit[p] for p in A], [o.bit[p] for p in C]
    skel = {"I": ([a[0], c[0]], []), "M": ([o.bit[o.P[0]], 0, 0, 0], o.P[1:]), "C": (c + [0], A + B),
            "A": (a + [0], C + B), "T": (a + c, B)}
    rows, cols, vals, lab, m = [], [], [], [], 0
    for cl in classes:
        base, rest = skel[cl]
        T = TERMS[cl](al, be)
        terms = list(T)
        k = len(base)
        place = np.indices((k,) * len(rest)).reshape(len(rest), -1).T if rest else np.zeros((1, 0), int)
        ms = np.tile(np.array(base), (len(place), 1))
        r = np.arange(len(place))
        for i, p in enumerate(rest):
            ms[r, place[:, i]] |= o.bit[p]
        ms = ms[(ms > 0).all(1)]
        idx = np.stack([o.ids[sum(ms[:, i] for i in s)] for s in terms], 1)
        key = np.concatenate([np.sort(idx[:, [i for i, s in enumerate(terms) if T[s] > 0]], 1),
                              np.sort(idx[:, [i for i, s in enumerate(terms) if T[s] < 0]], 1)], 1)
        _, first = np.unique(key, axis=0, return_index=True)
        for f in first:
            for t, s in enumerate(terms):
                if idx[f, t] != o.zero:
                    rows.append(idx[f, t]); cols.append(m); vals.append(T[s])
            lab.append((cl, [int(x) for x in ms[f]]))
            m += 1
    return sp.csc_matrix((vals, (rows, cols)), shape=(o.dim, m), dtype=float), lab


def target(o, al, be, chi):
    q, t = balanced(al, be, chi), {}
    for d, s0 in ((q.l, 1), (q.r, -1)):
        for s, c in d.items():
            k = int(o.ids[o.mask(s)])
            t[k] = t.get(k, F(0)) + s0 * c
    return {k: v for k, v in t.items() if v}


def vec(o, al, be, cl, blocks):
    v = {}
    for s, c in TERMS[cl](al, be).items():
        k = int(o.ids[sum(blocks[i] for i in s)])
        if k != o.zero:
            v[k] = v.get(k, F(0)) + c
    return {k: c for k, c in v.items() if c}


def solve_exact(vs, t):
    """Gaussian elimination: coefficients x with sum x_i vs_i = t."""
    keys = sorted({k for v in vs for k in v} | set(t))
    M = [[v.get(k, F(0)) for v in vs] + [t.get(k, F(0))] for k in keys]
    n, r, piv = len(vs), 0, []
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        M[r] = [x / M[r][c] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    if any(row[-1] for row in M[r:]):
        return None
    x = [F(0)] * n
    for i, c in enumerate(piv):
        x[c] = M[i][-1]
    return x


def verify(al, be, chi, cert):
    """cert: list of (coefficient, class, blocks as lists of party names). Exact, independent of the LP."""
    o = Orbits(al, be)
    tot = {}
    for x, cl, bl in cert:
        x = F(x)
        if x < 0:
            return False
        ms = [o.mask(s.split()) for s in bl]
        assert all(ms) and sum(ms) == int(np.bitwise_or.reduce(ms)), "blocks must be non-empty and disjoint"
        for k, c in vec(o, al, be, cl, ms).items():
            tot[k] = tot.get(k, F(0)) + x * c
    return {k: v for k, v in tot.items() if v} == target(o, al, be, F(chi))


def find(al, be, chi, classes, limit=80):
    o = Orbits(al, be)
    M, lab = columns(o, al, be, classes)
    t = target(o, al, be, F(chi))
    b = np.zeros(o.dim)
    for k, v in t.items():
        b[k] = float(v)
    r = linprog(np.ones(M.shape[1]), A_eq=M, b_eq=b, method="highs-ds", options={"time_limit": limit})
    if r.status != 0:
        return M.shape, r.message, None
    S = [i for i in np.where(r.x > 1e-9)[0]]
    x = solve_exact([vec(o, al, be, *lab[i]) for i in S], t)
    cert = [[str(c), lab[i][0], [o.names(m) for m in lab[i][1]]] for c, i in zip(x, S) if c]
    return M.shape, "exact" if verify(al, be, chi, cert) else "NOT EXACT", cert


if __name__ == "__main__":
    al, be, chi, cl = int(sys.argv[1]), int(sys.argv[2]), F(sys.argv[3]), sys.argv[4]
    shape, msg, cert = find(al, be, chi, cl, 1500)
    print((al, be), "chi", chi, cl, shape, msg, flush=True)
    if cert:
        for c in cert:
            print("  ", *c)
        if len(sys.argv) > 5:
            json.dump({"al": al, "be": be, "chi": str(chi), "terms": cert}, open(sys.argv[5], "w"), indent=0)
