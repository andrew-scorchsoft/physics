"""Referee 2, section 8. Independent of the author's code.

For every simple algebra C and every orthogonal N-dimensional representation of it, that is every
simple subalgebra of so(N) up to conjugation in O(N), work out from the weights alone:
  j   index of the N-dimensional representation (so(N) vector = 1),
  c   index of the adjoint of C,
  net number of C-singlets in s+ minus s-,
  b   = (11/3) c - (2/3) (matter index), positive when C is asymptotically free at one loop.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import sys


def cartan(t, r):
    A = [[2 if i == j else (-1 if abs(i - j) == 1 else 0) for j in range(r)] for i in range(r)]
    if t == "B":
        A[r - 2][r - 1] = -2
    if t == "C":
        A[r - 1][r - 2] = -2
    if t == "D":
        A[r - 2][r - 1] = A[r - 1][r - 2] = 0
        A[r - 3][r - 1] = A[r - 1][r - 3] = -1
    if t == "G":
        A = [[2, -1], [-3, 2]]          # alpha_1 short
    if t == "F":
        A[1][2] = -2
    return A


class Alg:
    def __init__(s, t, r):
        s.name, s.r, s.A = t + str(r), r, cartan(t, r)
        # squared lengths of the simple roots, long = 2:  A_ij = 2(a_i,a_j)/(a_j,a_j)
        d = [None] * r
        d[0] = Q(1)
        while None in d:
            for i in range(r):
                for j in range(r):
                    if d[i] is not None and d[j] is None and s.A[i][j]:
                        d[j] = d[i] * Q(s.A[j][i], s.A[i][j])
        m = max(d)
        s.len2 = [2 * x / m for x in d]
        # positive roots in the simple-root basis, by reflection closure
        simple = [tuple(int(i == j) for j in range(r)) for i in range(r)]
        roots, todo = set(simple), list(simple)
        while todo:
            v = todo.pop()
            for j in range(r):
                k = sum(v[i] * s.A[i][j] for i in range(r))
                w = tuple(v[i] - (k if i == j else 0) for i in range(r))
                if w not in roots:
                    roots.add(w)
                    todo.append(w)
        s.pos = [v for v in roots if min(v) >= 0]
        s.lab = {v: tuple(sum(v[i] * s.A[i][j] for i in range(r)) for j in range(r)) for v in roots}
        s.dim = r + len(roots)
        s.rho = (1,) * r

    def ip(s, lam, root):               # (weight in Dynkin labels, root in simple-root basis)
        return sum(lam[i] * root[i] * s.len2[i] / 2 for i in range(s.r))

    def weyl_dim(s, lam):
        out = Q(1)
        for a in s.pos:
            out *= 1 + s.ip(lam, a) / s.ip(s.rho, a)
        return int(out)

    @lru_cache(None)
    def weights(s, lam):                # Freudenthal
        mult, level = {lam: 1}, [(lam, (0,) * s.r)]
        while level:
            nxt = {}
            for w, low in level:
                for i in range(s.r):
                    u = tuple(w[j] - s.A[i][j] for j in range(s.r))
                    nxt[u] = tuple(low[j] + (i == j) for j in range(s.r))
            level = []
            for u, low in nxt.items():
                # (lam+rho)^2-(u+rho)^2 = (lam-u, lam+u+2rho)
                den = s.ip(tuple(x + y + 2 for x, y in zip(lam, u)), low)
                if den == 0:
                    continue
                num = Q(0)
                for a in s.pos:
                    k = 1
                    while True:
                        v = tuple(x + k * y for x, y in zip(u, s.lab[a]))
                        if v not in mult:
                            break
                        num += 2 * mult[v] * s.ip(v, a)
                        k += 1
                m = num / den
                if m:
                    mult[u] = int(m)
                    level.append((u, low))
        assert sum(mult.values()) == s.weyl_dim(lam)
        return mult

    def index(s, mult):                 # sum over weights of (w, coroot of a long root)^2 / 4
        a = next(a for a in s.pos if s.norm(a) == 2)
        return sum(m * s.ip(w, a) ** 2 for w, m in mult.items()) / 4

    def norm(s, a):
        return s.ip(s.lab[a], a)

    def singlets(s, ch):                # peel off irreducibles from the top
        ch = Counter(ch)
        order = lambda w: s.height(w)
        for w in sorted((w for w in ch if min(w) >= 0), key=order, reverse=True):
            m = ch[w]
            if any(w) and m:
                for v, n in s.weights(w).items():
                    ch[v] -= m * n
        z = ch[(0,) * s.r]
        assert all(m == 0 for w, m in ch.items() if any(w))
        return z

    def height(s, w):
        return sum(s.ip(w, a) for a in s.pos)


def types(N):
    for r in range(1, N):
        yield "A", r
        if r >= 2: yield "B", r
        if r >= 3: yield "C", r
        if r >= 4: yield "D", r
    yield "G", 2
    yield "F", 4                        # E6, E7, E8 need orthogonal dimension 54, 112, 248


def orth_blocks(g, N):
    """Smallest orthogonal pieces with dimension at most N: V if real, V+V* otherwise."""
    fund = [tuple(int(i == j) for j in range(g.r)) for i in range(g.r)]
    todo, seen, out = list(fund), set(), []
    while todo:
        lam = todo.pop()
        if lam in seen or g.weyl_dim(lam) > N:
            continue
        seen.add(lam)
        todo += [tuple(x + y for x, y in zip(lam, f)) for f in fund]
        w = g.weights(lam)
        dual = {tuple(-x for x in u): m for u, m in w.items()}
        real = False
        if dual == w:                   # symmetric square contains the singlet?
            sym = Counter()
            it = list(Counter(w).elements())
            for i, u in enumerate(it):
                for v in it[i:]:
                    sym[tuple(x + y for x, y in zip(u, v))] += 1
            real = g.singlets(sym) == 1
        block = Counter(w)
        if not real:
            block.update(dual)
        if sum(block.values()) <= N:
            key = frozenset(block.items())
            if key not in {frozenset(b.items()) for _, b in out}:
                out.append((lam, block))
    return out


def spinors(V, r):
    zero = (0,) * r
    half = []
    for w, m in V.items():
        if w > zero:
            half += [w] * m
    half += [zero] * (V[zero] // 2)
    odd_dim = V[zero] % 2
    even, odd = Counter({zero: 1}), Counter()   # weights doubled, then halved at the end
    for w in half:
        e, o = Counter(), Counter()
        for src, same, other in ((even, e, o), (odd, o, e)):
            for u, c in src.items():
                same[tuple(x + y for x, y in zip(u, w))] += c
                other[tuple(x - y for x, y in zip(u, w))] += c
        even, odd = e, o
    h = lambda f: Counter({tuple(x // 2 for x in w): c for w, c in f.items()})
    if odd_dim:
        both = h(even + odd)
        return both, both
    return h(even), h(odd)


def subalgebras(N):
    for t, r in types(N):
        if (t == "B" and 2 * r + 1 > N) or (t == "C" and 4 * r > N and r > 2) \
           or (t == "D" and 2 * r > N) or (t == "A" and r > 1 and 2 * (r + 1) > N and not (r == 3 and N >= 6)) \
           or (t == "F" and N < 26) or (t == "G" and N < 7):
            continue
        g = Alg(t, r)
        bl = orth_blocks(g, N)

        def rec(i, left, names, V):
            if i == len(bl):
                if names:
                    W = Counter(V)
                    W[(0,) * g.r] += left
                    yield names, W
                return
            lam, b = bl[i]
            d, k = sum(b.values()), 0
            V = Counter(V)
            while k * d <= left:
                yield from rec(i + 1, left - k * d, names + [lam] * k, V)
                V.update(b)
                k += 1
        for names, V in rec(0, N, [], Counter()):
            yield g, names, V


if __name__ == "__main__":
    for k in [int(x) for x in sys.argv[1:]] or [3, 4, 5, 6, 7, 8, 9, 10, 12]:
        n_all = 0
        free, close = [], []
        for g, names, V in subalgebras(k):
            n_all += 1
            j = g.index(V)
            c = g.index(Counter(g.lab.values()) )
            sp, sm = spinors(V, g.r)
            T = 16 * (g.index(sp) + g.index(sm))
            # closed form: 32 j 2^(k/2-4) for even k; for odd k the two spinors coincide
            assert T == 32 * j * Q(2) ** ((k + 1) // 2 - 4)
            net = g.singlets(sp) - g.singlets(sm)
            b = Q(11, 3) * c - Q(2, 3) * T
            if b > 0: free.append((g.name, names, "j", str(j), "c", str(c), "b", str(b), "net", net))
            if net: close.append((b, g.name, names, "j=%s c=%s net=%d" % (j, c, net)))
        print("k = %d: %d simple subalgebras" % (k, n_all))
        print("   asymptotically free:", free or "none")
        close.sort(key=lambda x: -x[0])
        print("   non-zero net number, best b first:", [(str(x[0]),) + x[1:] for x in close[:5]] or "none")
        if k % 4 == 0 and k >= 8:
            assert not any(b > 0 for b, *_ in close)
