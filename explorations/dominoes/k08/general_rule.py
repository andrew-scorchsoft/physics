"""Checks of the general rule in REPORT.md: the balanced (al,1;be) inequality with the purifier in B is
true exactly when chi^C <= (al+be)/(be+1). Everything is in exact fractions.

identity(al,be): builds the sum used in the proof out of explicit instances of known inequalities,
  averaged over all positions, and compares it set by set with the target at chi = (al+be)/(be+1).
star(al,be): left minus right on the star graph a_0 = (be+1)/2, b = (be-1)/2, every c_j = 1.
"""
import sys
from fractions import Fraction as F
import random
from rcm import balanced, graph_gap


def windows(names, k):
    n = len(names)
    return [frozenset(names[(i + j) % n] for j in range(k)) for i in range(n)]


def identity(al, be):
    m, n = (al - 1) // 2, (be - 1) // 2
    r, chi = F(m, n + 1), F(al + be, be + 1)
    q = balanced(al, be, chi)
    A, C, full, tot = q.parties[:al], q.parties[al:al + be], frozenset(q.parties), {}

    def S(s, c):
        s = frozenset(s)
        if "b" in s:
            s = full - s
        if s:
            tot[s] = tot.get(s, F(0)) + c

    def mmi(x, y, z, c):
        for s in (x | y, x | z, y | z):
            S(s, c)
        for s in (x, y, z, x | y | z):
            S(s, -c)

    def toric(P, Q, c):      # P, Q: cyclic lists of disjoint sets; sum S(P+Q-) - S(P-Q-) - S(P) >= 0
        J = lambda L, i, k: frozenset().union(*[L[(i + j) % len(L)] for j in range(k)])
        for i in range(len(P)):
            for j in range(len(Q)):
                x = J(Q, j, len(Q) // 2)
                S(J(P, i, len(P) // 2 + 1) | x, c)
                S(J(P, i, len(P) // 2) | x, -c)
        S(J(P, 0, len(P)), -c)
    a, c = [frozenset([p]) for p in A], [frozenset([p]) for p in C]
    b, none = frozenset("b"), [frozenset()]
    for k in range(al):                                           # 1. toric, b joined to a_k
        toric(c, [x | b if i == k else x for i, x in enumerate(a)], F(1, al))
    am, cp = windows(A, m), windows(C, n + 1)
    w = F(1, al * be)
    for x in am:
        y = frozenset(A) - x
        for j in range(be):
            put = lambda d: [c[i] | d.get(i, frozenset()) for i in range(be)]
            toric(put({j: x}), none, r * w)                       # 2. cyclic, a- joined to c_j
            toric(put({j: y}), none, r * w)                       # 3. cyclic, a+ joined to c_j
            toric(put({j: x, (j + n) % be: y}), none, 2 * n * r * w)   # 4. cyclic, a- at c_j, a+ at c_(j+n)
            mmi(x, y, frozenset(C), r * w)                        # 5. MMI(a-, a+, C)
            mmi(x, y, cp[j], 2 * n * r * w)                       # 6. MMI(a-, a+, c+)
            cm = frozenset(C) - cp[j]
            for z in (x, y):                                      # 7. mutual informations I(a-:c-), I(a+:c-)
                S(z, be * r * w); S(cm, be * r * w); S(z | cm, -be * r * w)
    want = {}
    for d, s0 in ((q.l, 1), (q.r, -1)):
        for s, v in d.items():
            want[s] = want.get(s, F(0)) + s0 * v
    return {s: v for s, v in tot.items() if v} == {s: v for s, v in want.items() if v}


def star(al, be, chi):
    q = balanced(al, be, chi)
    w = {"a0": (be + 1) // 2, "b": (be - 1) // 2, **{"c%d" % j: 1 for j in range(be)}}
    l, r = graph_gap(q, [("hub", p, x) for p, x in w.items() if x], {p: p for p in q.parties})
    return l - r


def random_graphs(al, be, chi, trials, seed=0):
    """Least left minus right over random weighted graphs with a few interior vertices. Evidence only."""
    rng, q, best = random.Random(seed), balanced(al, be, chi), None
    for _ in range(trials):
        V = q.parties + ["h%d" % i for i in range(rng.randint(1, 4))]
        E = [(u, v, rng.randint(1, 4)) for i, u in enumerate(V) for v in V[:i] if rng.random() < rng.choice([.15, .3, .6])]
        l, r = graph_gap(q, E, {p: p for p in q.parties})
        best = l - r if best is None else min(best, l - r)
    return best


if __name__ == "__main__":
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    for al in range(1, top + 1, 2):
        for be in range(1, top + 1, 2):
            chi = F(al + be, be + 1)
            e = F(1, 7)
            ok = identity(al, be)
            g = star(al, be, chi), star(al, be, chi + e)
            print((al, be), "bound", chi, "identity", ok, "| star gap at bound", g[0], "and at bound + 1/7:", g[1], flush=True)
            assert ok and g[0] == 0 and g[1] == -e * (be + 1)
    for al, be, chi in ((3, 3, 1), (3, 5, 1), (5, 3, 2)):
        print("random graphs", (al, be), "chi", chi, "least gap", random_graphs(al, be, chi, 300))
