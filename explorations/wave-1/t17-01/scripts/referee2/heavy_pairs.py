"""Referee 2, section 8. Does "all of it light" matter?

With Spin(10) x C unbroken, 16 x r (from s+) can only pair with 16bar x r* (from s-). s+ and s- are
self-dual when k is a multiple of 4, so what must stay light is 16 x (the irreducible pieces of
s+ - s-, with absolute multiplicities). With only the Standard Model unbroken the neutral state can
go too, leaving at least 15. This removes every pair allowed and asks again whether C is
asymptotically free.
"""
import sys
from collections import Counter
from fractions import Fraction as Q
from hidden_force import subalgebras, spinors


def decompose(g, ch):
    ch, out = Counter(ch), {}
    for w in sorted((w for w in ch if min(w) >= 0), key=g.height, reverse=True):
        m = ch[w]
        if m:
            out[w] = m
            for v, n in g.weights(w).items():
                ch[v] -= m * n
    assert not any(ch.values())
    return out


for k in [int(x) for x in sys.argv[1:]] or [4, 8, 12]:
    rows = []
    for g, names, V in subalgebras(k):
        sp, sm = spinors(V, g.r)
        d = Counter(sp)
        d.subtract(sm)
        dec = decompose(g, d)
        net = dec.get((0,) * g.r, 0)
        if not dec or not net:
            continue
        light = sum(abs(m) * g.index(g.weights(l)) for l, m in dec.items() if any(l))
        c = g.index(Counter(g.lab.values()))
        rows.append((Q(11, 3) * c - Q(2, 3) * 15 * light, Q(11, 3) * c - Q(2, 3) * 16 * light,
                     g.name, names, "net %d" % net, "c %s, light index of s+ - s-: %s" % (c, light)))
    rows.sort(key=lambda r: -r[0])
    print("k = %d: %d subalgebras with a non-zero net number; b with 15 and 16 states, best first" % (k, len(rows)))
    for r in rows[:6]:
        print("   ", str(r[0]), str(r[1]), *r[2:])
