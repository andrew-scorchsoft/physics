"""Re-checks the saved maps of U2 and U3 (map_U2.npz, map_U3.npz, made by unit_map.py), and writes and re-checks certificates.json: exact maps for U0 (chi = 1 and 3/2) and the t = 0 member of the U1
family, and the star graph that breaks U1. `python certify.py check` only re-checks the saved file."""
import json
import os
import sys
from itertools import product
import numpy as np
from fractions import Fraction as F
from rcm import balanced, U1, graph_gap
import unit_map

os.chdir(os.path.dirname(os.path.abspath(__file__)))

CASES = {"U0, balanced (3,1;3), chi=1": lambda: balanced(3, 3, 1),
         "balanced (3,1;3), chi=3/2": lambda: balanced(3, 3, F(3, 2)),
         "superbalanced (3,3,1;1), t=0": lambda: U1(0)}
STAR = {"a2": 3, "b0": 1, "b1": 1, "b2": 1, "c": 1, "d": 1}


def star(t):
    q = U1(t)
    return graph_gap(q, [("hub", p, w) for p, w in STAR.items()], {p: p for p in q.parties})


def no_output(q, term):
    """True if, at the string where only this left-hand term is 1, no 0/1 output is within range of every party."""
    x = 1 << q.X.index(frozenset(term.split()))
    d = [sum(q.a[k] for k in range(q.L) if (x ^ q.x[p]) >> k & 1) for p in q.parties]
    f = np.array(list(product((0, 1), repeat=q.R)), dtype=np.int64)
    b = np.array([int(c) for c in q.b])
    return not np.all([np.abs(f - np.array(q.y[p])) @ b <= int(m) for p, m in zip(q.parties, d)], axis=0).any()


if __name__ == "__main__":
    if sys.argv[1:] != ["check"]:
        out = {"format": "rows: string x = 0,1,2,...; digits: level of f(x)_n, so f(x)_n = level / (scaled right weight)", "maps": {}}
        for nm, mk in CASES.items():
            q = mk()
            lev = unit_map.search(q, 40)
            name = lambda s: " ".join(sorted(s))
            out["maps"][nm] = {"left": [[name(s), str(c)] for s, c in zip(q.X, q.a)], "right": [[name(s), str(c)] for s, c in zip(q.Y, q.b)],
                               "levels": " ".join("".join(map(str, r)) for r in lev)}
        out["U1 star graph, weights to one hub"] = STAR
        json.dump(out, open("certificates.json", "w"), indent=0)
    d = json.load(open("certificates.json"))
    for nm, mk in CASES.items():
        q, c = mk(), d["maps"][nm]
        assert [[" ".join(sorted(s)), str(v)] for s, v in zip(q.X + q.Y, q.a + q.b)] == c["left"] + c["right"]
        print(nm, "L R", q.L, q.R, "map holds on all cube edges:", unit_map.check(q, [[int(z) for z in r] for r in c["levels"].split()]))
    for nm, a in (("U2", (3, 5, 1)), ("U3", (5, 3, 2))):
        if os.path.exists("map_%s.npz" % nm):
            q = balanced(*a)
            print(nm, "balanced (%d,1;%d), chi=%d" % a, "L R", q.L, q.R, "map holds on all cube edges:", unit_map.check(q, np.load("map_%s.npz" % nm)["levels"]))
    for t in (0, F(1, 100), 1):
        l, r = star(t)
        print("U1 family, t =", t, "star: left", l, "right", r)
    for nm, a, term in (("U0", (3, 3, 1), "a0 c0 c1"), ("U2", (3, 5, 1), "a0 c0 c1 c2"), ("U3", (5, 3, 2), "a0 a1 c0 c1")):
        print(nm, "as written, no 0/1 output at the string for", term + ":", no_output(balanced(*a), term))
