"""Runs rcm.py on the test data of PRIOR-WORK.md, section 6. No symmetry is used here."""
import re
import time
import numpy as np
import unit_map
from fractions import Fraction as F
from rcm import Ineq, superbal, graph_from_dual, graph_gap

TRUE = {
    "subadditivity": ("1 + 2", "12", "123"),
    "MMI": ("12 + 13 + 23", "1 + 2 + 3 + 123", "1234"),
    "MMI lifted": ("12 + 134 + 234", "1 + 2 + 34 + 1234", "12345"),
    "L5 R6": ("123 + 124 + 135 + 234 + 235", "1 + 23 + 24 + 35 + 1234 + 1235", "123456"),
    "L7 R9": ("14 + 23 + 125 + 135 + 145 + 245 + 345", "1 + 2 + 3 + 4 + 15 + 45 + 235 + 1245 + 1345", "123456"),
    "L7 R9 with a 2": ("2*123 + 124 + 125 + 134 + 145 + 235 + 245", "12 + 13 + 14 + 23 + 25 + 45 + 1234 + 1235 + 1245", "123456"),
    "L9 R10": ("123 + 124 + 125 + 134 + 135 + 145 + 235 + 245 + 345", "12 + 13 + 14 + 25 + 35 + 45 + 234 + 1235 + 1245 + 1345", "123456"),
    "L10 R12": ("3*123 + 3*124 + 125 + 134 + 3*135 + 145 + 234 + 235 + 245 + 345", "2*12 + 2*13 + 14 + 15 + 23 + 2*24 + 2*35 + 45 + 2*1234 + 2*1235 + 1245 + 1345", "123456"),
    "no 0/1 map, square": ("1 + 2 + 3 + 123", "12 + 13", "1234"),
    "no 0/1 map, two MMIs": ("2*12 + 23 + 13 + 24 + 14", "2*1 + 2*2 + 3 + 123 + 4 + 124", "12345"),
}


def parse(s):
    return [(m[1], int(m[0] or 1)) for m in re.findall(r"(?:(\d)\*)?(\d+)", s)]


def exact_map(q, tries=40, seed=0):
    rng = np.random.default_rng(seed)
    for k in range(tries):
        r = q.solve(method="highs-ds", objective=rng.integers(-3, 4, q.nv) if k else None)
        d, v = q.rationalise(r.f)
        if v:
            return d, v
    return None, None


if __name__ == "__main__":
    for nm, (l, r, P) in TRUE.items():
        t = time.time()
        q = Ineq(P, P[-1], parse(l), parse(r))
        merged = unit_map.search(q, 20)        # levels of the split right side
        if merged is not None and unit_map.check(q, merged):
            b = np.array([int(c) for c in q.b])
            whole = not ((merged > 0) & (merged < b)).any()
            out = "0/1 map" + ("" if whole else " once the right side is split; fractional as written")
        else:
            d, v = exact_map(q.setup())
            frac = v and sorted({str(x) for x in v if x.denominator > 1})
            out = "fractional map, exact, values %s" % frac if v else "NO MAP FOUND"
        print(nm, "| L R", q.L, q.R, "|", out, "| %.0fs" % (time.time() - t), flush=True)
    for nm, q in (("12+13>=1+2", Ineq("1234", "4", parse("12 + 13"), parse("1 + 2"))), ("superbalanced (3,1;3)", superbal(3, 1, 3))):
        q.setup()
        r = q.solve(scale=True, method="highs-ipm")
        g, m = graph_from_dual(q, r.lam)
        E = [(u, v, round(w / m * 60)) for (u, v), w in g.items()]
        L, R = graph_gap(q, E, q.x)
        print(nm, "| rho", round(r.fun, 6), "| graph from the dual: left %s, right %s:" % (L, R), "FALSE" if L < R else "?", flush=True)
    q = superbal(5, 3, 1)
    place = {p: p for p in q.parties}
    w = {"a4": 2, "b0": 1, "b1": 1, "b2": 1, "c0": 1}
    print("superbalanced (5,3;1) star:", *graph_gap(q, [("hub", p, x) for p, x in w.items()], place))
