"""Second method: solve for the quietest noise directly, with every cut imposed at once. Needs cvxpy.

Minimise tr(d)/2 over all noise matrices d, linked in any way, with d +- i W_cut >= 0 for every cut.
Compare with the closed forms in floors.py.
"""
import itertools
import cvxpy as cp
import numpy as np
from floors import positions, pull, lower, upper


def least(k, sides, weight=None):
    n = len(k); d = cp.Variable((n, n), symmetric=True); con = []
    for s in sides:
        s = np.repeat(np.asarray(s, bool), 3)
        w = np.where(s[:, None] & ~s[None], k, 0) - np.where(~s[:, None] & s[None], k, 0)
        con.append(cp.bmat([[d, -w], [w, d]]) >> 0)      # real form of d + i w >= 0
    c = np.eye(n) if weight is None else weight
    pr = cp.Problem(cp.Minimize(cp.trace(c @ d) / 2), con)
    pr.solve(solver=cp.CLARABEL)
    return pr.value, d.value


def all_cuts(n):
    for b in itertools.product((False, True), repeat=n - 1):
        if any(b):
            yield (False,) + b


def cuts_for(p):
    """Every cut for up to 5 bodies. For the cube, the 7 cuts by parity (so the result is a lower bound)."""
    if len(p) <= 5:
        return list(all_cuts(len(p)))
    q = np.rint(p).astype(int)
    return [q @ np.array(a) % 2 == 1 for a in itertools.product((0, 1), repeat=3) if any(a)]


if __name__ == "__main__":
    print("heat per region (G hbar m/a^3)   one cut: SDP, formula   every cut: SDP   local-measurement model")
    tri = np.array([[0, 0, 0], [1, 0, 0], [.5, np.sqrt(3) / 2, 0]])
    tet = np.vstack([tri, [.5, np.sqrt(3) / 6, np.sqrt(2 / 3)]])
    for name, p in (("pair", positions("chain", 2)), ("row of 3", positions("chain", 3)), ("triangle", tri),
                    ("row of 4", positions("chain", 4)), ("tetrahedron", tet), ("row of 5", positions("chain", 5)),
                    ("cube of 8", positions("sc", 2))):
        n = len(p); k = pull(p); s = p.sum(1).round(6) % 2 == 0
        if s.all() or not s.any():
            s = np.arange(n) % 2 == 0
        one, _ = least(k, [s]); every, d = least(k, cuts_for(p))
        print(f"{name:12s} {one/n:.5f} {lower(k, s)/n:.5f}   {every/n:.5f}   {upper(k)/n:.5f}")
    # leave the shared shaking of all bodies uncounted (nobody could see it)
    print("\nHeat per region when a common shaking of every body is free and uncounted:")
    for name, p in (("pair", positions("chain", 2)), ("triangle", tri), ("tetrahedron", tet), ("cube of 8", positions("sc", 2))):
        n = len(p); P = np.kron(np.eye(n) - np.ones((n, n)) / n, np.eye(3))
        v, _ = least(pull(p), cuts_for(p), P)
        print(f"{name:12s} {v/n:.5f}")
