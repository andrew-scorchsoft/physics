"""Do different grids of the tree have the same frame, or the same points?  Exact integers."""
import numpy as np
from grids import *
B = {d: np.array([[int(4 * x) for x in r] for r in boost(d)], dtype=np.int64) for d in DIRS}
lay = [(None, np.eye(4, dtype=np.int64)[None])]; k = 0
allM, allU = set(), {}
cum = 0
print("depth, grids so far, distinct Lorentz matrices, distinct rest frames (velocities)")
for k in range(0, 8):
    for d, M in lay:
        # reduce the scale 4^k so equal matrices from different depths compare equal
        for m in M:
            s = 4 ** k
            c = int(np.gcd.reduce(np.append(np.abs(m).ravel(), s)))
            allM.add(((m // c).tobytes(), s // c))
            u = np.append(m[:, 3], s); u = u // np.gcd.reduce(np.abs(u)); allU[u.tobytes()] = allU.get(u.tobytes(), 0) + 1
        cum += len(M)
    print(k, cum, len(allM), len(allU), flush=True)
    new = {d: [] for d in DIRS}
    for d0, M in lay:
        for d in DIRS:
            if d0 is None or d != inv(d0): new[d].append(M @ B[d])
    lay = [(d, np.concatenate(v)) for d, v in new.items()]
# Do two events with different names ever sit on one spacetime point?  Compare the fraction of root-grid
# points that lie on grid w at all, with the fraction joined to it through the chain of shared vertices.
from math import gcd
from itertools import combinations, permutations
P = np.array([(1, 1, 0, 0), (1, -1, 0, 0), (0, 1, 1, 0), (0, 0, 1, 1)], dtype=object).T
import sympy as sp
Pi = np.array((2 * sp.Matrix(P.tolist()).inv()).tolist(), dtype=object)  # 2*P^-1, integer
def det(A):
    n = len(A)
    if n == 1: return A[0][0]
    return sum((-1) ** j * A[0][j] * det([r[:j] + r[j + 1:] for r in A[1:]]) for j in range(n))
def index(M, k):   # M integer matrix, frame map M/4^k ; index of F inter (M/4^k)F in F
    A = (Pi @ M.astype(object) @ P); A = [[int(x) for x in r] for r in A]; den = 2 * 4 ** k
    ds = [1]
    for r in range(1, 5):
        g = 0
        for R in combinations(range(4), r):
            for C in combinations(range(4), r): g = gcd(g, det([[A[i][j] for j in C] for i in R]))
        ds.append(g)
    ix = 1
    for r in range(4):
        e = Fr(ds[r + 1] // ds[r], den)
        if e > 1: ix *= e.numerator // e.denominator
        assert e.numerator == 1 or e.denominator == 1
    return ix
chain = lambda w: 4 * np.prod([2 if w[j] == w[j + 1] else 4 for j in range(len(w) - 1)], initial=1, dtype=int)
lay = [((), np.eye(4, dtype=np.int64))]
for k in range(1, 5):
    lay = [(w + (d,), M @ B[d]) for w, M in lay for d in DIRS if not w or d != inv(w[-1])]
    ix = [(index(M, k), chain(w)) for w, M in lay]
    print("depth", k, "paths", len(lay), "paths where more points coincide than are joined:", sum(a != b for a, b in ix), "ratio max", max(b / a for a, b in ix), flush=True)
