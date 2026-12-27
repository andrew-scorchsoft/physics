"""Count M_n's events in a fixed box of Minkowski space by brute force; compare with (3N+1)/8 per unit volume."""
import numpy as np, itertools
from grids import *
L = 8; S = 4 ** 3; off = np.array([1, 3, 7, 11])  # box corner off/S, so no lattice point sits on the edge by luck
B = {d: np.array([[int(4 * x) for x in r] for r in boost(d)], dtype=np.int64) for d in DIRS}
g = np.diag([1, 1, 1, -1])
def pts(M, k):
    """points a of F with Lambda a in the box, Lambda=M/4^k"""
    Mi = (g @ M.T @ g) / 4 ** k
    c = np.array(list(itertools.product((0, L), repeat=4))) + off / S
    im = c @ Mi.T; lo = np.floor(im.min(0)).astype(int); hi = np.ceil(im.max(0)).astype(int) + 1
    out = []
    for t in range(lo[3], hi[3]):
        X = np.stack(np.meshgrid(*[np.arange(lo[i], hi[i]) for i in range(3)], indexing="ij"), -1).reshape(-1, 3)
        X = X[(X.sum(1) + t) % 2 == 0]; a = np.c_[X, np.full(len(X), t)]
        p = a @ M.T * (S // 4 ** k) - off
        out.append(a[((p >= 0) & (p < L * S)).all(1)])
    return np.concatenate(out)
ev, sp_ = set(), set()
lay = [((), np.eye(4, dtype=np.int64))]
for n in range(0, 4):
    for w, M in lay:
        a = pts(M, n)
        for q, p in zip(a.tolist(), (a @ M.T * (S // 4 ** n)).tolist()):
            ev.add(canon(w, tuple(q))); sp_.add(tuple(p))
    N = ngrids(n)
    print(f"n={n} grids={N} events in box={len(ev)} predicted (3N+1)/8*{L}^4={(3*N+1)*L**4/8:.0f} distinct points={len(sp_)}", flush=True)
    lay = [(w + (d,), M @ B[d]) for w, M in lay for d in DIRS if not w or d != inv(w[-1])]
