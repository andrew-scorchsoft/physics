"""Claim A against M_n: total-variation change of the spread of link directions under the grids' own boost (ln 2),
averaged over +-x,+-y,+-z.  Bound: tanh(ln2/2) = 1/3.  Exact integers."""
import numpy as np
from collections import Counter
from grids import *
B = {d: np.array([[int(4 * x) for x in r] for r in boost(d)], dtype=np.int64) for d in DIRS}
nl = np.array(LINKS).T
def spread(Ms):
    V = np.concatenate([(M @ nl).transpose(0, 2, 1).reshape(-1, 4) for M in Ms])
    V //= np.gcd.reduce(V, axis=1)[:, None]
    return Counter(map(bytes, V.astype(np.int64)))
lay = [(None, np.eye(4, dtype=np.int64)[None])]; allM = [lay[0][1]]
for n in range(0, 7):
    a = spread(allM); tot = sum(a.values()); tv = []
    for d in DIRS:
        b = spread([B[d] @ M for M in allM])
        tv.append(sum(abs(a[k] - b[k]) for k in a.keys() | b.keys()) / 2 / tot)
    print(n, "TV average", round(np.mean(tv), 4), "bound 0.3333", flush=True)
    new = {d: [M @ B[d] for d0, M in lay if d0 is None or d != inv(d0)] for d in DIRS}
    lay = [(d, np.concatenate(v)) for d, v in new.items()]; allM += [M for _, M in lay]
