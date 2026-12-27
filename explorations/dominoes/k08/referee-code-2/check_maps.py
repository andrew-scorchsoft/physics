"""Step 2: independent check of the saved maps and of the 0/1 non-existence claim.
Inequalities are rebuilt here from the source's definitions; only the saved levels and their term order are read."""
import json, os, sys
import numpy as np
from itertools import product
from common import *
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')


def check(I, nm, L, R, lev):
    """L,R: lists of (set of names, coeff). Verifies they are our inequality, then boundary and all edges."""
    full = set(nm.values())
    inv = {v: k for k, v in nm.items()}
    J = Ineq(I.P)
    for s, v in L: J.add([inv[x] for x in s], v)
    for s, v in R: J.add([inv[x] for x in s], -v)
    # equality up to one overall factor
    k0 = next(iter(I.c)); f = J.c[k0] / I.c[k0]
    assert f > 0 and {k: v*f for k, v in I.c.items()} == dict(J.c), 'not the same inequality'
    a = [F(v) for _, v in L]; b = [F(v) for _, v in R]
    den = np.lcm.reduce([x.denominator for x in a + b])
    ai = [int(x*den) for x in a]; bi = np.array([int(x*den) for x in b])
    lev = np.asarray(lev, np.int64)
    assert lev.shape == (2**len(L), len(R)) and (lev >= 0).all() and (lev <= bi).all()
    nb = 0
    for p in full:
        x = sum(1 << i for i, (s, _) in enumerate(L) if p in s)
        assert (lev[x] == bi * np.array([p in s for s, _ in R])).all(), p
        nb += 1
    X = np.arange(len(lev)); ne = 0
    for k in range(len(L)):
        u = X[(X >> k) & 1 == 0]
        assert (np.abs(lev[u] - lev[u + (1 << k)]).sum(1) <= ai[k]).all()
        ne += len(u)
    frac = int(((lev > 0) & (lev < bi)).sum())
    return f'OK: {nb} boundary strings, {ne} edges, entries strictly between 0 and 1: {frac}'


if __name__ == '__main__':
    d = json.load(open(os.path.join(D, 'certificates.json')))
    for key, m in d['maps'].items():
        L = [(set(s.split()), F(v)) for s, v in m['left']]; R = [(set(s.split()), F(v)) for s, v in m['right']]
        lev = [[int(c) for c in r] for r in m['levels'].split()]
        if '(3,3,1;1)' in key:
            I, gs = conj([3, 3, 1], [1], {(2,): 3, (3,): 6, (0, 1): -3})
            nm = {**{p: f'a{i}' for i, p in enumerate(gs[0])}, **{p: f'b{i}' for i, p in enumerate(gs[1])}, gs[2][0]: 'c', gs[3][0]: 'd'}
        else:
            I, gs = balanced_B(3, 3, F(3, 2) if '3/2' in key else 1)
            nm = {**{p: f'a{i}' for i, p in enumerate(gs[0])}, gs[1][0]: 'b', **{p: f'c{i}' for i, p in enumerate(gs[2])}}
        print(key, '|', check(I, nm, L, R, lev))
    # U2, U3: the npz has levels only; the term order comes from the author's rcm.balanced and is verified against our own build
    sys.path.insert(0, D)
    import rcm
    for f, (al, be, x) in (('map_U2.npz', (3, 5, 1)), ('map_U3.npz', (5, 3, 2))):
        q = rcm.balanced(al, be, x)
        I, gs = balanced_B(al, be, x)
        nm = {**{p: f'a{i}' for i, p in enumerate(gs[0])}, gs[1][0]: 'b', **{p: f'c{i}' for i, p in enumerate(gs[2])}}
        with np.load(os.path.join(D, f), allow_pickle=False) as z: lev = z['levels']
        print(f, (al, be, x), '|', check(I, nm, list(zip(q.X, q.a)), list(zip(q.Y, q.b)), lev))
    # no 0/1 map as written: at the string where only one term S(a- c+) is 1, no output is close enough to every party
    for al, be, x in ((3, 3, 1), (3, 5, 1), (5, 3, 2)):
        I, gs = balanced_B(al, be, x); pur = gs[1][0]
        L = [((k if pur not in k else I.all-k), v) for k, v in I.c.items() if v > 0]
        R = [((k if pur not in k else I.all-k), -v) for k, v in I.c.items() if v < 0]
        t0 = frozenset(run(gs[0], 0, (al-1)//2) + run(gs[2], 0, (be+1)//2))
        e = [int(k == t0) for k, _ in L]; assert sum(e) == 1
        real = all(not (e[i] and not e[j] and L[i][0] <= L[j][0]) for i in range(len(L)) for j in range(len(L)))
        real = real and not any(e[i] and e[j] and i != j for i in range(len(L)) for j in range(len(L)))
        dist = {p: sum(int(v) * abs(e[i] - (p in k)) for i, (k, v) in enumerate(L)) for p in I.P}
        good = 0
        Y = np.array(list(product((0, 1), repeat=len(R))), dtype=np.int16) if len(R) < 18 else None
        ok = np.ones(len(Y), bool)
        for p in I.P:
            y = np.array([int(p in k) for k, _ in R]); w = np.array([int(v) for _, v in R])
            ok &= (np.abs(Y - y) @ w) <= dist[p]
        print((al, be, x), 'string', sorted(t0), 'realizable:', real, '| 0/1 outputs tried', len(Y), 'close enough to all parties:', int(ok.sum()))
