"""Symmetry-reduced linear programme for a real contraction map (arXiv:2612.19239 definition).

f:{0,1}^L->[0,1]^R, f(occurrence of party)=occurrence, |f(x)-f(x')|_beta <= alpha_n when x,x' differ in place n.
We look for an equivariant f; if any f exists the group average is one, because the constraints are convex.
Solves: minimise s with |f(x)-f(x')|_beta <= alpha_n + s.  s<=0 means true, s>0 means false.
"""
import sys, time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from common import *


def group_perms(gs, swap=()):
    """product of dihedral groups on the cyclic groups; swap = list of (g,h) equal-size groups exchanged."""
    out = []
    for combo in product(*[[(s, e) for s in range(len(g)) for e in ((1, -1) if len(g) > 2 else (1,))] for g in gs]):
        for m in range(2 ** len(swap)):
            to = list(range(len(gs)))
            for k, (g, h) in enumerate(swap):
                if m >> k & 1:
                    to[g], to[h] = h, g
            out.append({(g, i): (to[g], (s + e * i) % len(gs[g])) for g, (s, e) in enumerate(combo) for i in range(len(gs[g]))})
    return out


def solve(I, perms, verbose=True, time_limit=50, strict=False):
    L = [(k, v) for k, v in I.c.items() if v > 0]
    R = [(k, -v) for k, v in I.c.items() if v < 0]
    nl, nr = len(L), len(R)
    N = 1 << nl
    pur = I.P[-1]
    li = {k: i for i, (k, _) in enumerate(L)}
    ri = {k: i for i, (k, _) in enumerate(R)}
    X = np.arange(N, dtype=np.int64)
    acts = []
    for p in perms:
        # each perm maps sets to sets; keys are normalised to exclude the last party, which may flip bits
        def act(keys, idx):
            to, fl = [], []
            for k, _ in keys:
                im = frozenset(p[q] for q in k)
                kk = I.key(im)
                to.append(idx[kk]); fl.append(kk != im)
            return to, fl
        a, fa = act(L, li); b, fb = act(R, ri)
        for i, (k, v) in enumerate(L): assert L[a[i]][1] == v
        for i, (k, v) in enumerate(R): assert R[b[i]][1] == v
        if any(fa) or any(fb):
            raise ValueError('purifier must be fixed')
        img = np.zeros(N, dtype=np.int64)
        for i in range(nl):
            img |= ((X >> i) & 1) << a[i]
        acts.append((img, a, b))
    # orbits of (x,n)
    rep = np.arange(N * nr, dtype=np.int64).reshape(N, nr)
    for img, a, b in acts:
        inv = np.array([img * nr + b[n] for n in range(nr)]).T
        rep = np.minimum(rep, inv)
    # perms form a group, so rep is the orbit minimum
    uniq, var = np.unique(rep, return_inverse=True)
    var = var.reshape(N, nr)
    nv = len(uniq)
    # edge orbits
    ex, en = np.meshgrid(X, np.arange(nl), indexing='ij')
    m = ((ex >> en) & 1) == 0
    code = ex * nl + en
    er = np.full_like(code, N * nl)
    for img, a, b in acts:
        er = np.minimum(er, img[:, None] * nl + np.array(a)[None, :])
    keep = m & (er == code)
    xs, ns = ex[keep], en[keep]
    ne = len(xs)
    tot = nv + ne * nr + 1
    rows, cols, vals, rhs = [], [], [], []
    v0 = var[xs]; v1 = var[xs | (1 << ns)]
    e = np.arange(ne)
    for n in range(nr):
        h = nv + e * nr + n
        for sg, off in ((1, 0), (-1, 1)):
            r = (e * nr + n) * 2 + off
            rows += [r, r, r]; cols += [v0[:, n], v1[:, n], h]
            vals += [np.full(ne, sg), np.full(ne, -sg), np.full(ne, -1)]
        rows.append(2 * ne * nr + e); cols.append(h); vals.append(np.full(ne, float(R[n][1])))
    rows.append(2 * ne * nr + e); cols.append(np.full(ne, tot - 1)); vals.append(np.full(ne, -1.0))
    b = np.concatenate([np.zeros(2 * ne * nr), np.array([float(L[n][1]) for n in ns])])
    A = csr_matrix((np.concatenate(vals).astype(float), (np.concatenate(rows), np.concatenate(cols))), shape=(2 * ne * nr + ne, tot))
    lo = np.zeros(tot); hi = np.ones(tot); lo[-1] = -10; hi[-1] = 1e3
    hi[nv:-1] = 1
    for p in I.P:
        x = sum(1 << i for i, (k, _) in enumerate(L) if p in k)
        for n, (k, _) in enumerate(R):
            y = int(p in k); j = var[x, n]
            lo[j] = max(lo[j], y); hi[j] = min(hi[j], y)
            assert lo[j] <= hi[j]
    c = np.zeros(tot); c[-1] = 1
    t = time.time()
    res = linprog(c, A_ub=A, b_ub=b, bounds=np.array([lo, hi]).T, method='highs-ipm' if tot > 60000 else 'highs', options=dict(time_limit=time_limit))
    if verbose:
        print(f'  L={nl} R={nr} value vars={nv} edge orbits={ne} status={res.status} s={res.fun} time={time.time()-t:.1f}', flush=True)
    lam = None
    if res.status == 0:
        d = -res.ineqlin.marginals[2 * ne * nr:]
        lam = [(int(x), int(n), float(w)) for x, n, w in zip(xs, ns, d) if w > 1e-9]
    return res, L, R, lam, acts


if __name__ == '__main__':
    print('balanced (alpha,1;beta), purifier in B')
    for al, be, xs in [(3, 1, (2, F(9, 4))), (1, 3, (1, F(5, 4))), (3, 3, (1, F(3, 2), F(7, 4), 2))]:
        for x in xs:
            I, gs = balanced_B(al, be, x)
            # put the purifier last so the symmetry never flips it
            I.P = tuple(p for p in I.P if p != gs[1][0]) + (gs[1][0],)
            J = Ineq(I.P)
            for k, v in I.c.items(): J.add(k, v)
            assert balanced(J, gs[1][0])
            print((al, be), 'chi^C=', x)
            solve(J, group_perms(gs))
