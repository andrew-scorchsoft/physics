"""Real contraction maps by linear programme, with exact certificates. Written from scratch.

An inequality is a pair of dicts {frozenset of parties: coefficient}. Parties are strings and one is
the purifier; any term containing the purifier is replaced by its complement. By arXiv:2612.19239 the
inequality is true exactly when f: {0,1}^L -> [0,1]^R exists with f(x_i) = y_i and
sum_n beta_n |f(x)_n - f(x')_n| <= alpha_k whenever x, x' differ only in bit k.
If a map exists, averaging over the symmetry group gives an equivariant one, f(gx) = g f(x), so
the unknowns are orbits of (string, right-hand term).
"""
from fractions import Fraction as F
from itertools import product
import numpy as np, time
import scipy.sparse as sp
from scipy.optimize import linprog


class Ineq:
    def __init__(self, parties, purifier, lhs, rhs, gens=()):
        self.parties, self.pur = list(parties), purifier
        full = frozenset(parties)

        def clean(d):
            out = {}
            for s, c in d:
                s = frozenset(s)
                if purifier in s:
                    s = full - s
                if s:
                    out[s] = out.get(s, F(0)) + F(c)
            return out
        l, r = clean(lhs), clean(rhs)
        for s in set(l) & set(r):
            m = min(l[s], r[s])
            l[s] -= m
            r[s] -= m
        for d in (l, r):
            for s in [s for s in d if d[s] < 0]:
                o = r if d is l else l
                o[s] = o.get(s, F(0)) - d.pop(s)
        self.l = {s: c for s, c in l.items() if c}
        self.r = {s: c for s, c in r.items() if c}
        key = lambda s: (len(s), sorted(s))
        self.X, self.Y = sorted(self.l, key=key), sorted(self.r, key=key)
        self.a = [self.l[s] for s in self.X]
        self.b = [self.r[s] for s in self.Y]
        self.L, self.R = len(self.X), len(self.Y)
        self.x = {p: sum(1 << n for n, s in enumerate(self.X) if p in s) for p in parties}
        self.y = {p: [int(p in s) for s in self.Y] for p in parties}
        self.group = self._group(gens)

    def _group(self, gens):
        """Elements as (permutation of X indices, permutation of Y indices). Generators are dicts on
        parties that fix the purifier."""
        gi = []
        for g in gens:
            h = lambda s: frozenset(g.get(p, p) for p in s)
            assert g.get(self.pur, self.pur) == self.pur
            gx = tuple(self.X.index(h(s)) for s in self.X)
            gy = tuple(self.Y.index(h(s)) for s in self.Y)
            assert all(self.a[i] == self.a[j] for i, j in enumerate(gx))
            assert all(self.b[i] == self.b[j] for i, j in enumerate(gy))
            gi.append((gx, gy))
        e = (tuple(range(self.L)), tuple(range(self.R)))
        G, todo = {e}, [e]
        while todo:
            u = todo.pop()
            for g in gi:
                w = (tuple(g[0][i] for i in u[0]), tuple(g[1][i] for i in u[1]))
                if w not in G:
                    G.add(w)
                    todo.append(w)
        return sorted(G)

    def act(self, gx, xs):
        out = np.zeros_like(xs)
        for i, j in enumerate(gx):
            out |= ((xs >> i) & 1) << j
        return out

    def orbits(self):
        """rep[x] = smallest string in the orbit; via[x] = index of g with g(rep) = x."""
        N = 1 << self.L
        xs = np.arange(N, dtype=np.int64)
        rep = xs.copy()
        img = [self.act(g[0], xs) for g in self.group]
        for im in img:
            np.minimum(rep, im, out=rep)
        via = np.full(N, -1)
        reps = np.unique(rep)
        for k, im in enumerate(img):
            via[im[reps]] = k
        # stabilisers
        stab = {int(r): [] for r in reps}
        for k, im in enumerate(img):
            for r in reps[im[reps] == reps]:
                stab[int(r)].append(k)
        return rep, via, reps, stab

    def setup(self):
        rep, via, reps, stab = self.orbits()
        self.rep, self.via, self.reps = rep, via, reps
        gy = [g[1] for g in self.group]
        inv = []
        for g in gy:
            h = [0] * self.R
            for i, j in enumerate(g):
                h[j] = i
            inv.append(h)
        nv = 0
        base = {}
        for r in reps:
            r = int(r)
            lab = [-1] * self.R
            for n in range(self.R):
                if lab[n] < 0:
                    for k in stab[r]:
                        lab[gy[k][n]] = nv
                    nv += 1
            base[r] = lab
        self.nv, self.base, self.inv = nv, base, inv
        edges = {}
        for r in reps:
            r = int(r)
            seen = set()
            for k in range(self.L):
                if k in seen:
                    continue
                for s in stab[r]:
                    seen.add(self.group[s][0][k])
                y = r ^ (1 << k)
                if rep[y] < r:      # the same edge is met from the other end
                    continue
                edges[(r, k)] = y
        self.edges = edges
        fix = {}
        for p in self.parties:
            for n, v in enumerate(self.vars(self.x[p])):
                assert fix.get(v, self.y[p][n]) == self.y[p][n], "two parties clash"
                fix[v] = self.y[p][n]
        self.fix = fix
        return self

    def vars(self, x):
        """LP variable for f(x)_n, n = 0..R-1."""
        b, h = self.base[int(self.rep[x])], self.inv[self.via[x]]
        return [b[h[n]] for n in range(self.R)]

    def rows(self):
        out = []
        for (r, k), y in self.edges.items():
            u, w = self.vars(r), self.vars(y)
            t = {}
            for n in range(self.R):
                if u[n] != w[n]:
                    key = (min(u[n], w[n]), max(u[n], w[n]))
                    t[key] = t.get(key, 0) + self.b[n]
            out.append((r, k, t))
        return out

    def solve(self, scale=False, method="highs", objective=None, limit=80, options=None):
        """Feasibility (scale=False), or the least rho with sum beta|df| <= rho alpha (scale=True)."""
        rows = self.rows()
        I, J, V, rhs = [], [], [], []
        m, h = 0, self.nv
        budget = []
        for (r, k, t) in rows:
            tot, rowt = 0, []
            for (u, w), c in t.items():
                fu, fw = self.fix.get(u), self.fix.get(w)
                if fu is not None and fw is not None:
                    tot += c * abs(fu - fw)
                    continue
                for s in (1, -1):
                    I += [m, m, m]; J += [u, w, h]; V += [s, -s, -1]; rhs.append(0.); m += 1
                rowt.append((h, float(c)))
                h += 1
            for q, c in rowt:
                I.append(m); J.append(q); V.append(c)
            budget.append(m)
            rhs.append(-float(tot) if scale else float(self.a[k]) - float(tot))
            m += 1
        n = h + (1 if scale else 0)
        if scale:
            for (r, k, t), q in zip(rows, budget):
                I.append(q); J.append(h); V.append(-float(self.a[k]))
        A = sp.csr_matrix((V, (I, J)), shape=(m, n))
        lo, hi = np.zeros(n), np.ones(n)
        hi[self.nv:] = np.inf
        for v, c in self.fix.items():
            lo[v] = hi[v] = c
        c = np.zeros(n)
        if scale:
            c[h] = 1
        elif objective is not None:
            c[:self.nv] = objective
        t0 = time.time()
        opt = {"time_limit": limit}
        opt.update(options or {})
        res = linprog(c, A_ub=A, b_ub=np.array(rhs), bounds=np.stack([lo, hi], 1), method=method, options=opt)
        res.size, res.secs = A.shape, time.time() - t0
        if res.x is not None:
            res.f = res.x[:self.nv]
            if scale:
                res.lam = {(r, k): -res.ineqlin.marginals[q] for (r, k, t), q in zip(rows, budget)}
        return res

    # ---------- exact checks ----------
    def check_map(self, vals):
        """vals: Fraction for each orbit variable. Checks the full cube, not only representatives."""
        for v, c in self.fix.items():
            if vals[v] != c:
                return False, "boundary"
        if any(v < 0 or v > 1 for v in vals):
            return False, "range"
        from math import lcm
        D = lcm(*[v.denominator for v in vals], *[b.denominator for b in self.b], *[a.denominator for a in self.a])
        iv = np.array([int(v * D) for v in vals], dtype=object)
        assert D < 10**6
        iv = iv.astype(np.int64)
        N = 1 << self.L
        f = np.empty((N, self.R), dtype=np.int64)
        for x in range(N):
            f[x] = iv[self.vars(x)]
        b = np.array([int(b * D) for b in self.b], dtype=np.int64)
        xs = np.arange(N)
        for k in range(self.L):
            lo = xs[(xs >> k) & 1 == 0]
            d = np.abs(f[lo] - f[lo | (1 << k)]) @ b
            if d.max() > int(self.a[k] * D) * D:
                return False, "bit %d" % k
        for p in self.parties:
            if list(f[self.x[p]]) != [D * v for v in self.y[p]]:
                return False, "party " + p
        return True, "all %d edges" % (self.L << (self.L - 1))

    def rationalise(self, f, dens=(1, 2, 3, 4, 5, 6, 8, 10, 12, 24, 60)):
        for d in dens:
            v = [F(round(float(t) * d), d) for t in f]
            v = [min(max(t, F(0)), F(1)) for t in v]
            ok = self.check_map(v)
            if ok[0]:
                return d, v
        return None, None


def cyc(n, k, i):
    return [(i + j) % n for j in range(k)]


def dihedral(names):
    n = len(names)
    if n == 1:
        return []
    return [{names[i]: names[(i + 1) % n] for i in range(n)}, {names[i]: names[-i % n] for i in range(n)}]


def balanced(al, be, chi, purifier="b"):
    """(al,1;be) with chi^C = chi, purifier in B: chi^A = -(al-chi), chi^B = al-chi."""
    A, C = ["a%d" % i for i in range(al)], ["c%d" % i for i in range(be)]
    lhs, rhs = [], []
    for i, j in product(range(al), range(be)):
        ap, am = [A[q] for q in cyc(al, (al + 1) // 2, i)], [A[q] for q in cyc(al, (al - 1) // 2, i)]
        cm = [C[q] for q in cyc(be, (be - 1) // 2, j)]
        lhs.append((ap + ["b"] + cm, 1))
        rhs.append((am + cm, 1))
    chi = F(chi)
    lhs.append((A, al - chi))
    rhs += [(["b"], al - chi), (C, chi)]
    return Ineq(A + C + ["b"], purifier, lhs, rhs, dihedral(A) + dihedral(C))


def superbal(a1, a2, be):
    """Superbalanced (a1,a2;be); purifier is the last c (so only symmetries fixing it are used)."""
    A, B, C = ["a%d" % i for i in range(a1)], ["b%d" % i for i in range(a2)], ["c%d" % i for i in range(be)]
    lhs, rhs = [], []
    w = lambda G, k, i: [G[q] for q in cyc(len(G), k, i)]
    for i, j, k in product(range(a1), range(a2), range(be)):
        cm = w(C, (be - 1) // 2, k)
        lhs.append((w(A, (a1 + 1) // 2, i) + w(B, (a2 + 1) // 2, j) + cm, 1))
        rhs.append((w(A, (a1 - 1) // 2, i) + w(B, (a2 - 1) // 2, j) + cm, 1))
    d = F(a1 - a2, 2)
    lhs.append((A, d))
    rhs += [(B, d), (C, F(a1 + a2, 2))]
    return Ineq(A + B + C, C[-1], lhs, rhs, dihedral(A) + dihedral(B))


def U1(t=1):
    """(3,3,1;1): U1 at t=1; family = (t=1 form) + (1-t)*MMI, see REPORT.md."""
    A, B = ["a0", "a1", "a2"], ["b0", "b1", "b2"]
    lhs, rhs = [], []
    for i, j in product(range(3), repeat=2):
        lhs.append(([A[i], A[(i + 1) % 3], B[j], B[(j + 1) % 3], "c"], 1))
        rhs.append(([A[i], B[j]], 1))
    lhs += [(A, 1), (B, 1), (A + B, 2)]
    rhs += [(A + ["c"], 1), (A + ["d"], 1), (["c"], 2), (["d"], 5)]
    # add (1-t) copies of MMI on A,B,c,d (d purifier): AB+Ac+Bc-A-B-c-ABc
    s = 1 - F(t)
    lhs += [(A + B, s), (A + ["c"], s), (B + ["c"], s)]
    rhs += [(A, s), (B, s), (["c"], s), (A + B + ["c"], s)]
    sw = {**{A[i]: B[i] for i in range(3)}, **{B[i]: A[i] for i in range(3)}}
    return Ineq(A + B + ["c", "d"], "d", lhs, rhs, dihedral(A) + dihedral(B) + [sw])


# ---------- breaking graphs ----------
def mincut(n, edges, S, T):
    """Exact max flow (Dinic, integer capacities) between vertex sets S and T."""
    adj = [[] for _ in range(n + 2)]
    to, cap = [], []

    def add(u, v, c1, c2):
        adj[u].append(len(to)); to.append(v); cap.append(c1)
        adj[v].append(len(to)); to.append(u); cap.append(c2)
    big = sum(c for _, _, c in edges) + 1
    for u, v, c in edges:
        add(u, v, c, c)
    for u in S:
        add(n, u, big, 0)
    for u in T:
        add(u, n + 1, big, 0)
    flow = 0
    while True:
        lev = [-1] * (n + 2); lev[n] = 0; q = [n]
        for u in q:
            for e in adj[u]:
                if cap[e] > 0 and lev[to[e]] < 0:
                    lev[to[e]] = lev[u] + 1; q.append(to[e])
        if lev[n + 1] < 0:
            return flow
        it = [0] * (n + 2)
        while True:
            path, u = [], n
            while u != n + 1:
                while it[u] < len(adj[u]):
                    e = adj[u][it[u]]
                    if cap[e] > 0 and lev[to[e]] == lev[u] + 1:
                        break
                    it[u] += 1
                else:
                    if not path:
                        u = None
                        break
                    e = path.pop(); u = to[e ^ 1]; it[u] += 1
                    continue
                path.append(e); u = to[e]
            if u is None:
                break
            c = min(cap[e] for e in path)
            for e in path:
                cap[e] -= c; cap[e ^ 1] += c
            flow += c


def graph_gap(q, edges, place):
    """edges: (u, v, integer weight) on hashable vertices; place: party -> vertex. Returns (lhs, rhs) exactly."""
    vs = sorted({u for e in edges for u in e[:2]} | set(place.values()), key=str)
    ix = {v: i for i, v in enumerate(vs)}
    E = [(ix[u], ix[v], int(w)) for u, v, w in edges]

    def S(s):
        return mincut(len(vs), E, {ix[place[p]] for p in s}, {ix[place[p]] for p in q.parties if p not in s})
    return sum(c * S(s) for s, c in q.l.items()), sum(c * S(s) for s, c in q.r.items())


def graph_from_dual(q, lam, scale=1):
    """Spread orbit weights evenly over the cube edges of each orbit, then round to integers."""
    out = {}
    for (r, k), w in lam.items():
        if w <= 1e-9:
            continue
        orb = set()
        for gx, _ in q.group:
            u = int(q.act(gx, np.array([r]))[0]); v = int(q.act(gx, np.array([r ^ (1 << k)]))[0])
            orb.add((min(u, v), max(u, v)))
        for e in orb:
            out[e] = out.get(e, 0) + w / len(orb)
    m = min(out.values())
    return out, m
