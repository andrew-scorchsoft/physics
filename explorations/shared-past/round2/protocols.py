"""Message protocols for D262 at G=1 (PROTOCOLS.md). Run: python protocols.py  (about a minute)
python protocols.py search M seconds   runs the tree optimiser instead."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('OMP_NUM_THREADS', '1')
import itertools, sys, time, warnings
import numpy as np
from scipy.optimize import linprog, minimize
warnings.filterwarnings('ignore')
d_co = lambda s: 1 - ((s - 2 + 2 ** .5) / s) ** 2


# ---------------- Protocol 3: ask for one slot, in balanced steps ----------------
def single_test(n):
    """Rows (guess, target, vector) of the best joint test on (|k> +- T)/sqrt2, T uniform on n slots."""
    x = 1 / (2 ** .5 * (n + 1)); T = np.ones(n) / n ** .5; out = []
    for g, e in ((0, 1), (1, -1)):             # guess g is orthogonal to |k> - e T
        out.append((g, 0, np.sqrt(.5 - x * x) * np.r_[1, e * T]))
        for l in range(n):
            q = -np.ones(n) / n; q[l] += 1
            out.append((g, l + 1, np.r_[0, q] / 2 ** .5 + x / n ** .5 * np.r_[e, T]))
    return out


def tilts(A, Pp, Pm, Qp, Qm):
    t = np.clip(np.sqrt(Qm * Pp / (Qp * Pm) / A), 1 / A, 1)
    return t, 1 / (A * t), ((A * t - 1) / (A - 1) if A > 1 else 0.)


def protocol3(M, h, rounds):
    """Exact (equal, same-sign, opposite-sign) mean-of-holders error; block has h slots of each sign."""
    H, s = M // 2, 2 * h
    A = B = h; w = 1.; Pp = Pm = Qp = Qm = 1.; pk = eq = same = opp = 0.
    for _ in range(rounds):
        t, t2, sig = tilts(A, Pp, Pm, Qp, Qm)
        ww = w / t                                       # A targets, each with weight 1/(A t)
        p = ww * (Pp * Qp + B * Pm * t * Qm * t2) / s; pk += p; eq += p / (B + 1)
        ek, el = 1 / (B + 1) ** 2, 2 / (B + 1) - 1 / (B + 1) ** 2
        x2 = .5 / (B + 1) ** 2; l2k = 2 * (.5 - x2) / B; l2l = (el - l2k) / (B - 1) if B > 1 else 0
        kl, lk = ww * Pp * B * Qm * t2, ww * B * Pm * t * Qp
        opp += .5 * (kl + lk) * ((ek + el) / 2 + 1 - (ek / B + l2k) / 2)
        same += .5 * ww * B * (B - 1) * Pm * t * Qm * t2 * (el + 1 - l2l)
        if t2 > 1 - 1e-12 or sig < 1e-12: w = 0; break
        w, Pp, Pm, Qp, Qm, A = ww, Pp * sig, Pm * t, Qp, Qm * (1 - t2), A - 1
        A, B, Pp, Pm, Qp, Qm = B, A, Pm, Pp, Qm, Qp
    if w:
        assert A == B
        e, n = d_co(2 * A), 2 * A
        p = w * A * (Pp * Qp + Pm * Qm) / s; pk += p; eq += p * e
        fs, fo = (1 + e - (2 - 2 ** .5) ** 2 / n ** 2) / 2, (1 + e - 2 / n ** 2) / 2   # tester's slip may land on the copier's label
        same += w * A * (A - 1) * (Pp * Qp + Pm * Qm) * fs; opp += w * A * A * (Pp * Qm + Pm * Qp) * fo
    assert abs(pk - 1) < 1e-9
    return np.array([eq, same / (2 * h * (H - 1)) if h > 1 else 0., opp / (2 * h * H)])


def tree_check(h, rounds):
    """Whole protocol on one block (M=2h) from local Kraus operators, S included; returns G and orbit means."""
    M = 2 * h; z = np.r_[np.ones(h), -np.ones(h)]; F = np.exp(2j * np.pi * np.outer(range(M), range(M)) / M) / M ** .5
    tot = np.zeros((M,) * 3); err = np.zeros((2,) + (M,) * 3); P = np.zeros((2, 2)); I = np.eye(M)

    def leaf(w, s, a, b, kA, kB, g):
        nonlocal tot
        pr = w * np.einsum('i,j,k->ijk', abs(s) ** 2, abs(a) ** 2, abs(b) ** 2); tot += pr
        err[0] += pr * (np.arange(M) != kA)[None, :, None]; err[1] += pr * (np.arange(M) != kB)[None, None, :]
        for x in (0, 1):
            P[x, g] += w * abs(np.sum(z ** x * s * a * b)) ** 2 / M

    def read(w, da, db):
        for s in F:
            for i in np.flatnonzero(da > 1e-15):
                for j in np.flatnonzero(db > 1e-15): leaf(w, s, da * I[i], db * I[j], i, j, 0)

    def test(w, da, db, slots, rows):
        assert np.allclose(sum(np.outer(v.conj(), v) for _, _, v in rows), np.eye(len(slots)))
        for tester in (0, 1):
            dt, dc = (da, db) if tester == 0 else (db, da)
            for s in F:
                for c in F:
                    ph = np.conj(s * c); ph = ph / abs(ph)
                    for g, k, v in rows:
                        e = np.zeros(M, complex); e[slots] = v * ph[slots]
                        x = (dt * e, dc * c); k = slots[k]
                        leaf(w / 2, s, *(x if tester == 0 else x[::-1]), k, k, g)

    def split(w, da, db, who, keep):                    # harmless support check
        d = da if who == 0 else db; inn = d * np.isin(np.arange(M), keep); out = d - inn
        if out.any(): read(w, *((out, db) if who == 0 else (da, out)))
        return inn

    def go(w, da, db, U, V, r):                          # targets come from U, tails are V
        A = len(U)
        if r == 0:
            n = len(U) + len(V); u = np.ones(n) / n ** .5; zz = z[U + V] * u; R = np.eye(n) - np.outer(u, u) - np.outer(zz, zz)
            rows = [(g, k, (R[k] + 2 ** .5 * [u, zz][g] * [u, zz][g][k]) / 2 ** .5) for g in (0, 1) for k in range(n)]
            return test(w, da, db, U + V, rows)
        k0, l0 = U[0], V[0]
        t, t2, sig = tilts(A, da[k0] ** 2, da[l0] ** 2, db[k0] ** 2, db[l0] ** 2); comp = 0
        for k in U:
            L = np.zeros(M); L[U] = sig; L[V] = t; L[k] = 1; L /= A * t; comp = comp + L
            a = da * np.sqrt(L); yes = np.zeros(M); yes[k] = 1; yes[V] = t2
            no = np.zeros(M); no[U + V] = 1; no -= yes; b = db * np.sqrt(yes)
            a1 = split(w, a, b, 0, [k] + V); test(w, a1, b, [k] + V, single_test(len(V)))
            b = db * np.sqrt(np.clip(no, 0, 1)); W = [u for u in U if u != k]
            if t2 > 1 - 1e-12 or sig < 1e-12: read(w, a, b); continue
            a1 = split(w, a, b, 0, W + V); go(w, a1, b, V, W, r - 1)
        assert np.allclose(comp[U + V], 1)
    o = np.ones(M); lo, hi = list(range(h)), list(range(h, M))
    go(.5, o, o, lo, hi, rounds); go(.5, o, o, hi, lo, rounds)
    assert np.allclose(tot, 1) and np.allclose(P.sum(1), 1)
    m = err.mean(0).max(0); same = z[:, None] == z[None]; e = np.eye(M, dtype=bool)
    assert np.allclose(err.std(1), 0)                    # S's label does not matter
    f = lambda q: m[q].mean() if q.any() else 0.
    return P[0, 0] - P[1, 0], np.array([f(e), f(same & ~e), f(~same)])


def mix(cols):
    A = np.array([c[0] for c in cols]).T; n = A.shape[1]
    r = linprog(np.r_[np.zeros(n), 1], A_ub=np.c_[A, -np.ones(3)], b_ub=np.zeros(3), A_eq=[np.r_[np.ones(n), 0]],
                b_eq=[1], bounds=[(0, None)] * (n + 1))
    return r.fun, [(round(x, 3), c[1]) for x, c in zip(r.x, cols) if x > 1e-6], -r.ineqlin.marginals


def near_equal_columns(M, asked):
    """Blocks of nearly equal size; `asked` allows Protocol 3 rounds, otherwise Protocol 2 only."""
    H = M // 2; cols = []
    ms = sorted({m for m in (max(1, round(H / h)) for h in np.geomspace(1, min(H, 5 * M ** .5), 40))})
    for m in ms:
        a, q = divmod(H, m); sizes = [(a, m - q), (a + 1, q)]
        top = 2 * a - 2
        rs = {0} | ({2 * int(x) for x in np.geomspace(1, top / 2, 14)} if asked and top >= 2 else set())
        for r in rs:
            cols.append((sum(n * h / H * protocol3(M, h, r) for h, n in sizes if n), (m, r)))
    if H <= 8:                                            # every way of splitting the slots
        def parts(n, top):
            if n == 0: yield []
            for a in range(min(n, top), 0, -1):
                for rest in parts(n - a, a): yield [a] + rest
        for p in parts(H, H):
            for rs in itertools.product(*[range(0, 2 * a - 1, 2) if asked else (0,) for a in sorted(set(p))]):
                d = dict(zip(sorted(set(p)), rs))
                cols.append((sum(a / H * protocol3(M, a, d[a]) for a in p), (tuple(p), tuple(d.items()))))
    return cols


# ---------------- failed: ask for k without keeping the signs balanced ----------------
def unbalanced_ask(M, rounds):
    """A tilts to k with tails 1/M, B confirms, test, repeat on 'no'. Upper limit on G: each yes node tested optimally."""
    live, G, U = 1., 0., 0.; n = M
    for _ in range(rounds):
        x = 1 / n                                        # A: (1; x), B yes: (1; x)
        norm = 1 + (n - 1) * x; yes = (1 + (n - 1) * x * x) / norm
        psi = np.r_[1, np.full(n - 1, x)] ** 2; psi /= psi.sum()
        zz = np.r_[np.ones((n + 1) // 2), -np.ones(n // 2)]; ov = abs((psi * zz).sum())
        G += live * yes * np.sqrt(1 - ov ** 2); live *= 1 - yes
        U += (1 + (n - 1) * x) ** 2 / norm * n / n ** 2
        n -= 1
    return G + live, U / 2, live                         # generous: the rest is tested perfectly


# ---------------- separable instruments: PPT relaxation ----------------
def ppt(M, G=1.):
    """Lower limit for every separable A:B instrument after S reports a Fourier outcome (guess and both answers free)."""
    import cvxpy as cp
    h = M // 2; z = np.r_[np.ones(h), -np.ones(h)]; cl = lambda i, j: 0 if i == j else (1 if z[i] == z[j] else 2)
    n = [M, M * (h - 1), M * h]; cons = []; diag = same = pe = 0; ds = [0, 0, 0]; er = [0, 0, 0]
    for r in [(0, 0), (0, h)] + ([(0, 1)] if h > 1 else []):
        Q = cp.Variable((M, M), symmetric=True); d = cp.Variable((M, M), nonneg=True); cons.append(Q >> 0)
        for i in range(M):
            cons.append(d[i, i] == Q[i, i])
            for j in range(i): cons.append(cp.norm(cp.hstack([2 * Q[i, j], d[i, j] - d[j, i]])) <= d[i, j] + d[j, i])
        if G == 1: cons.append(Q @ z == 0)
        pe = pe + 2 * (z @ Q @ z) / M; diag = diag + 2 * cp.trace(Q) / M
        same = same + 2 * sum(Q[i, j] for i in range(M) for j in range(M) if i != j and z[i] == z[j])
        for i in range(M):
            for j in range(M):
                c = cl(i, j); e = ((i != r[0]) + (j != r[1])) / 2
                ds[c] = ds[c] + 2 * d[i, j] / n[c]; er[c] = er[c] + 2 * e * d[i, j] / n[c]
    t = cp.Variable(); cons += [diag == 1, pe <= (1 - G) / 2] + [ds[c] <= 1 for c in (1, 2) if n[c]]
    if h > 1: cons.append(same == 0)
    p = cp.Problem(cp.Minimize(t), cons + [er[c] <= t for c in range(3) if n[c]]); p.solve(solver=cp.CLARABEL)
    return p.value


# ---------------- numerical search over message trees ----------------
def search(M, seconds, shapes=None, seed=0):
    """Column generation: optimise trees for the current prices, then mix them with public coins."""
    import torch
    torch.set_num_threads(1); torch.set_default_dtype(torch.float64); C = torch.complex128
    f = M + 1
    shapes = shapes or [[(0, 3), (1, 3), (0, f), (1, f + 1)], [(0, M), (1, f + 1)], [(0, 2), (1, 3), (0, 3), (1, M), (0, M)]]
    h = M // 2; z = torch.cat([torch.ones(h), -torch.ones(h)]); sm = (z[:, None] == z[None]).double(); e = torch.eye(M)
    cls = torch.stack([e / M, (sm - e) / max(M * (h - 1), 1), (1 - sm) / (M * h)])

    def leaves(par, steps, last):
        ops = [torch.eye(M, dtype=C)[None]] * 2
        for i, (w, m) in enumerate(steps):
            out = 1 if last[w] == i else M
            K = torch.linalg.qr(torch.view_as_complex(par[i]))[0].reshape(-1, m, out, M); n = len(K)
            new = torch.einsum('hoab,hbc->hoac', K, ops[w].expand(n, -1, -1)).reshape(n * m, out, M)
            oth = ops[1 - w].expand(n, -1, -1)[:, None].expand(-1, m, -1, -1); oth = oth.reshape(n * m, -1, M)
            ops = [new, oth] if w == 0 else [oth, new]
        return ops[0][:, 0], ops[1][:, 0]

    def score(par, steps, last, lam, mu, full=False):
        a, b = leaves(par, steps, last); v = a * b
        bad = torch.stack([abs((v * z).sum(1)) ** 2, abs(v.sum(1)) ** 2]).min(0).values.sum() / M
        W = abs(a)[:, :, None] ** 2 * abs(b)[:, None, :] ** 2; X = W * torch.einsum('c,cij->ij', lam, cls)
        rA, rB = X.sum(2), X.sum(1)
        if full:
            r = torch.arange(len(a)); wA = torch.einsum('nij,cij->nci', W, cls); wB = torch.einsum('nij,cij->ncj', W, cls)
            E = (wA.sum(2) - wA[r, :, rA.argmax(1)] + wB.sum(2) - wB[r, :, rB.argmax(1)]).sum(0) / 2
            return 1 - 2 * bad.item(), E.detach().numpy()
        return (rA.sum() - rA.max(1).values.sum() + rB.sum() - rB.max(1).values.sum()) / 2 + mu * bad
    cols = near_equal_columns(M, True); start = mix(cols)[0]; rng = np.random.default_rng(seed); t0 = time.time(); k = 0
    while time.time() - t0 < seconds:
        d, use, lam = mix(cols); steps = shapes[k % len(shapes)]
        lam = np.maximum(lam + (k % 3 == 0) * .05 * rng.normal(size=3), 0); lam = torch.tensor(lam / lam.sum())
        last = {w: max(i for i, x in enumerate(steps) if x[0] == w) for w in (0, 1)}
        g = torch.Generator().manual_seed(seed + k); par = []; n = 1; sc = (.3, 1., .1)[k % 3]; k += 1
        for i, (w, m) in enumerate(steps):
            out = 1 if last[w] == i else M; X = torch.randn(n, m * out, M, 2, generator=g)
            if out == M:
                X = sc * X
                for o in range(m): X[:, o * M:(o + 1) * M, :, 0] += torch.diag_embed(2 * torch.rand(n, M, generator=g))
            par.append(X.requires_grad_()); n *= m
        o = torch.optim.Adam(par, lr=.05)
        for it in range(350):
            o.zero_grad(); score(par, steps, last, lam, 30 ** (it / 350)).backward(); o.step()
        for mu in (30., 300.):
            o = torch.optim.LBFGS(par, max_iter=200, history_size=20, line_search_fn='strong_wolfe')
            def cl():
                o.zero_grad(); L = score(par, steps, last, lam, mu); L.backward(); return L
            o.step(cl)
        G, E = score(par, steps, last, lam, 0, True)
        if G > .99995: cols.append((E, str(steps)))
    d, use, lam = mix(cols)
    print(f"  M={M}: {k} runs, start {start:.4f}, best mix {d:.4f}, prices {np.round(lam, 3)}\n    {use}")


# ---------------- alternating small steps ("buzzers") in the one-mode model ----------------
def buzz_model(L=12., low=-12., n=400):
    """min of int e^u (1-sqrt h)^2 du with int h = L (h=1 keeps the shared mode in step with the tails)."""
    u = np.linspace(low, L, n); du = u[1] - u[0]
    f = lambda lam: (1 + lam * np.exp(-u)) ** -2.
    lo, hi = 1e-6, 10.
    for _ in range(80):
        m = (lo * hi) ** .5
        if f(m).sum() * du > L: lo = m
        else: hi = m
    hh = f(m); return (np.exp(u) * (1 - np.sqrt(hh)) ** 2).sum() * du


if __name__ == '__main__':
    if len(sys.argv) > 1:
        search(int(sys.argv[2]), float(sys.argv[3])); sys.exit()
    print("1. Protocol 3 from Kraus operators against the formula (one block, M=2h)")
    for h, r in ((1, 0), (2, 0), (2, 2), (3, 2), (4, 2)):
        G, v = tree_check(h, r); w = protocol3(2 * h, h, r)
        assert abs(G - 1) < 1e-9 and np.allclose(v, w), (G, v, w)
        print(f"   M={2*h} rounds={r}: G={G:.6f} equal, same-sign, opposite-sign = {np.round(v, 5)}")
    for n in (2, 5, 16):
        rows = single_test(n); d = np.r_[1, np.full(n, n ** -.5)] / 2 ** .5
        assert np.allclose(sum(np.outer(v, v) for *_, v in rows), np.eye(n + 1))
        assert np.isclose(1 - sum((d[k] * v[k]) ** 2 for _, k, v in rows), 1 / (n + 1))
    print("2. Best public-coin mixes at G=1 (delta, and delta*sqrt(M))")
    for M in (4, 6, 8, 12, 16, 64, 256, 1024, 4096, 2 ** 14, 2 ** 16):
        a, ua, _ = mix(near_equal_columns(M, False)); b, ub, _ = mix(near_equal_columns(M, True))
        print(f"   M={M}: blocks only {a:.4f} ({a*M**.5:.3f})   with asking {b:.4f} ({b*M**.5:.3f})   {ub if M < 20 else ''}")
        for c, _ in near_equal_columns(M, True):          # Theorem 9 as a control
            e, U = c[0], max(c); assert 2 * e + 4 * np.sqrt(10 * e * U * M) >= 1
    print("3. Unbalanced asking: generous G, unequal-label error, weight left")
    for M in (16, 64, 256, 1024): print("  ", M, np.round(unbalanced_ask(M, int(np.log2(M))), 4))
    print("4. One-mode model of alternating small steps: least price", round(buzz_model(), 4), "against 1 for one step; 1/e =", round(np.exp(-1), 4))
    print("5. Separable instruments: PPT lower limit")
    for M in (4, 6, 8, 12): v = ppt(M); print(f"   M={M}: {v:.4f}  M*delta={M*v:.3f}", end='')
    print(f"\n   G=0.95, M=4, 6: {ppt(4, .95):.4f} {ppt(6, .95):.4f}")
    print("6. Short tree search (longer runs are quoted in PROTOCOLS.md)"); search(4, 12)
