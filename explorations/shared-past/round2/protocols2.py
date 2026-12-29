"""Many overlapping phase patterns for D262 (PROTOCOLS2.md).
python protocols2.py            all short checks, one process (about a minute; parts 3-4 need torch)
python protocols2.py game N shape seeds steps lam_over_n     whole-task tree search, e.g. game 8 2,2,2 5 1200 .4
python protocols2.py cold N shape seeds steps                shared-pattern search from random starts"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('OMP_NUM_THREADS', '1')
import math, sys, time
import numpy as np
rng = np.random.default_rng(1)
Hc = lambda M: M.conj().swapaxes(-1, -2)


def cg(*s): return rng.normal(size=s) + 1j * rng.normal(size=s)


def tail_mass(R, it=6):
    """Least 'wrong label' mass found over decompositions of R^dag R (an upper estimate of L)."""
    pol = lambda M: (lambda u: u[0] @ u[2])(np.linalg.svd(M))
    U = pol(Hc(R))
    for _ in range(it):
        U = pol(np.einsum('...ij,...ji->...i', U, R)[..., :, None] * Hc(R))
    d = np.einsum('...ij,...ji->...i', U, R)
    return (abs(R) ** 2).sum((-1, -2)) - (abs(d) ** 2).sum(-1)


def flat_bases(n):
    """n flat bases (quadratic phases); mutually unbiased when n is an odd prime."""
    x = np.arange(n)
    return np.array([[np.exp(2j * np.pi * (a * x * x + b * x) / n) / n ** .5 for b in range(n)] for a in range(n)])


# ---------------- 1. the two price inequalities on random and on purposeful trees ----------------
def check_prices(n, trees=60, depth=5):
    F = flat_bases(n)[0]; I = np.eye(n); worst = [0., 0.]; gmin = 9.
    for t in range(trees):
        nodes = [(I + 0j, I + 0j)]; T = F[1]; TT = np.outer(T.conj(), T)
        for d in range(depth):
            new = []
            for A, B in nodes:
                X, pat = (A, TT) if d % 2 == 0 else (B, TT.conj())
                kind = t % 3
                if kind == 0: K = I + rng.uniform(0, 1.5) * cg(2, n, n) / n ** .5
                elif kind == 1:                      # push on one pattern
                    f, g = rng.uniform(.6, 1), rng.uniform(.05, .6)
                    K = np.array([f ** .5 * pat + g ** .5 * (I - pat), (1 - f) ** .5 * pat + (1 - g) ** .5 * (I - pat)])
                else:                                # label questions mixed with noise
                    m = rng.uniform(size=n); K = np.array([np.diag(m ** .5), np.diag((1 - m) ** .5)]) + .2 * cg(2, n, n) / n ** .5
                N = np.linalg.inv(np.linalg.cholesky(sum(Hc(k) @ k for k in K)))
                for k in K:
                    Y = k @ Hc(N) @ X; new.append((Y, B) if d % 2 == 0 else (A, Y))
            nodes = new
        A, B = map(np.array, zip(*nodes)); P, Q = Hc(A) @ A, Hc(B) @ B
        a, b = np.trace(P, axis1=1, axis2=2).real, np.trace(Q, axis1=1, axis2=2).real; S = a * b
        assert abs(S.sum() - n * n) < 1e-8 * n * n
        dam = (tail_mass(A) * b + tail_mass(B) * a).sum() / n ** 2
        V = n * (P * Q).sum((1, 2)).real
        al = np.einsum('jx,vxy,jy->vj', F.conj(), P, F).real; be = np.einsum('jx,vxy,jy->vj', F, Q, F.conj()).real
        VB = n * (al * be).sum(1)
        assert abs(V.sum() - n * n) < 1e-7 * n * n and abs(VB.sum() - n * n) < 1e-7 * n * n
        nf = lambda P, a: ((np.sqrt(np.einsum('vii->vi', P).real.clip(0) * n / a[:, None]) - 1) ** 2).mean(1)
        h = (S * (nf(P, a) + nf(Q, b))).sum() / n ** 2
        phi, phiB = np.maximum(V - S, 0).sum() / n ** 2, np.maximum(VB - S, 0).sum() / n ** 2
        worst = [max(worst[0], phiB / dam), max(worst[1], phi / (18 * dam + 12 * h))]
        g = lambda M: (lambda e, v: (v * (2 * np.sqrt(e.clip(0)) / (1 + np.sqrt(e.clip(0))))[..., None, :]) @ Hc(v))(*np.linalg.eigh(M))
        gP, gQ = g(P * (n / a)[:, None, None]), g(Q * (n / b)[:, None, None])
        J = S / n * (gP * gQ).sum((1, 2)).real
        loss = (S * (2 - np.trace(gP, axis1=1, axis2=2).real / n - np.trace(gQ, axis1=1, axis2=2).real / n)).sum()
        gmin = min(gmin, (2 * loss - (n * n - J.sum())) / n ** 2)
        assert np.all(J <= np.minimum(S, S ** .75 * V.clip(0) ** .25) + 1e-7 * n * n)
    assert worst[0] <= 24 and worst[1] <= 1 and gmin > -1e-7
    return worst, gmin


# ---------------- 2. weak-measurement walks with different rules for the direction ----------------
def walk(n, rule, eps=.5, steps=160, N=3000, lo=.15, kap=4.):
    """Price of a shared pattern (see `score`) for alternate two-outcome weak measurements."""
    A = np.broadcast_to(np.eye(n, dtype=complex), (N, n, n)).copy(); B = A.copy(); live = np.ones(N, bool)
    mb = flat_bases(n); T0 = mb[rng.integers(n, size=N) if rule == 'any flat basis' else 0, rng.integers(n, size=N)]

    def stat(A, B):
        a, b = (abs(A) ** 2).sum((1, 2)), (abs(B) ** 2).sum((1, 2)); P, Q = Hc(A) @ A, Hc(B) @ B
        F = (P * Q).sum((1, 2)).real; w = np.einsum('aii,aii->a', P, Q).real
        return n * (F - n / kap * w) / (a * b), P / a[:, None, None], Q / b[:, None, None], a, b
    for s in range(steps):
        i = np.flatnonzero(live)
        if not len(i): break
        sc, P, Q, a, b = stat(A[i], B[i])
        if rule == 'redrawn':
            f = (np.einsum('bjx,axy,bjy->abj', mb.conj(), P, mb).real * np.einsum('bjx,axy,bjy->abj', mb, Q, mb.conj()).real)
            f = ((f * n * n) ** 2).reshape(len(i), -1); f /= f.sum(1, keepdims=True)
            T = mb.reshape(-1, n)[(f.cumsum(1) > rng.random((len(i), 1))).argmax(1)]
        elif rule == 'turning':
            if s < 2: T = cg(len(i), n)
            else:
                R = A[i]; v = np.linalg.eigh(R @ Q.conj() @ Hc(R))[1][:, :, -1:]
                T = np.linalg.solve(R + 1e-12 * np.eye(n), v)[:, :, 0]
            T = T / np.linalg.norm(T, axis=1)[:, None]
        else: T = T0[i]
        X, t = (A, T) if s % 2 == 0 else (B, T.conj())
        y = np.einsum('aij,aj->ai', X[i], t); y /= np.linalg.norm(y, axis=1)[:, None] + 1e-300
        row = np.einsum('ai,aij->aj', y.conj(), X[i]); q = (abs(row) ** 2).sum(1) / (abs(X[i]) ** 2).sum((1, 2))
        sg = np.where(rng.random(len(i)) < .5 * (1 + eps * q), 1, -1)
        X[i] += ((np.sqrt(1 + eps * sg) - 1)[:, None] * y)[:, :, None] * row[:, None, :]
        X[i] /= np.sqrt((abs(X[i]) ** 2).sum((1, 2)))[:, None, None]
        sc, P, Q, a, b = stat(A[i], B[i])
        if rule == 'turning': f = np.linalg.eigvalsh(A[i] @ Q.conj() @ Hc(A[i]) / a[:, None, None])[:, -1] * n * n
        else: f = (np.einsum('ax,axy,ay->a', T.conj(), P, T) * np.einsum('ax,axy,ay->a', T, Q, T.conj())).real * n * n
        live[i[(sc > n * .5) | ((f < lo) & (rule != 'redrawn'))]] = False
    sc, P, Q, a, b = stat(A, B); good = sc > 1
    d = np.where(good, 2, np.minimum(tail_mass(A) / a + tail_mass(B) / b, 2)); g = np.where(good, sc, 0.)
    return d.mean() / max(g.mean(), 1e-9), good.sum(), live.mean()


# ---------------- 3-4. tree optimisation (torch) ----------------
def torch_part():
    import torch
    torch.set_num_threads(1); torch.set_default_dtype(torch.float64)
    C = torch.complex128
    rnd = lambda *s, g: torch.view_as_complex(torch.randn(*s, 2, generator=g))

    def polar(M):
        U, _, V = torch.linalg.svd(M); return U @ V

    def Lm(R, it=4):                                 # gradient at the best decomposition found
        with torch.no_grad():
            U = polar(R.mH)
            for _ in range(it): U = polar((U @ R).diagonal(dim1=-2, dim2=-1)[..., :, None] * R.mH)
        return (R.abs() ** 2).sum((-1, -2)) - ((U @ R).diagonal(dim1=-2, dim2=-1).abs() ** 2).sum(-1)

    def ratio(S, sc, bad, rho):
        good = (2 * S - rho * sc < bad) & (sc > 0)
        return torch.where(good, 2 * S, bad).sum(), torch.where(good, sc, 0 * sc).sum(), bool(good.any())

    def one_mode(s, N, depth, seeds=3, kap=4.):
        """Best binary tree whose operators are all a mix of one pattern and 'the rest', on s labels."""
        from scipy.optimize import minimize
        L = lambda x: (1 - 1 / s) * (torch.sqrt(x[:, 0] + 1e-300) - torch.sqrt(x[:, 1] + 1e-300)) ** 2
        size = 2 ** depth; best = (99., None)            # x: first holder's two log-weights, then two shares per node

        def f(x):
            x = torch.tensor(x, requires_grad=True); a = torch.exp(x[:2])[None]; a = a * s / (a[0, 0] + (s - 1) * a[0, 1]); b = torch.ones(1, 2)
            for k in range(1, depth):
                q = x[2 ** k:2 ** (k + 1)].reshape(-1, 2); w = torch.stack([torch.sigmoid(q), torch.sigmoid(-q)], 1)
                if k % 2 == 0: a = (a[:, None] * w).reshape(-1, 2); b = b.repeat_interleave(2, 0)
                else: b = (b[:, None] * w).reshape(-1, 2); a = a.repeat_interleave(2, 0)
            S1, S2 = a[:, 0] + (s - 1) * a[:, 1], b[:, 0] + (s - 1) * b[:, 1]; S = S1 * S2
            G = (N * (a[:, 0] * b[:, 0] + (s - 1) * a[:, 1] * b[:, 1]) - N * N / s * S / kap)[0]; bad = L(a) * S2 + L(b) * S1
            if G <= 0: return 1e3, np.zeros(size)
            l = torch.log(2 * S[0] + bad[1:].sum()) - torch.log(G); l.backward(); return float(l.detach()), x.grad.numpy().copy()
        for sd in range(seeds):
            r = min(.7, s ** (-2 / depth) * (1, .5, 1.5)[sd % 3])
            x0 = np.r_[1, 1 + math.log(r), np.tile([1.5, math.log(r / (1 - r))], size // 2 - 1)] + .2 * np.random.default_rng(sd).normal(size=size)
            o = minimize(f, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=3000, maxfun=6000, ftol=1e-13))
            if o.fun < 100 and math.exp(o.fun) < best[0]: best = (math.exp(o.fun), torch.tensor(o.x))
        return best

    def leaves(K, s, N, kap=4.):
        """K[0]: the first holder's step, its pattern fixed by random phases; then binary steps, in turn."""
        A = K[0] / ((K[0].abs() ** 2).sum() / s) ** .5; B = torch.eye(s).to(C)[None]
        for j, X in enumerate(K[1:]):
            m, b = X.shape[:2]; Y = X.reshape(m, b * s, s)
            V = (Y @ torch.linalg.inv(torch.linalg.cholesky(Y.mH @ Y)).mH).reshape(m, b, s, s)
            mv, st = (B, A) if j % 2 == 0 else (A, B)
            mv = (V @ mv[:, None]).reshape(-1, s, s); st = st[:, None].expand(m, b, s, s).reshape(-1, s, s)
            A, B = (st, mv) if j % 2 == 0 else (mv, st)
        a, b = (A.abs() ** 2).sum((-1, -2)), (B.abs() ** 2).sum((-1, -2)); P, Q = A.mH @ A, B.mH @ B
        F = (P * Q).sum((-1, -2)).real; w = (P * Q).diagonal(dim1=-2, dim2=-1).real.sum(-1)
        return a * b, N * (F - N / kap * w), Lm(A) * b + Lm(B) * a

    def descend(K, s, N, steps, lr, rho=3.):
        [x.requires_grad_(True) for x in K]; o = torch.optim.Adam(K, lr=lr); best = 99.; first = None
        for i in range(steps):
            for q in o.param_groups: q['lr'] = lr * min(1, 2 * (1 - i / steps) + .02)
            S, sc, bad = leaves(K, s, N); D, G, ok = ratio(S, sc, bad, min(best, rho))
            if not ok:                               # nothing shared yet: first make one node count
                rho *= 1.3; o.zero_grad(); (-(sc / S).max()).backward(); o.step(); continue
            v = float((D / G).detach()); first = first or v; best = min(best, v)
            o.zero_grad(); (torch.log(D) - torch.log(G)).backward(); o.step()
        return first, best

    def near_one_mode(N, s, depth, noise, steps, seed=1):
        r, p = one_mode(s, N, depth)
        g = torch.Generator().manual_seed(seed); T = torch.exp(2j * np.pi * torch.rand(s, generator=g)).to(C) / s ** .5
        TT = torch.outer(T.conj(), T); O = torch.eye(s).to(C) - TT; sg = torch.sigmoid
        mu = lambda M: M + noise / s ** .5 * M @ rnd(*M.shape, g=g)
        f = torch.exp(p[:2]); K = [mu((f[0] ** .5 * TT + f[1] ** .5 * O)[None])]
        for i in range(1, depth):
            F = TT if i % 2 == 0 else TT.conj(); R = O if i % 2 == 0 else O.conj()
            K.append(mu(torch.stack([torch.stack([sg(e * v[0]) ** .5 * F + sg(e * v[1]) ** .5 * R for e in (1, -1)]) for v in p[2 ** i:2 ** (i + 1)].reshape(-1, 2)])))
        return (r, *descend(K, s, N, steps, .004))

    def cold(n, shape, seed, steps):
        g = torch.Generator().manual_seed(seed); T = torch.exp(2j * np.pi * torch.rand(n, generator=g)).to(C) / n ** .5
        TT = torch.outer(T.conj(), T); I = torch.eye(n).to(C); rise = (1.3, 2, n ** .5)[seed % 3]; nz = (.05, .3)[seed % 2] / n ** .5
        K = [(I + (rise - 1) * TT + nz * rnd(n, n, g=g))[None]]; m = 1
        for i, b in enumerate(shape):
            t = TT.conj() if i % 2 == 0 else TT
            K.append(torch.stack([I * .7 + (rise - 1 if j == 0 else -.35) * t for j in range(b)])[None].repeat(m, 1, 1, 1) + nz * rnd(m, b, n, n, g=g)); m *= b
        return descend(K, n, n, steps, .02)[1]

    def game(n, shape, seed, lam, steps, b0=2):
        """Whole task on one block, both errors charged and the test forced to be certain. Two holders (S merged)."""
        g = torch.Generator().manual_seed(seed); m = 2 * n; z = torch.cat([torch.ones(n // 2), -torch.ones(n // 2)]).to(C)
        I = torch.eye(n).to(C); K0 = rnd(b0, n, n, g=g) * .3 + I; N = b0; Xs = []
        for b in shape: Xs.append(I[None, None].repeat(N, b, 1, 1) + .7 * rnd(N, b, n, n, g=g)); N *= b
        Y, Z = rnd(N, m, n, g=g), rnd(N * m, m, n, g=g); par = [K0, *Xs, Y, Z]; [q.requires_grad_(True) for q in par]
        iso = lambda X: torch.linalg.qr(X)[0]

        def costs():
            p = (K0.abs() ** 2).sum((0, 1)); w = torch.cat([p[:n // 2].mean().expand(n // 2), p[n // 2:].mean().expand(n // 2)]) ** -.5
            A = K0 * w; B = I[None].expand(b0, n, n); who = 1
            for X in Xs:
                k, b = X.shape[:2]; V = iso(X.reshape(k, b * n, n)).reshape(k, b, n, n)
                mv, st = (B, A) if who else (A, B)
                mv = (V @ mv[:, None]).reshape(-1, n, n); st = st[:, None].expand(k, b, n, n).reshape(-1, n, n)
                A, B = (st, mv) if who else (mv, st); who = 1 - who
            F, G = (B, A) if who else (A, B); a = iso(Y) @ F; b = iso(Z).reshape(len(F), m, m, n) @ G[:, None]
            a = a[:, :, None].expand_as(b); r = a * b; w = r.abs() ** 2
            t = torch.minimum(r.sum(-1).abs() ** 2, (r * z).sum(-1).abs() ** 2).sum() / n; E = U = 0.
            for p, q in ((a.abs() ** 2, b.abs() ** 2), (b.abs() ** 2, a.abs() ** 2)):
                un = p * (q.sum(-1, keepdim=True) - q); k = (lam / n * w + un / (n * (n - 1))).argmax(-1, keepdim=True)
                E = E + (w.sum() - w.gather(-1, k).sum()) / n / 2; U = U + (un.sum() - un.gather(-1, k).sum()) / (n * (n - 1)) / 2
            return t, E, U
        o = torch.optim.Adam(par, lr=.03)
        for i in range(steps):
            f = i / steps
            for q in o.param_groups: q['lr'] = .03 * (1 if f < .6 else (1 - f) / .4 + .01)
            t, E, U = costs(); o.zero_grad(); (lam * E + U + 3 * lam * 100 ** min(1, 1.3 * f) * t).backward(); o.step()
        t, E, U = (float(x.detach()) for x in costs()); return lam * E + U, t, E, U
    return one_mode, near_one_mode, cold, game


def protocol3_block(n):
    """One whole block, Protocol 3: (n e, u, asks) at the number of asks with the least u."""
    from protocols import protocol3
    out = []
    for r in sorted({0, 2, *[2 * int(x) for x in np.geomspace(1, max(1, min(n / 2 - 1, 3 * n ** .5)), 14)]}):
        if r > max(0, n - 2): continue
        e, s, o = protocol3(n, n // 2, r); out.append((((n / 2 - 1) * s + n / 2 * o) / (n - 1), n * e, r))
    u, e, r = min(out); return e, u, r


if __name__ == '__main__':
    t0 = time.time(); arg = sys.argv[1:]
    if arg:
        n, shape, seeds, steps = int(arg[1]), tuple(map(int, arg[2].split(','))), int(arg[3]), int(arg[4])
        _, _, cold, game = torch_part()
        for s in range(seeds):
            print(s, np.round(game(n, shape, s, float(arg[5]) * n, steps) if arg[0] == 'game' else cold(n, shape, s, steps), 5), '%.0fs' % (time.time() - t0), flush=True)
        sys.exit()
    print('1. price inequalities on random trees: largest phi_B/D (bound 24), largest phi/(18D+12h) (bound 1), least slack')
    for n in (4, 8, 16): print('  ', n, *check_prices(n))
    print('2. weak-measurement walks: price, successes, share unfinished')
    for rule in ('one basis', 'any flat basis', 'turning', 'redrawn'):
        for n in (5, 7): print('  ', rule, n, np.round(walk(n, rule), 3), '%.0fs' % (time.time() - t0), flush=True)
    print('3. Protocol 3 on one block: n, n*e, u, asks, n*e*u')
    for n in (4, 8, 16, 32, 64, 256):
        e, u, r = protocol3_block(n); print('  ', n, round(e, 3), round(u, 4), r, round(e * u, 3))
    try: one_mode, near, cold, game = torch_part()
    except ImportError: print('torch not installed: tree searches skipped'); sys.exit()
    print('4. price of a shared pattern: N, labels used, best one-pattern tree | general tree started near it: start, end   (4 messages)')
    for N, s in ((4, 3), (8, 5), (16, 10), (32, 19)):
        print('  ', N, s, np.round(near(N, s, 4, .1, 160), 4), '%.0fs' % (time.time() - t0), flush=True)
    print('   one-pattern trees only: messages, then (N, price)')
    for d in (2, 4, 6):
        print('  ', d, [(N, round(one_mode(max(2, round(.59 * N)), N, d, 2)[0], 4)) for N in (8, 16, 32, 64, 256, 1024)], '%.0fs' % (time.time() - t0), flush=True)
