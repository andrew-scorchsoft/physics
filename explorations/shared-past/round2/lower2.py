"""Checks for LOWER2.md. The proofs are in the text; these only look for mistakes.

1. Lemma 6: Tr K(P) <= (2/rho+10) L on random labelled decompositions.
2. Lemma 7: M is superadditive, 0<=M<=A, M<=2D; G>=0; one phase of a random tree.
3. The end-of-path estimate d >= O/4 - sum P+Q+.
4. Covariant two-way search in one block (upper limits on the best M*e*u only).
Run: OPENBLAS_NUM_THREADS=1 python lower2.py          parts 1-3, a few seconds
     OPENBLAS_NUM_THREADS=1 python lower2.py 8 50     part 4, n=8 for 50 seconds
"""
import math
import os
import sys
import time
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np
rng = np.random.default_rng(2262)


def parts(P, f):
    """A, M, K, 2D for X = P + f."""
    X = P + f * np.eye(len(P)); D = np.diag(np.diag(X).real); Y = X - D
    K = 0.5 * Y @ np.linalg.solve(X + D, Y); K = (K + K.conj().T) / 2
    A = (X + D) / 2
    return A, A - K, K, 2 * D


def low(H):
    return np.linalg.eigvalsh((H + H.conj().T) / 2).min()


def lemma6(trials=3000):
    worst = 0
    for _ in range(trials):
        n = rng.integers(3, 12); m = rng.integers(1, 3 * n); s = 10 ** rng.uniform(-4, .3)
        a = np.zeros((m, n), complex); tail = 0
        for l in range(m):
            i = rng.integers(n)
            v = s * np.exp(2j * np.pi * rng.random(n)) / np.sqrt(n)
            if rng.random() < .5:
                v = v * rng.normal(size=n) * 10 ** rng.uniform(-1, 0)
            v[i] = 0; tail += np.sum(abs(v) ** 2)
            v[i] = 10 ** rng.uniform(-1, 0); a[l] = v
        P = a.conj().T @ a; rho = 10 ** rng.uniform(-3, 0)
        f = rho * np.diag(P).real.max() / 2       # so P_kk <= 2 lam T with f = rho lam T
        worst = max(worst, np.trace(parts(P, f)[2]).real / ((2 / rho + 10) * tail))
    return worst


def split(P, spread):
    """Random two-outcome message, not too sharp."""
    n = len(P); H = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); H = H + H.conj().T
    e, V = np.linalg.eigh(H); p = .5 + spread * rng.uniform(-1, 1, n)
    ev, U = np.linalg.eigh(P); r = (U * np.sqrt(np.clip(ev, 0, None))) @ U.conj().T
    P1 = r @ (V * p) @ V.conj().T @ r
    return [P1, P - P1]


def phase(trials=60, depth=7):
    """Sum of d over a cut <= 2 max(Q_kk+f)/T * (sum of J'), from a diagonal root."""
    worst = 0; mins = 1; viol = 1
    for _ in range(trials):
        n = rng.integers(3, 8); g = rng.choice([-1, 1], n); eta = 10 ** rng.uniform(-3, -1)
        fl = lambda P: eta * np.trace(P).real
        nodes = [(np.diag(rng.uniform(.3, 1, n)).astype(complex), np.diag(rng.uniform(.3, 1, n)).astype(complex))]
        rate = 0
        for lev in range(depth):
            new = []
            for P, Q in nodes:
                for Z in (P, Q):
                    rate = max(rate, (np.diag(Z).real.max() + fl(Z)) / np.trace(Z).real)
                if lev % 2 == 0:
                    ch = [(x, Q) for x in split(P, .45)]
                    gap = parts(P, fl(P))[1] - sum(parts(x, fl(x))[1] for x, _ in ch)
                    mins = min(mins, low(gap) / np.trace(P).real)
                else:
                    ch = [(P, y) for y in split(Q, .45)]
                new += ch
            nodes = new
        dsum = jsum = 0
        for P, Q in nodes:
            A, M, K, D2 = parts(P, fl(P)); B, N, J, E2 = parts(Q, fl(Q))
            mins = min(mins, low(M), low(D2 - M))
            G = A * B - M * N; d = (g @ G @ g).real; dsum += d
            jsum += np.trace(Q).real * np.trace(K).real + np.trace(P).real * np.trace(J).real
            off = (g @ (P * Q) @ g).real - np.sum(np.diag(P) * np.diag(Q)).real
            viol = min(viol, d - (off / 4 - np.sum(np.diag(A) * np.diag(B)).real))
            mins = min(mins, low(G))
        worst = max(worst, dsum / (2 * rate * jsum))
    return worst, mins, viol


def search(n, seconds):
    """A: one seed operator, spread by all shifts and phases (B undoes the phase).
    Then B, A and B make free measurements. Minimise e + lam*u with a perfect test."""
    import torch
    torch.set_num_threads(1); torch.set_default_dtype(torch.float64)
    c = torch.view_as_complex; iso = lambda X: torch.linalg.qr(X)[0]
    z = torch.tensor([1., -1.] * (n // 2)); T0 = time.time(); res = []; s = 0

    def run(lam, seed, rA=3, kB=2 * n, rB=2, kA=3, steps=500):
        gen = torch.Generator().manual_seed(seed)
        par = [torch.nn.Parameter(torch.randn(*k, 2, generator=gen))
               for k in ((rA, n), (kB * rB, n), (kB, kA, rA), (kB, kA, 2 * rB, rB))]
        if seed % 2:
            with torch.no_grad(): par[0][0, 0, 0] += 3 * math.sqrt(n)
        opt = torch.optim.Adam(par, lr=.03)
        for st in range(steps):
            for q in opt.param_groups: q['lr'] = .015 * (1 + math.cos(math.pi * st / steps)) + 1e-4
            mu = 10 * min(1, 2 * st / steps) * (1 + 30 * (st / steps) ** 2)
            K = c(par[0]); K = K / K.abs().pow(2).sum().sqrt()
            V = iso(c(par[1])).reshape(kB, rB, n)
            a = torch.einsum('bxr,rn->bxn', iso(c(par[2])), K) * math.sqrt(n)
            b = torch.einsum('bxyr,brn->bxyn', iso(c(par[3])), V)
            pa, pb = a.abs() ** 2, b.abs() ** 2; r = a[:, :, None] * b
            w = pa[:, :, None] * pb; W = w.sum(-1); dw = torch.diag_embed(w)
            tot = pa.sum(-1)[:, :, None] * pb.sum(-1)
            E = W[..., None, None] - dw
            U = (tot - W)[..., None, None] - (pa[:, :, None, :, None] * pb[..., None, :] - dw)
            E, U = E.flatten(-2) / n, U.flatten(-2) / n / (n - 1)
            idx = (E + lam * U).argmin(-1, keepdim=True)
            e, u = E.gather(-1, idx).sum(), U.gather(-1, idx).sum()
            t = torch.minimum(r.sum(-1).abs() ** 2, (r * z).sum(-1).abs() ** 2).sum() / n
            opt.zero_grad(); (e + lam * u + mu * t).backward(); opt.step()
        return e.item(), u.item(), t.item()
    while time.time() - T0 < seconds:
        for lam in (.5 / n, 1 / n, 2 / n, 4 / n, 1.):
            e, u, t = run(lam, s); s += 1
            if t < 2e-3: res.append((n * e * u, lam, e, u, t))
    res.sort(); print(f'n={n}: {s} runs, {len(res)} with a wrong-answer chance below 0.002')
    for lam in sorted({q[1] for q in res}):
        q = min((q for q in res if q[1] == lam), key=lambda q: q[2] + lam * q[3])
        print('  lam=%.3f  n*e=%.3f  u=%.3f  n*e*u=%.3f  wrong=%.0e' % (lam, n * q[2], q[3], q[0], q[4]))


if __name__ == '__main__':
    if len(sys.argv) > 1:
        search(int(sys.argv[1]), float(sys.argv[2]))
    else:
        print('Lemma 6: largest Tr K / [(2/rho+10) L] =', round(lemma6(), 4), '(must be <= 1)')
        w, m, v = phase()
        print('Lemma 7: largest sum d / bound =', round(w, 4), '(must be <= 1); least eigenvalue', f'{m:.1e}')
        print('end estimate: least slack =', f'{v:.2e}', '(must be >= 0)')
        assert w <= 1 and m > -1e-9 and v > -1e-9
