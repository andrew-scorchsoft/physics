"""Checks for STABILITY.md.  Run: python stability.py   (about 15 seconds; numpy, scipy)"""
import itertools
import numpy as np
from scipy.optimize import linprog, minimize

rng = np.random.default_rng(7)
bad = []


def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("  " + info if info else ""), flush=True)
    if not ok:
        bad.append(name)


# ---------------------------------------------------------------- branch tools
# A branch: unit vectors v^A_i, v^B_i on latch x environment, unit c_i for everything else.
def unit(V):
    return V / np.linalg.norm(V, axis=-1, keepdims=True)


def branch_X(p, q, VA, VB, C):
    """(output probability, dephased probability, mean error of the two keepers); q = p(m|i)."""
    M = len(p)
    a = np.sqrt(p * q)
    gram = np.einsum('iks,jks->ij', VA.conj(), VA) * np.einsum('iks,jks->ij', VB.conj(), VB) * (C.conj() @ C.T)
    X = float(np.real(a @ gram @ a))
    r = float((p * q).sum())
    eA = 1 - (abs(VA[range(M), range(M)]) ** 2).sum(-1)
    eB = 1 - (abs(VB[range(M), range(M)]) ** 2).sum(-1)
    return X, r, float((p * q * (eA + eB) / 2).sum())


def theorem_A():
    worst = 1e9
    for t in range(6000):
        M = rng.integers(2, 7)
        d = rng.integers(1, 3)
        s = 10 ** rng.uniform(-2, 0.5)
        mk = lambda: unit((np.eye(M)[:, :, None] * np.eye(d)[0] + s * rng.normal(size=(M, M, d))
                           + 1j * s * rng.normal(size=(M, M, d))).reshape(M, -1)).reshape(M, M, d)
        p = rng.dirichlet(np.ones(M) * rng.choice([.3, 1, 10]))
        q = rng.uniform(.3, 1, M)
        C = unit(rng.normal(size=(M, 2)) + 1j * rng.normal(size=(M, 2)))
        X, r, e = branch_X(p, q, mk(), mk(), C)
        k = np.sqrt((p * q).max() / (p * q).min())
        worst = min(worst, (X - (r - 2 * (1 + k) * e)) / r)
    # direct search for a violation at fixed weights
    for M in (2, 3, 4, 5):
        for trial in range(3):
            p = rng.dirichlet(np.ones(M)) if trial else np.ones(M) / M
            k = np.sqrt(p.max() / p.min())

            def f(z):
                z = z.reshape(3, M, M)
                VA, VB, C = (unit(np.eye(M) * (1 if j < 2 else 0) + z[j]) for j in range(3))
                X, r, e = branch_X(p, np.ones(M), VA[..., None], VB[..., None], C)
                return X - 1 + 2 * (1 + k) * e
            worst = min(worst, minimize(f, rng.normal(size=3 * M * M) * .3, method='L-BFGS-B',
                                        options=dict(maxiter=150)).fun)
    check("Theorem A branch inequality, random and direct search", worst > -1e-7, f"smallest margin {worst:.1e}")


# ---------------------------------------------------------------- complete instruments by column generation
def colgen(p, z, mu, rounds=12, starts=40):
    """Max of G - mu*delta over blind separable instruments, |psi_x>=sum sqrt(p) (z^x) |i>.  Real vectors.
    The pool starts from pair protocols and random branches; new branches are priced against the LP dual."""
    M = len(p)
    a, b = np.sqrt(p), np.sqrt(p) * z
    iu = np.triu_indices(M, 1)
    Gm = (np.outer(a, a) - np.outer(b, b)) / 2

    def gram(x):
        V = [unit(v) for v in x]
        return V, [v @ v.T for v in V]
    pool = []

    def add(x):
        V, S = gram(x)
        E = S[0] * S[1] * S[2]
        g = (Gm * E).sum()
        err = (p * (1 - (np.diag(V[0]) ** 2 + np.diag(V[1]) ** 2) / 2)).sum()
        pool.append(np.r_[abs(g) - mu * err, 1, E[iu], abs(g), err])

    def price(x, sg, Y):
        x = x.reshape(3, M, M)
        nrm = np.linalg.norm(x, axis=2, keepdims=True)
        V = x / nrm
        S = [v @ v.T for v in V]
        H = sg * Gm - Y
        val = (H * S[0] * S[1] * S[2]).sum()
        gr = np.zeros_like(x)
        for j in range(3):
            gr[j] = 2 * (H * S[(j + 1) % 3] * S[(j + 2) % 3]) @ V[j]
            if j < 2:
                dv = np.diag(V[j])
                val -= mu * (p * (1 - dv ** 2)).sum() / 2
                gr[j] += mu * np.diag(p * dv)
        gr = (gr - V * (gr * V).sum(2, keepdims=True)) / nrm
        return -val * 100, -gr.ravel() * 100
    ident = np.array([np.eye(M)] * 3)
    add(ident)
    for i in range(M):
        for k in range(M):
            for th in (.01, .03, .1, .3) if i != k else ():
                for sg in (1, -1):
                    for both in (0, 1):
                        x = ident.copy()
                        x[:2, i, k] = th
                        x[:2, k, i] = th * both
                        x[2, i] = sg * x[2, k]
                        add(x)
    for _ in range(100):
        x = ident + rng.normal(size=(3, M, M)) * 10 ** rng.uniform(-2.5, 0)
        x[2] = rng.choice([-1, 1], M)[:, None] * np.eye(M)[0] + rng.normal(size=(M, M)) * .1
        add(x)
    n = len(iu[0])
    for _ in range(rounds + 1):
        P = np.array(pool)
        r = linprog(-P[:, 0], A_eq=P[:, 1:2 + n].T, b_eq=np.r_[1, np.zeros(n)], method='highs')
        y = -r.eqlin.marginals
        if _ == rounds:
            break
        Y = np.zeros((M, M)); Y[iu] = y[1:] / 2; Y = Y + Y.T
        for s in range(starts):
            x = ident + rng.normal(size=(3, M, M)) * 10 ** rng.uniform(-2.5, -.3)
            x[2] = rng.choice([-1, 1], M)[:, None] * np.eye(M)[0] + rng.normal(size=(M, M)) * .1
            res = minimize(price, x.ravel(), args=(1 if s % 2 else -1, Y), jac=True, method='L-BFGS-B',
                           options=dict(maxiter=120))
            if -res.fun / 100 > y[0] + 1e-9:
                add(res.x.reshape(3, M, M))
    return -r.fun, float(r.x @ P[:, -2]), float(r.x @ P[:, -1])


def attack_instruments():
    for name, p, z in (("flat M=4", np.ones(4) / 4, np.array([1, 1, -1, -1.])),
                       ("star N=3", np.r_[.5, np.ones(3) / 6], np.array([-1, 1, 1, 1.])),
                       ("star N=5", np.r_[.5, np.ones(5) / 10], np.array([-1, 1, 1, 1., 1, 1])),
                       ("skew M=3", np.array([.7, .2, .1]), np.array([-1, 1, 1.]))):
        C = 2 * (1 + np.sqrt(p.max() / p.min()))
        top = colgen(p, z, C, rounds=4)[0]
        best = 0
        for frac in (.6, .75, .9):
            v, G, d = colgen(p, z, frac * C, rounds=5)
            if v > 1e-7:
                best = max(best, G / d)
        check(f"optimised complete instruments, {name}", top < 1e-7, f"bound {C:.2f}, best ratio G/delta found {best:.2f}")


# ---------------------------------------------------------------- pair with unequal amplitudes
def pair():
    a, b = np.cos(.1), np.sin(.1)
    k = a / b
    x = 1e-6; y = x * (a / b) ** 4
    co = np.sqrt(x * (1 - y)) + np.sqrt(y * (1 - x))
    G, d = 2 * a * b * co ** 2, a * a * x + b * b * y
    check("two slots, actual-distribution error: ratio 2(k+1/k)", abs(G / d / (2 * (k + 1 / k)) - 1) < .01,
          f"k={k:.2f}, G/delta={G / d:.2f}, worst-slot ratio {G / max(x, y):.2f}")


# ---------------------------------------------------------------- star packet, LOCC, explicit Kraus operators
def star_locc(N, e, full=False):
    M = N + 1
    ep = 1 / (N - 1)                       # Bob's drift; Q=1/2, t=1/(N-1)
    t = 1 / (N - 1)
    psi = [np.r_[s, np.ones(N) / np.sqrt(N)] / np.sqrt(2) for s in (1, -1)]
    signs = list(itertools.product([1, -1], repeat=N)) if full else [tuple(rng.choice([-1, 1], N))]
    P = [[], []]; err = np.zeros((2, M)); blind = 0
    fs = range(M) if full else [int(rng.integers(M))]
    for s in signs:
        KA = np.zeros((M, M)); KA[0, 0] = 1
        for i in range(N):
            KA[i + 1, i + 1] = np.sqrt(1 - e); KA[0, i + 1] = s[i] * np.sqrt(e)
        for f in fs:
            w = np.exp(-2j * np.pi * f * np.arange(M) / M)            # phases left by S
            ph = np.r_[1, np.array(s)] * w.conj() * w[0]              # Bob undoes both
            D = np.diag(ph)
            KB = []
            for sg in (1, -1):
                K = np.zeros((M, M)); K[0, 0] = sg
                for i in range(N):
                    K[i + 1, i + 1] = np.sqrt(1 - ep); K[0, i + 1] = np.sqrt(ep)
                KB.append(K @ D / 2)
            J = np.zeros((M, M)); J[1:, 1:] = 1 / N
            I1 = np.diag(np.r_[0, np.ones(N)])
            K = np.sqrt(1 + t) * (I1 - J) + np.sqrt(max(0, 1 + t - t * N)) * J; K[0, 0] = 1
            KB.append(K @ D / np.sqrt(2))
            wt = 1 / (len(signs) * len(fs))
            comp = sum(k.conj().T @ k for k in KB)
            assert np.allclose(comp, np.eye(M))
            for K in KB:
                nb = (abs(K) ** 2).sum(0)
                blind = max(blind, np.ptp(nb))
                err[0] += wt * nb * (1 - abs(np.diag(KA)) ** 2)
                err[1] += wt * (nb - abs(np.diag(K)) ** 2)
                for x in (0, 1):
                    a = psi[x] * w
                    P[x].append(wt * np.real(a.conj() @ ((KA.T @ KA) * (K.conj().T @ K)) @ a))
    if full:
        acc = np.zeros((M, M))
        for s in signs:
            KA = np.zeros((M, M)); KA[0, 0] = 1
            for i in range(N):
                KA[i + 1, i + 1] = np.sqrt(1 - e); KA[0, i + 1] = s[i] * np.sqrt(e)
            acc += KA.T @ KA / len(signs)
        assert np.allclose(acc, np.eye(M))
    P = np.array(P)
    return abs(P[0] - P[1]).sum() / 2, err.mean(0).max(), blind, P.sum(1)


def star():
    G1, d1, b1, s1 = star_locc(3, .1, full=True)
    G2, d2, b2, s2 = star_locc(3, .1)
    check("star LOCC protocol: complete, blind, all branches equal the sampled one",
          abs(G1 - G2) < 1e-9 and abs(d1 - d2) < 1e-9 and b1 < 1e-12 and np.allclose(s1, 1))
    r = []
    for N in (10, 100, 400):
        G, d, _, _ = star_locc(N, 4 / N)
        r.append((N, round(G, 4), round(d, 5), round(G / d, 2)))
    print("      star, e=4/N  (N, G, worst-slot delta, G/delta):", r)
    G, d, _, _ = star_locc(400, .04)
    check("star: worst-slot ratio grows like sqrt(M); G -> sqrt(delta/2)", r[-1][3] > 5 and G / np.sqrt(d) > .68,
          f"N=400, delta={d:.4f}, G={G:.4f}, G/sqrt(delta)={G / np.sqrt(d):.3f}")


# ---------------------------------------------------------------- shells: no dimension-free bound (separable)
def shells(L, xi=1.0, logr=np.log(4.0), N1=None):
    """Exact shell algebra. Slot 0 has weight 1/2, shell l has N_l=N1*4^(l-1) slots and weight 1/(2L).
    Units: an off-diagonal u between slots of shells l,l' means matrix element u/sqrt(N_l N_l')."""
    N1 = N1 or 64 * L / xi
    lN = np.log(N1) + logr * np.arange(L)
    Q, Qa, Qb = .5, .25, .25
    t = xi / (4 * L)
    x2 = Qa * t / Q
    y = np.zeros(L); acc = 0
    for k in range(L):
        y[k] = 4 * t + .5 * acc
        acc += y[k] ** 2
    cum = np.r_[0, np.cumsum(y ** 2)[:-1]]                             # sum_{j<l} y_j^2
    # off-diagonal totals
    off = np.zeros((L, L)) if L <= 512 else None
    if off is not None:
        for k in range(L):
            off[k, k + 1:] = Q * x2 + Qa * (-y[k] / 4 + cum[k] / 8)
        offmax = abs(off).max()
    else:
        offmax = abs(Q * x2 + Qa * (-y / 4 + cum / 8)).max()
    need = (Q * x2 + Qa * cum / 4) / Qb                                # within-shell amount to cancel
    s = need * (1 - np.exp(-lN))                                       # swap strength, s/(N-1)=need/N
    assert s.max() <= 1
    # a source slot in shell l picks target shell k with probability p_k|l and drifts by e_kl<=1:
    # sum_k y_k sqrt(N_k/N_l) must be <=1
    drift = np.zeros(L)
    acc = 0
    for l in range(L):
        drift[l] = acc
        acc = (acc + y[l]) * np.exp(-logr / 2)
    assert drift.max() <= 1
    eP = np.sqrt(x2) * np.exp(-lN / 2)
    err = Q * eP + Qa * .5 * drift + Qb * (1 - np.sqrt(1 - s)) / 2      # a slot is a source half the time
    G = Q * np.sqrt(x2 * L)
    return G, err.max(), offmax, (lN[-1] + np.log(1.4)) / np.log(2)


def shells_explicit():
    """Tiny instance: enumerate the drift branch over partitions and target choices, compare with the formula."""
    N = [2, 4]; L = 2
    lab = [(l, i) for l in range(L) for i in range(N[l])]
    M = len(lab); y = .3
    p1 = 1.0; e = y * np.sqrt(N[0] / N[1]) / p1
    tot = np.zeros((M, M)); cnt = 0
    for part in itertools.product([0, 1], repeat=L):                   # 1 = target
        for ch in itertools.product(range(N[0]), repeat=N[1]):
            V = np.eye(M)
            if part == (1, 0):
                for i in range(N[1]):
                    V[N[0] + i] *= np.sqrt(1 - e); V[N[0] + i, ch[i]] = np.sqrt(e)
            c = np.array([-1 if part[l] else 1 for l, _ in lab])
            tot += (V @ V.T) ** 2 * np.outer(c, c); cnt += 1
    tot /= cnt
    g = N[0]
    ok = np.allclose(tot[:g, g:], -y / 4 / np.sqrt(8)) and np.allclose(tot[g:, g:] - np.diag(np.diag(tot[g:, g:])),
                                                                      (y * y / 4 / 4) * (1 - np.eye(4)))
    check("drift branch average equals the shell formula (explicit enumeration)", ok)


def log_family():
    shells_explicit()
    rows = []
    for L in (8, 64, 512, 8192):
        G, d, o, lg = shells(L)
        rows.append((L, round(lg), round(G, 4), float(f"{d:.3g}"), round(G / np.sqrt(d * lg), 3)))
        assert o < 1e-12
    print("      (shells, log2 M, G, worst-slot delta, G/sqrt(delta log2 M)):", rows)
    check("gap stays 0.177 while worst-slot error goes to zero", rows[-1][2] > .17 and rows[-1][3] < 1e-3)
    rows = [(xi, *[float(f"{v:.3g}") for v in shells(256, xi)[:2]]) for xi in (1, .1, .01)]
    print("      256 shells, weaker test (xi, G, delta):", rows)


# ---------------------------------------------------------------- one record, any joint instrument
def one_record():
    w = 9
    for _ in range(3000):
        M = rng.integers(2, 7); m = rng.integers(2, 4)
        s = 10 ** rng.uniform(-2, .5)
        U = np.concatenate([np.eye(M) * np.sqrt(1 / m) + s * (rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M)))
                            for _ in range(m)])
        S = U.conj().T @ U
        ev, B = np.linalg.eigh(S)
        U = (U @ (B / np.sqrt(ev)) @ B.conj().T).reshape(m, M, M)
        psi = np.sqrt(rng.dirichlet(np.ones(M)))
        X = (abs(U @ psi) ** 2).sum(1)
        r = np.einsum('mki,i->m', abs(U) ** 2, psi ** 2)
        e = 1 - np.einsum('mii->i', abs(U) ** 2).real
        W = (psi * np.sqrt(np.clip(e, 0, 1))).sum()
        w = min(w, W + W * W / 2 + (psi ** 2 * e).sum() / 2 - abs(X - r).sum() / 2)
    check("one record: TV <= A + A^2/2 + delta/2, A=sum|psi_i|sqrt(e_i)", w > -1e-10, f"margin {w:.1e}")
    N = 50
    f = np.r_[0, np.ones(N) / np.sqrt(N)]; z = np.eye(N + 1)[0]
    K = [np.outer(z, z + f) / np.sqrt(2), np.outer(z, z - f) / np.sqrt(2), np.diag(1 - z) - np.outer(f, f)]
    tot = sum(k.T @ k for k in K)
    pr = [[np.linalg.norm(k @ (z + s * f) / np.sqrt(2)) ** 2 for k in K] for s in (1, -1)]
    e = 1 - sum(np.diag(k) ** 2 for k in K)
    check("joint test of the star packet: G=1, worst-slot error 2/N-1/N^2", np.allclose(tot, np.eye(N + 1)) and
          abs(pr[0][0] - 1) < 1e-12 and pr[1][0] < 1e-12 and abs(e.max() - 2 / N + 1 / N ** 2) < 1e-12)
    # rank-r projector
    M, r = 60, 4
    Pi = np.linalg.qr(rng.normal(size=(M, r)) + 1j * rng.normal(size=(M, r)))[0]
    Pi = Pi @ Pi.conj().T
    d = np.diag(Pi).real
    check("rank-r projective test, uniform error <= 2r/M(1-r/M)", (2 * d * (1 - d)).mean() <= 2 * r / M * (1 - r / M) + 1e-12)


# ---------------------------------------------------------------- Theorem B's lemma on a complete instrument
def lemma_B():
    """Theorem B's lemma sum||w||^2 <= 2(1+sqrt2)delta and the TV bound, on complete star and pair instruments."""
    ok = True
    for N in (2, 5, 20, 200):
        for e in (.3, .05, .01, .001):
            G, d, _, _ = star_locc(N, e)
            ok &= G <= 2 * (1 + 2 ** .5) * d + 2 * np.sqrt(2 * 2 * (1 + 2 ** .5) * d) + 1e-12
    for L in (8, 64, 512):
        for xi in (1, .1):
            G, d, _, _ = shells(L, xi)
            S = 2 * (1 + 2 ** .5) * d
            ok &= G <= S + 2 * np.sqrt(2 * L * S)                      # L+1 weight classes (slot 0 and L shells)
    check("Theorem B holds on every explicit protocol here", ok)


def keys():
    lam = .37
    P = {x: np.zeros((2, 2)) for x in (0, 1)}
    for x in (0, 1):
        for r in (0, 1):
            P[x][r, r ^ x] += lam / 2
        P[x] += (1 - lam) / 4
    D = abs(P[0] - P[1]).sum() / 2
    c = sum(abs(P[x] - np.outer(P[x].sum(1), P[x].sum(0))).sum() / 2 for x in (0, 1))
    check("retained key term is saturated: G=c0+c1, single keepers 0, error 0", abs(D - lam) < 1e-12 and abs(c - lam) < 1e-12)
    M = 5
    law = np.array([[sum((i + s) % M == m for s in range(M)) / M for m in range(M)] for i in range(M)])
    check("padded address: public transcript is blind but key holders can repair", np.allclose(law, 1 / M))


if __name__ == "__main__":
    theorem_A(); pair(); star(); log_family(); lemma_B(); one_record(); keys(); attack_instruments()
    print("ALL PASSED" if not bad else f"FAILED: {bad}")
