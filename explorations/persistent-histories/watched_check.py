"""Checks for BLIND-WATCHED.md: watched against unwatched registers.

Space is R (2^n) x A (dimension a; any reference is part of A). A gate is a
full matrix on R x A. 'old' lists, for every gate, the qubits already written
when that gate acts (default: all of R).
"""
import numpy as np
from scipy.linalg import expm, eigvalsh

rng = np.random.default_rng(7)
X = np.array([[0, 1], [1, 0]], complex)
Z = np.diag([1, -1]).astype(complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    out = np.eye(1)
    for m in ms:
        out = np.kron(out, m)
    return out


def td(r, s):
    return 0.5 * np.abs(eigvalsh(r - s)).sum()


def F(M, Q):
    """Exact one-gate bound F_M(Q)."""
    if M == 0:
        return 0.0
    if Q >= 2 * M / (M + 1) ** 2:
        return M / (M + 1)
    return np.sqrt(M * Q - (M + 1) ** 2 * Q ** 2 / 4)


def full_bound(M, Q):
    return min(1, Q / 2 + np.sqrt(M * Q),
               np.sqrt(1 - max(0, 1 - (M + 1) * Q / 2) ** 2))


def key(n, a, qubits):
    """Value of the chosen qubits for every basis vector of R x A."""
    x = np.repeat(np.arange(2 ** n), a)
    return sum((((x >> (n - 1 - q)) & 1) << k for k, q in enumerate(qubits)),
               np.zeros_like(x))


def run(gates, psi, n, old=None):
    """Q, final states: unwatched, watched, pattern-watcher, dephased input."""
    a = len(psi) // 2 ** n
    N = len(gates)
    old = old or [list(range(n))] * N
    seen = old[1:] + [list(range(n))]
    allk = key(n, a, range(n))
    k0 = key(n, a, old[0])
    pin = lambda r, k: r * (k[:, None] == k[None, :])
    u = psi.copy()
    r = np.outer(psi, psi.conj()).astype(complex)
    w = pin(r, k0)
    dep = w.copy()
    # Good part: columns are the branches of the coherent state by old word.
    g = psi.copy()
    stop = np.zeros((len(psi), len(psi)), complex)
    Q = 0.0
    for G, o, s in zip(gates, old, seen):
        k = key(n, a, o)
        u = G @ u
        dep = G @ dep @ G.conj().T
        w = pin(G @ w @ G.conj().T, key(n, a, s))
        br = np.zeros((len(psi), k.max() + 1), complex)
        br[np.arange(len(psi)), k] = g
        out = G @ br
        keep = k[:, None] == np.arange(k.max() + 1)[None, :]
        bad = out * ~keep
        Q += (np.abs(bad) ** 2).sum()
        # pattern-watcher: logs only which qubits changed first, then stops
        stop = G @ stop @ G.conj().T
        for s_ in range(1, k.max() + 1):
            e = (bad * ((k[:, None] ^ np.arange(k.max() + 1)[None, :]) == s_)).sum(1)
            stop += np.outer(e, e.conj())
        g = (out * keep).sum(1)
    good = np.outer(g, g.conj())
    return Q, *(pin(t, allk) for t in
                (np.outer(u, u.conj()), w, stop + good, dep))


def herm(d):
    h = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    return (h + h.conj().T) / 2


def embed(op, n, a, qs):
    """op acts on qubits qs (in order) and A."""
    m = len(qs)
    rest = [q for q in range(n) if q not in qs]
    big = np.kron(np.eye(2 ** (n - m)), op).reshape([2] * n + [a] + [2] * n + [a])
    order = rest + list(qs)
    inv = [order.index(q) for q in range(n)]
    perm = inv + [n] + [n + 1 + i for i in inv] + [2 * n + 1]
    return big.transpose(perm).reshape(2 ** n * a, 2 ** n * a)


def sector0_idle(op_dim_R, a):
    """Random unitary on R-part x A that is trivial when A = 0."""
    d = op_dim_R * a
    keep = np.arange(d) % a != 0
    h = herm(d) * np.outer(keep, keep)
    return expm(-1j * h)


def random_tests(trials=1500):
    worst = dict(single=0, pattern=0, full=0, deph=0)
    for t in range(trials):
        n, a = rng.integers(1, 3), rng.integers(2, 5)
        N = rng.integers(1, 4)
        psi = np.zeros((2 ** n, a), complex)
        psi[:, 0] = np.sqrt(rng.dirichlet(np.ones(2 ** n)))
        if t % 3 == 0:  # correlated reference, as part of A
            psi = rng.normal(size=(2 ** n, a)) + 0j
            psi /= np.linalg.norm(psi)
        gates, ds = [], []
        for _ in range(N):
            m = rng.integers(1, n + 1)
            qs = list(rng.permutation(n)[:m])
            op = expm(-1j * 10 ** rng.uniform(-2, .3) * herm(2 ** m * a))
            if t % 2:
                op = op @ sector0_idle(2 ** m, a)
            gates.append(embed(op, n, a, qs))
            ds.append(2 ** m)
        Q, u, w, s, dep = run(gates, psi.ravel(), n)
        M = sum(d - 1 for d in ds)
        if N == 1:
            worst['single'] = max(worst['single'], td(u, w) / F(M, Q))
        worst['pattern'] = max(worst['pattern'], td(u, s) / F(M, Q))
        worst['full'] = max(worst['full'], td(u, w) / full_bound(M, Q))
        kap = sum((np.sqrt(d - 1) + 1) ** 2 for d in ds[:-1]) + ds[-1] - 1
        worst['deph'] = max(worst['deph'],
                            td(u, dep) / min(1, np.sqrt(kap * Q) + N * Q / 2))
    print('1. random circuits, largest distance/bound (must be <= 1):',
          {k: round(float(v), 4) for k, v in worst.items()})


def plus(n, a, avec=None):
    v = np.zeros(a, complex)
    v[0] = 1
    return np.kron(np.ones(2 ** n) / 2 ** (n / 2), v if avec is None else avec)


def single_sharp():
    print('2. one gate on all n qubits, controlled reflection: D against F_M(Q)')
    for n in (1, 2, 3, 4):
        d = 2 ** n
        refl = np.eye(d) - 2 * np.ones((d, d)) / d
        G = np.kron(np.eye(d), np.diag([1, 0])) + np.kron(refl, np.diag([0, 1]))
        for al in (1e-3, .2, .5):
            Q, u, w, *_ = run([G], plus(n, 2, np.sqrt([1 - al, al])), n)
            print(f'   n={n} Q={Q:.5f} D={td(u, w):.8f} F={F(d - 1, Q):.8f}'
                  f' D/sqrt(MQ)={td(u, w) / np.sqrt((d - 1) * Q):.4f}')


def many_sharp():
    print('3. N gates exp(-i th X.X_A): D/sqrt(NQ); then mixed m_j = 1,2,3')
    for N in (2, 5, 20):
        th = 1e-3
        Q, u, w, *_ = run([expm(-1j * th * np.kron(X, X))] * N, plus(1, 2), 1)
        print(f'   N={N}: {td(u, w) / np.sqrt(N * Q):.6f}')
    gs = []
    for qs in ([0], [1, 2], [0, 1, 2]):
        d = 2 ** len(qs)
        gs.append(embed(expm(-1e-4j * np.kron(np.ones((d, d)) - np.eye(d), X)),
                        3, 2, qs))
    Q, u, w, *_ = run(gs, plus(3, 2), 3)
    print(f'   mixed, M=1+3+7=11: {td(u, w) / np.sqrt(11 * Q):.6f}')


def second_order():
    print('4. full watcher beats sqrt(NQ) at order Q: (D-sqrt(NQ))/Q, limit 1/2')
    for N in (2, 4, 8):
        a, th = 2 + N, 1e-3
        minus = np.array([[.5, -.5], [-.5, .5]])
        XA = np.zeros((a, a)); XA[0, 1] = XA[1, 0] = 1
        gs = []
        for j in range(N):
            sw = np.eye(a); sw[[1, 2 + j]] = sw[[2 + j, 1]]  # fresh level each time
            C = np.kron(np.eye(2) - minus, np.eye(a)) + np.kron(minus, sw)
            gs.append(expm(-1j * th * np.kron(X, XA)) @ C)
        Q, u, w, s, _ = run(gs, plus(1, a), 1)
        print(f'   N={N}: full {(td(u, w) - np.sqrt(N * Q)) / Q:+.4f}'
              f'   pattern-watcher {(td(u, s) - np.sqrt(N * Q)) / Q:+.4f}')


def layers():
    n, th = 3, 1e-3
    ghz = np.zeros(8, complex); ghz[[0, 7]] = 2 ** -.5
    gs = []
    for i in range(n):
        ops = [I2] * (2 * n); ops[i] = X; ops[n + i] = Z
        gs.append(expm(-1j * th * kron(*ops)))
    one = gs[2] @ gs[1] @ gs[0]
    Q, u, w, *_ = run(gs, plus(n, 8, ghz), n)
    Q2, _, w2, *_ = run([one], plus(n, 8, ghz), n)
    print(f'5. one layer of 3 gates, disjoint in R and A: Q equal {abs(Q - Q2):.1e},'
          f' states equal {td(w, w2):.1e}, D/sqrt(3Q)={td(u, w) / np.sqrt(3 * Q):.5f}')


def dephased_examples():
    print('6. dephased input: N1 leaks then a hidden return, one-qubit gates only')
    for n, N1 in ((1, 60), (2, 60), (3, 60), (4, 100)):
        # A = flag x store(n-1 qubits); register qubits 1.. swapped in and out
        ns = n - 1
        a = 2 * 2 ** ns
        th = 1e-5
        D = 2 ** n
        leak = embed(expm(-1j * th * kron(X, X, np.eye(2 ** ns))), n, a, [0])
        swaps = []
        P1 = np.diag([0, 1]).astype(complex)
        SW = np.eye(4)[[0, 2, 1, 3]].reshape(2, 2, 2, 2)
        for q in range(1, n):
            op = np.zeros((2, 2 ** ns, 2, 2 ** ns), complex)
            L, Rr = 2 ** (q - 1), 2 ** (ns - q)
            op = np.einsum('abcd,ij,kl->aibkcjdl', SW, np.eye(L), np.eye(Rr))
            op = op.reshape(2 * 2 ** ns, 2 * 2 ** ns)
            op4 = op.reshape(2, 2 ** ns, 2, 2 ** ns)
            full = (np.einsum('ij,fg,kl->ifkjgl', np.eye(2), np.eye(2) - P1, np.eye(2 ** ns))
                    + np.einsum('ikjl,fg->ifkjgl', op4, P1))
            swaps.append(embed(full.reshape(2 * a, 2 * a), n, a, [q]))
        grov = 2 * np.ones((D, D)) / D - np.eye(D)
        V = grov @ np.kron(X, np.eye(2 ** ns))
        V4 = V.reshape(2, 2 ** ns, 2, 2 ** ns)
        mid = (np.einsum('ij,fg,kl->ifkjgl', np.eye(2), np.eye(2) - P1, np.eye(2 ** ns))
               + np.einsum('ikjl,fg->ifkjgl', V4, P1)).reshape(2 * a, 2 * a)
        gs = [leak] * N1 + swaps + [embed(mid, n, a, [0])] + swaps[::-1]
        Q, u, w, _, dep = run(gs, plus(n, a), n)
        N = len(gs)
        print(f'   n={n} N={N}: watched {td(u, w) / np.sqrt(N * Q):.4f}'
              f'  dephased {td(u, dep) / np.sqrt(N * Q):.4f}'
              f'  (theory {2 * (1 - 1 / D) * np.sqrt(N1 / N):.4f}, ceiling 2)')


def hidden(U):
    """Unitary on R that acts only when the flag A = 1."""
    return np.kron(np.eye(len(U)), np.diag([1, 0])) + np.kron(U, np.diag([0, 1]))


def dephased_more():
    J = lambda k: np.ones((k, k)) / k
    # two gates, two qubits: leak on qubit 0, then hidden return times leak
    C = hidden((2 * J(4) - np.eye(4)) @ np.kron(X, I2))
    th = 1e-5
    g1 = embed(expm(-1.5j * th * np.kron(X, X)), 2, 2, [0])
    g2 = expm(-1j * th * np.kron(4 * J(4) - np.eye(4), X)) @ C
    Q, u, w, _, dep = run([g1, g2], plus(2, 2), 2)
    print(f'   N=2, m=(1,2): watched/sqrt(4Q) {td(u, w) / np.sqrt(4 * Q):.4f},'
          f' dephased/sqrt(4Q) {td(u, dep) / np.sqrt(4 * Q):.4f}'
          f' (theory {np.sqrt(5.25 / 4):.4f})')
    # two-qubit leaks: limit 1 + 2/4 = 1.5
    for n, N1 in ((4, 300), (6, 1000)):
        b = 2 ** (n - 2)
        leak = embed(expm(-1j * 1e-6 * np.kron(4 * J(4) - np.eye(4), X)), n, 2, [0, 1])
        many = np.linalg.matrix_power(leak, N1)   # fine for the unwatched runs
        U = np.kron(2 * J(4) - np.eye(4), 2 * J(b) - np.eye(b))
        _, u, _, _, dep = run([many, hidden(U)], plus(n, 2), n)
        Q = run([leak], plus(n, 2), n)[0] * N1
        print(f'   two-qubit leaks n={n}: dephased/sqrt(3 N1 Q)'
              f' {td(u, dep) / np.sqrt(3 * N1 * Q):.4f} (theory {1.5 - 1 / b:.4f}, limit 1.5)')


def searches():
    print('10. blind seesaw, dephased input: distance^2/Q against M and ceiling')
    for spec, n, a in (([[0]] * 2, 1, 2), ([[0]] * 3, 1, 2), ([[0], [1]], 2, 2),
                       ([[0], [1], [0]], 2, 2), ([[0], [1], [0], [1]], 2, 2),
                       ([[0], [0, 1]], 2, 2), ([[0, 1], [0, 1]], 2, 2),
                       ([[0], [0, 1, 2]], 3, 1)):
        ds = [2 ** len(s) for s in spec]
        ceil = sum((np.sqrt(d - 1) + 1) ** 2 for d in ds[:-1]) + ds[-1] - 1
        val = seesaw(spec, n, a, 6, 300)
        print(f'   {spec}: {val:.4f}  M={sum(ds) - len(ds)}  ceiling {ceil:.3f}', flush=True)


def histories(trials=600):
    """Cells 0,1,2 written in turn; gate 3 picks its target from cell 0."""
    n, a, worst = 3, 3, 0
    old = [[], [0], [0, 1], [0, 1, 2]]
    for _ in range(trials):
        psi = np.zeros(8 * a, complex)
        psi[:a] = rng.normal(size=a) + 1j * rng.normal(size=a)
        psi /= np.linalg.norm(psi)
        e = lambda: 10 ** rng.uniform(-2.5, .3)
        U = lambda m, c: expm(-1j * c * herm(2 ** m * a))
        g1 = embed(U(1, 3), n, a, [0])
        g2 = embed(U(2, e()), n, a, [0, 1]) @ embed(U(1, 3), n, a, [1])
        p0 = np.kron(np.diag([1, 0]), np.eye(4 * a))
        g3 = (p0 @ embed(U(2, e()), n, a, [1, 2]) + (np.eye(8 * a) - p0)) \
            @ embed(U(1, 3), n, a, [2])
        c2 = np.kron(np.kron(np.eye(4), np.diag([1, 0])), np.eye(a))
        g4 = c2 @ embed(U(1, e()), n, a, [0]) + (np.eye(8 * a) - c2) @ embed(U(1, e()), n, a, [1])
        Q, u, w, s, _ = run([g1, g2, g3, g4], psi, n, old)
        worst = max(worst, td(u, w) / full_bound(3, Q), td(u, s) / F(3, Q))
    print(f'7. growing adaptive history, M=0+1+1+1=3: largest distance/bound {worst:.4f}')


def continuous():
    print('8. H = X.X_A, T = 0.3: tau, Q, D, sqrt(T Q/tau)')
    for tau in (.1, .01, .001):
        N = round(.3 / tau)
        Q, u, w, *_ = run([expm(-1j * tau * np.kron(X, X))] * N, plus(1, 2), 1)
        print(f'   {tau}: {Q:.6f} {td(u, w):.6f} {np.sqrt(.3 * Q / tau):.6f}')


def seesaw(spec, n, a, starts=30, sweeps=400):
    """Largest leading-order dephased-input distance^2/Q for gates touching
    the qubit sets in spec. Unknowns: leak vectors e_{j,x} (free on the words
    gate j can reach from x) and hidden-sector gates V_j. Each update is the
    exact maximiser with the others fixed, so the value never falls."""
    W, N = 2 ** n, len(spec)
    words = np.arange(W)
    masks = [sum(1 << (n - 1 - q) for q in s) for s in spec]
    reach = [np.array([[(x ^ y) & ~m == 0 and x != y for x in words]
                       for y in words]) for m in masks]
    off = (1 - np.eye(W))[:, None, :]          # index order: y, A, x
    best = 0
    for _ in range(starts):
        V = [embed(np.linalg.qr(rng.normal(size=(2 ** len(s) * a,) * 2) + 1j *
             rng.normal(size=(2 ** len(s) * a,) * 2))[0], n, a, s) for s in spec]
        e = [(rng.normal(size=(W, a, W)) + 1j * rng.normal(size=(W, a, W)))
             * r[:, None, :] for r in reach]
        val = 0
        for sweep in range(sweeps):
            def forward():
                f, st = [], np.zeros((W * a, W), complex)
                for j in range(N):
                    f.append(st)
                    st = V[j] @ st + e[j].reshape(W * a, W)
                return f, st.reshape(W, a, W) * off
            f, end = forward()
            c = end.sum(2)
            t_ = (c[:, :, None] * off).reshape(W * a, W)
            back = [None] * N
            for j in reversed(range(N)):
                back[j] = t_
                t_ = V[j].conj().T @ t_
            nrm = 0
            for j in range(N):
                e[j] = back[j].reshape(W, a, W) * reach[j][:, None, :]
                nrm += (np.abs(e[j]) ** 2).sum()
            e = [x / np.sqrt(nrm) for x in e]
            j = sweep % N
            if j:                              # V_1 acts on nothing
                f, end = forward()
                c = end.sum(2)
                t_ = (c[:, :, None] * off).reshape(W * a, W)
                for i in range(N - 1, j, -1):
                    t_ = V[i].conj().T @ t_
                Y = (t_ @ f[j].conj().T).reshape([2] * n + [a] + [2] * n + [a])
                qs = list(spec[j])
                rest = [q for q in range(n) if q not in qs]
                k = 2 ** len(qs) * a
                Y = Y.transpose(rest + qs + [n] + [n + 1 + q for q in rest + qs]
                                + [2 * n + 1]).reshape(W * a // k, k, W * a // k, k)
                U_, _, Vh = np.linalg.svd(np.einsum('iaib->ab', Y))
                V[j] = embed(U_ @ Vh, n, a, qs)
            val = (np.abs(forward()[1].sum(2)) ** 2).sum()
        best = max(best, val)
    return best


def kappa():
    print('9. return constant for an m-qubit leak: search, formula, proved ceiling')
    for d in (2, 3, 4, 8):
        off = 1 - np.eye(d)
        best = 0
        for _ in range(60):   # fixed-point ascent; objective is convex in each part
            V = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0]
            w = np.sqrt(rng.dirichlet(np.ones(d))).astype(complex)
            r = np.sqrt(rng.dirichlet(np.ones(d)))
            for _ in range(300):
                E = off * (w[:, None] - V * r)
                U_, _, Vh = np.linalg.svd(-(E * r)); V = U_ @ Vh
                E = off * (w[:, None] - V * r)
                w = E.sum(1); w /= np.linalg.norm(w)
                E = off * (w[:, None] - V * r)
                r = np.maximum(-(E.conj() * V).sum(0).real, 1e-12); r /= np.linalg.norm(r)
            best = max(best, (np.abs(off * (w[:, None] - V * r)) ** 2).sum())
        print(f'   d={d}: {best:.5f}  {(d - 1) * (1 + 2 / d) ** 2:.5f}'
              f'  {(np.sqrt(d - 1) + 1) ** 2:.5f}')


if __name__ == '__main__':
    random_tests()
    single_sharp()
    many_sharp()
    second_order()
    layers()
    dephased_examples()
    dephased_more()
    histories()
    continuous()
    kappa()
    searches()
