"""Checks for LEAKAGE.md (D254): what a leaked phase programme does to a dark detector.

numpy and scipy only. Every value of the calibrated optimum
    V(rho, e) = max { tr(rho E) : 0 <= E <= I, E_ii <= e }
is bracketed by an explicitly feasible effect (lower) and an explicit dual point (upper):
    V <= e sum(lam) + tr (rho - diag lam)_+ ,  lam >= 0.
"""
import itertools
import os
import time

os.environ.setdefault('OMP_NUM_THREADS', '1')       # small matrices: more threads only slow this down
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
from math import comb

import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(254)
worst = {}


def note(name, err, tol):
    worst[name] = (max(worst.get(name, (0, 0))[0], float(err)), tol)
    assert err <= tol, (name, err, tol)


def bracket(rho, e, groups=None):
    """Return (feasible lower value, certified dual upper value) by annealed smoothing."""
    M = len(rho)
    R = M * rho
    groups = np.arange(M) if groups is None else np.asarray(groups)
    k = groups.max() + 1
    lam = np.full(k, 0.5)
    lo, hi = 0.0, 1.0

    def spec(l, T):
        w, U = np.linalg.eigh(R - np.diag(l[groups]))
        x = np.clip(w / T, -500, 500)
        return w, U, 1 / (1 + np.exp(-x)), x

    for T in (0.3, 0.1, 0.03, 0.01, 0.003, 0.001, 3e-4, 1e-4):
        def f(l):
            w, U, n, x = spec(l, T)
            d = np.einsum('ij,j,ij->i', U, n, U.conj()).real
            g = np.bincount(groups, e - d, k)
            return e * l[groups].sum() + T * np.logaddexp(0, x).sum(), g
        lam = minimize(f, lam, jac=True, method='L-BFGS-B', bounds=[(0, None)] * k,
                       options=dict(maxiter=400, ftol=1e-15, gtol=1e-9)).x
        w, U, n, _ = spec(lam, T)
        hi = min(hi, (e * lam[groups].sum() + w[w > 0].sum()) / M)
        E = (U * n) @ U.conj().T
        s = np.sqrt(np.minimum(1, e / np.diag(E).real))
        lo = max(lo, np.sum((s[:, None] * E * s).conj() * rho).real)
    return lo, hi


def between(name, rho, e, value, tol=2e-3, groups=None):
    lo, hi = bracket(rho, e, groups)
    note(name + ' (below feasible value)', max(0, lo - value), 1e-9)
    note(name + ' (above dual bound)', max(0, value - hi), 1e-9)
    note(name + ' (bracket width)', hi - lo, tol)
    return lo, hi


def packet_state(phases, weights):
    """phases: array (samples, M) of unit numbers. Average of D c c* D*."""
    M = phases.shape[1]
    return (phases.T * weights) @ phases.conj() / (M * weights.sum())


def g_private(M, a):
    return max(0.0, (M * np.cos(a) ** 2 - 1) / (M - 1))


def balanced(M):
    return np.array([[1 if i in s else -1 for i in range(M)]
                     for s in itertools.combinations(range(M), M // 2)])


def cube(M):
    return np.array(list(itertools.product([1, -1], repeat=M)))


t0 = time.time()

# 1. F20's private curve -------------------------------------------------------
for M in (4, 6, 8):
    z = balanced(M)
    amax = np.arccos(1 / np.sqrt(M))
    for a in (0.3, 0.8, 1.1, 1.5):
        rho = packet_state(np.exp(-1j * min(a, amax) * z), np.ones(len(z)))
        for e in (1 / M, 0.3, 0.6):
            between('F20 private curve', rho, e, e + (1 - e) * g_private(M, a))

# 2. Independent signs, noisy copy: V = e+(1-e)(cos^2+(1-2p)^2 sin^2) ------------
for M in (4, 6):
    z = cube(M)
    for a, p in ((0.7, 0.1), (1.2, 0.25), (np.pi / 2, 0.3), (np.pi / 2, 0.0), (1.0, 0.5)):
        y = z[rng.integers(len(z))]
        w = np.prod(np.where(z == y, 1 - p, p), axis=1)
        rho = packet_state(np.exp(-1j * a * z), w)
        r2 = np.cos(a) ** 2 + (1 - 2 * p) ** 2 * np.sin(a) ** 2
        for e in (1 / M, 0.35, 0.7):
            between('independent signs, noisy copy', rho, e, e + (1 - e) * r2)


# 3. Balanced signs, noisy copy ---------------------------------------------------
def balanced_leak(M, a, p, e):
    """Exact average over y (classes by number of plus signs in y): bracket."""
    lo = hi = tot = 0.0
    for n in range(M + 1):                      # y has n plus signs
        G = np.r_[np.zeros(n, int), np.ones(M - n, int)]
        W, Epp, Emm, Epm = 0.0, 0.0, 0.0, 0.0
        for k in range(max(0, M // 2 - (M - n)), min(n, M // 2) + 1):
            j = M // 2 - k                      # plus signs of z in y's minus group
            right = k + (M - n - j)
            c = comb(n, k) * comb(M - n, j) * (1 - p) ** right * p ** (M - right)
            if c == 0:
                continue
            sp, sm = 2 * k - n, 2 * j - (M - n)  # sums of z in each group
            pp = (sp * sp - n) / (n * (n - 1)) if n > 1 else 0
            mm = (sm * sm - (M - n)) / ((M - n) * (M - n - 1)) if M - n > 1 else 0
            C, S = np.cos(a), np.sin(a)
            W += c
            Epp += c * (C * C + S * S * pp)
            Emm += c * (C * C + S * S * mm)
            if n and n < M:
                x, y_ = sp / n, sm / (M - n)
                Epm += c * (C * C + S * S * x * y_ + 1j * S * C * (y_ - x))
        if W == 0:
            continue
        R = np.empty((M, M), complex)
        R[:n, :n], R[n:, n:] = Epp / W, Emm / W
        R[:n, n:], R[n:, :n] = Epm / W, np.conj(Epm / W)
        np.fill_diagonal(R, 1)
        prob = comb(M, n) * W / comb(M, M // 2)
        g = None if n in (0, M) else G
        l, h = bracket(R / M, e, np.zeros(M, int) if g is None else g)
        lo, hi, tot = lo + prob * l, hi + prob * h, tot + prob
    note('balanced leak: probabilities sum to one', abs(tot - 1), 1e-9)
    return lo, hi


def lam_max(M, a, d):
    A = np.array([np.cos(a), d * np.sin(a)])
    B = np.array([-np.sin(a), d * np.cos(a)])
    return max(0, np.linalg.eigvalsh(np.outer(A, A) - np.outer(B, B) / (M - 1))[-1])


print('balanced signs, noisy copy.  M  alpha  p   e  | lower  exact bracket  independent-sign value')
for M in (4, 8, 16, 64):
    for a, p, e in ((np.arccos(1 / np.sqrt(M)), 0.25, max(1 / M, 1 / 64)), (1.0, 0.1, 0.25),
                    (np.pi / 2, 0.25, 0.25)):
        d = 1 - 2 * p
        L = e + (1 - e) * lam_max(M, a, d)
        I = e + (1 - e) * (np.cos(a) ** 2 + d * d * np.sin(a) ** 2)
        lo, hi = balanced_leak(M, a, p, e)
        note('balanced lower bound respected', max(0, L - hi), 1e-9)
        print(f'  {M:3d} {a:.3f} {p:.2f} {e:.3f} | {L:.5f}  [{lo:.5f}, {hi:.5f}]  {I:.5f}')

# 4. One chosen parity -------------------------------------------------------------


def parity_value(M, e, a, d):
    x, s = np.cos(a) ** 2, np.sin(a) ** 2
    k = d * s
    lp = ((x * M - 2 * k) + np.sqrt((x * M - 2 * k) ** 2 + 8 * k * x * (M - 2))) / 2
    return e * (1 - x) + 2 * k * e / M + (x * M + lp) / (2 * M)


def parity_state(M, a, d, y):
    x, s = np.cos(a) ** 2, np.sin(a) ** 2
    R = np.full((M, M), x)
    np.fill_diagonal(R, 1)
    R[0, 1] += y * d * s
    R[1, 0] += y * d * s
    return R / M


for M in (5, 8, 12):
    for a in (0.6, 1.2, np.pi / 2):
        for d in (0.3, 1.0):
            for e in (1 / (M - 2), 0.45, 0.5):
                b = [bracket(parity_state(M, a, d, y), e) for y in (1, -1)]
                lo, hi = np.mean(b, axis=0)
                v = parity_value(M, e, a, d)
                note('one parity: closed form below feasible', max(0, lo - v), 1e-9)
                note('one parity: closed form above dual', max(0, v - hi), 1e-9)
                note('one parity: bracket width', hi - lo, 2e-3)
                v0 = e + (1 - e) * np.cos(a) ** 2
                gain = 2 * d * np.sin(a) ** 2 / M
                note('one parity: simple interval', max(0, gain * (e - 1 / M) - (v - v0), v - v0 - gain * e), 1e-9)

# 5. Same key trace distance, very different value -----------------------------------
M, e, a = 256, 1 / 64, np.pi / 2
lam = 0.5 / (1 - 2.0 ** -M)                     # flagged disclosure with the same distance 1/2
print(f'\nsame key-to-leak trace distance 1/2 (M={M}, e=1/64, dark point): '
      f'one parity V={parity_value(M, e, a, 1.0):.6f}, flagged key V={lam + (1 - lam) * e:.6f}, private V={e:.6f}')

# 6. Lists: log2(1/e) leaked bits defeat a Walsh programme -----------------------------
M, e = 16, 0.25
H = np.array([[(-1) ** bin(i & j).count('1') for i in range(M)] for j in range(M)])
for L in (4, 8):                                # y names a coset of L labels
    rho = packet_state(-1j * H[:L], np.ones(L))
    between('Walsh programme, leaked coset', rho, e, min(1, e * M / L))

# 7. k-bit messages about independent signs: V <= e+2 sqrt(e k ln2/M)+2 k ln2/M --------
M = 12
z = cube(M)
for k in (1, 2, 3):
    best = 0
    for trial in range(6):
        e = 0.25
        Es = []
        for _ in range(2 ** k):
            X = np.linalg.qr(rng.normal(size=(M, M)))[0][:, :3]
            E = X @ X.T
            Es.append(E * np.sqrt(np.minimum(1, e / np.diag(E)))[:, None] * np.sqrt(np.minimum(1, e / np.diag(E))))
        for it in range(8):                     # alternate best message and best effects
            sc = np.array([np.einsum('zi,ij,zj->z', z, E, z) for E in Es]) / M
            y = sc.argmax(0)
            Es, val = [], 0
            for j in range(2 ** k):
                m = y == j
                if not m.any():
                    Es.append(e * np.eye(M))
                    continue
                rho = packet_state(z[m].astype(float), np.ones(m.sum()))
                w, U = np.linalg.eigh(rho)
                E = U[:, -3:] @ U[:, -3:].T
                s = np.sqrt(np.minimum(1, e / np.diag(E)))
                E = s[:, None] * E * s
                val += m.mean() * np.sum(E * rho)
                Es.append(E)
        best = max(best, val)
    bound = e + 2 * np.sqrt(e * k * np.log(2) / M) + 2 * k * np.log(2) / M
    note('k-bit message bound', max(0, best - bound), 0)
    print(f'k={k} bits about 12 independent signs, e=.25: best message found {best:.4f}, proved bound {min(1, bound):.4f}')

# 8. Two shares ------------------------------------------------------------------------
# U fair, W = zU (flipped with prob p) against W fair: every pair (z,U),(z,W),(U,W) is identical.
for p in (0.0, 0.2):
    J = {(s, u, w): 0.25 * ((1 - p) if w == s * u else p) for s in (1, -1) for u in (1, -1) for w in (1, -1)}
    for i, j in ((0, 1), (0, 2), (1, 2)):
        for v in itertools.product((1, -1), repeat=2):
            note('two shares: pairwise independence', abs(sum(q for t, q in J.items() if (t[i], t[j]) == v) - 0.25), 1e-15)
    a, e, M = 1.3, 0.25, 6
    z = cube(M)
    u, w = z[rng.integers(64)], z[rng.integers(64)]
    wt = np.prod(np.where(z == u * w, 1 - p, p), axis=1)
    v0 = e + (1 - e) * np.cos(a) ** 2
    between('two shares pooled', packet_state(np.exp(-1j * a * z), wt), e, v0 + (1 - e) * (1 - 2 * p) ** 2 * np.sin(a) ** 2)

# 9. Two real writes, simulated as state vectors ------------------------------------------
Y = np.array([[0, -1j], [1j, 0]])


def rows_state(M, ga, gb):
    """Sum_i |i>|A_i>|B_i>/sqrt M in the empty branch's frame; pointers start in |0>."""
    up = lambda g: np.array([np.cos(g), np.sin(g)])
    out = np.zeros((M, 2 ** M, 2 ** M))
    for i in range(M):
        r = []
        for g in (ga, gb):
            v = np.ones(1)
            for j in range(M):
                v = np.kron(v, up(g) if j == i else np.array([1.0, 0.0]))
            r.append(v)
        out[i] = np.outer(*r) / np.sqrt(M)
    return out


def td(a_, b_):
    return 0.5 * np.abs(np.linalg.eigvalsh(a_ - b_)).sum()


M = 4
wsign = np.array([1, 1, -1, -1])
for ga, gb in ((np.pi / 2, np.pi / 2), (1.1, 0.8), (np.arccos(1 / 8), np.arccos(1 / 8))):
    P0 = rows_state(M, ga, gb)
    P1 = wsign[:, None, None] * P0
    S = [np.einsum('iab,jab->ij', P, P) for P in (P0, P1)]
    SA = [np.einsum('iab,jcb->iajc', P, P).reshape(64, 64) for P in (P0, P1)]
    ca, cb = np.cos(ga) ** 2, np.cos(gb) ** 2
    note('influence on S alone = cos^2 cos^2', abs(td(*S) - ca * cb), 1e-12)
    note('influence on S and Alice = cos^2 of untouched row', abs(td(*SA) - cb), 1e-12)
    note('influence on S and both rows = 1', abs(np.vdot(P0, P1)), 1e-12)
    # Alice reads every pointer in the Y basis: S given her string is a rotated copy of cos^2(gb) packet
    V = np.array([[1, -1j], [1, 1j]]) / np.sqrt(2)        # rows <y=+1|, <y=-1|
    UM = np.ones((1, 1))
    for _ in range(M):
        UM = np.kron(UM, V)
    T = np.einsum('ya,iab->iyb', UM, P0)
    prob = np.einsum('iyb,iyb->y', T, T.conj()).real
    note('Y reading alone is uniform and carries no address', abs(prob - 1 / 2 ** M).max(), 1e-12)
    pi = np.einsum('iyb,iyb->iy', T, T.conj()).real
    note('Y reading is independent of the slot', np.ptp(pi, axis=0).max(), 1e-12)
    zs = cube(M)
    err = 0
    for y in range(2 ** M):
        r = T[:, y] @ T[:, y].conj().T * 2 ** M
        D = np.exp(-1j * ga * zs[y])
        flat = (cb * np.ones((M, M)) + (1 - cb) * np.eye(M)) / M
        err = max(err, abs(r - D[:, None] * flat * D.conj()).max())
    note('Y string is the phase key of her row', err, 1e-12)
# One bit from each holder can also do it: every party measures the swap i <-> i+2 of its address.
sw = np.eye(M)[[2, 3, 0, 1]]
row = [int(2 ** (M - 1 - i)) for i in range(M)]       # basis label of "pointer i up, others down"
P0 = rows_state(M, np.pi / 2, np.pi / 2)[:, row][:, :, row]
for x, P in enumerate((P0, wsign[:, None, None] * P0)):
    note('product of three swap signs reveals the influence',
         abs(np.einsum('iab,ij,ac,bd,jcd->', P, sw, sw, sw, P) - (1 - 2 * x)), 1e-12)

# 10. Reading a pointer: s^2 + v^2 <= 1, and the product law for the influence gap ------------
for _ in range(400):
    n = rng.integers(2, 6)
    K = rng.normal(size=(n, 2, 2)) + 1j * rng.normal(size=(n, 2, 2))
    Q = np.linalg.inv(np.linalg.cholesky(sum(k.conj().T @ k for k in K)).conj().T)
    Zp = np.diag([1.0, -1.0])
    leak = rec = 0
    for k in K @ Q:
        G = k.conj().T @ k
        leak += np.trace(Y @ G).real ** 2 / np.trace(G).real / 2
        rec += np.abs(np.linalg.eigvalsh(k @ Zp @ k.conj().T)).sum() / 2   # best later reading
    eta = (1 - rec) / 2
    note('key leaked by one pointer <= 4 eta(1-eta)', max(0, leak - 4 * eta * (1 - eta)), 1e-12)

# A biased per-pointer reading beats that law, so mean bit error is the wrong record score.
M, zeta = 4096, 0.01                            # click effect vv*, v=(sqrt zeta, sqrt(1-zeta))
n = np.arange(M // 2 + 1)
logp = np.cumsum(np.r_[0, np.log((M // 2 - n[:-1]) / (n[:-1] + 1))]) + n * np.log(zeta) + (M // 2 - n) * np.log(1 - zeta)
root = np.exp(logp) @ np.sqrt(n * (1 - zeta) / zeta + (M // 2 - n) * zeta / (1 - zeta))
gap = 2 * root ** 2 / M
print(f'\nbiased reading of one perfect row, M=4096: bit error {zeta}, influence gap {gap:.4f}, '
      f'unbiased law would allow {4 * zeta * (1 - zeta):.4f}, false clicks {M * zeta:.0f}')
assert gap > 0.9

# 11. Coherent readout of S with both rows: gap one, address error 4/M-6/M^2 --------------------
for M in (4, 8, 64):
    w = np.array([1] * (M // 2) + [-1] * (M // 2))
    P = [np.full((M, M), 1 / M), np.outer(w, w) / M]
    P.append(np.eye(M) - P[0] - P[1])
    ok = sum(abs(p[0, 0]) ** 2 for p in P)
    note('coherent address error', abs(1 - ok - (4 / M - 6 / M ** 2)), 1e-12)

# 12. Secret pulse lengths: knowing every sign is not knowing the key ---------------------------
for a in (0.9, np.pi / 2):
    for d in (0.0, 0.5, 0.9, 1.0):
        c, s = np.cos(a), np.sin(a)
        w = np.linspace(0, 1, 200001)
        num = ((1 - w * (1 - c)) ** 2 + (d * w * s) ** 2).min()
        full = c * c + d * d * s * s
        form = d * d * s * s / ((1 - c) ** 2 + d * d * s * s) if d * d > c / (1 + c) else full
        note('secret pulse formula', abs(num - form), 1e-9)

# 13. Calibration convention: at most e, or exactly e -------------------------------------------
psi = np.array([0.6, 0.8])
e = 0.75
u = np.array([0.8, -0.6]) / 1.0
E = np.eye(2) - np.outer(u, u)                  # dark on psi, diagonal (.36,.64) <= .75
note('at-most convention feasible', max(0, np.diag(E).max() - e), 0)
exact = 1 - (1 - e) * (1 - 2 * psi[0] * psi[1])
print(f'\nqubit packet (.6,.8), e=.75: at-most-e calibration {psi @ E @ psi:.4f}, exactly-e calibration {exact:.4f}')

print('\nlargest residuals')
for k, (v, tol) in worst.items():
    print(f'  {k:52s} {v:.1e}  (allowed {tol:.0e})')
print(f'\nall checks passed in {time.time() - t0:.0f} s')
