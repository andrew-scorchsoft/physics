"""Independent holdout test of P57 (see FREEZE.md and GAME.md). Claude tester agent, 29 December 2026.

Imports none of the scripts that made the prediction. Written from the contact Hamiltonian
H = J sum_i (2 n_i - 1) Y_i (J = hbar = 1).  Run: python holdout.py  (parts run in parallel).
"""
import sys, itertools, time, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.linalg import expm
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
SEED = 20261229
Y = np.array([[0, -1j], [1j, 0]]); X2 = np.array([[0, 1], [1, 0]])

# ---------- plant ----------
def pointer(eps, q):
    """Final pointer kets [empty, occupied] after the contact, and gamma."""
    occ, emp = np.arccos(np.sqrt(eps)), np.arcsin(np.sqrt(q))
    t, th0 = (occ - emp) / 2, (occ + emp) / 2              # J t = gamma/2
    v = np.array([np.cos(th0), np.sin(th0)])
    out = [expm(-1j * t * (2 * n - 1) * Y) @ v for n in (0, 1)]
    assert abs(abs(out[1][0]) ** 2 - eps) < 1e-12 and abs(abs(out[0][1]) ** 2 - q) < 1e-12
    return out, occ - emp

def kron(vs):
    r = np.ones(1)
    for v in vs: r = np.kron(r, v)
    return r

def row_kets(M, eps, q):
    p, g = pointer(eps, q)
    return np.array([kron([p[int(j == i)] for j in range(M)]) for i in range(M)]), g

def signs(M): return np.where(np.arange(M) < M // 2, 1.0, -1.0)
def tn(A): return np.abs(np.linalg.eigvalsh((A + A.conj().T) / 2)).sum()

def score(name, pred, got, tol=1e-3):
    ok = abs(pred - got) <= tol
    return f"  {name:<58s} predicted {pred:<9.6g} obtained {got:.6f}  {'PASS' if ok else 'MISS'}"

# ---------- part 1 ----------
def probe_device(M, theta):
    """Flip-covariant probe contact exp(-i theta R x Y) on the reachable span {|i,e_i+f_A,e_i+f_B>}.
    R = (1/M) sum_ij (1 - z_i z_j) |i><j| (x) X_iX_j (x) X_iX_j has the matrix below for every f."""
    z = signs(M); c = np.ones(M) / np.sqrt(M)
    R = (1 - np.outer(z, z)) / M                             # = c c* - c_z c_z*
    U = expm(-1j * theta * np.kron(R, Y))
    V = U @ np.kron(np.eye(M), np.ones((2, 1)) / np.sqrt(2))  # probe starts in |+>
    K = [V[g::2, :] for g in (0, 1)]                         # probe read in the pointer basis
    pr = lambda g, s: np.linalg.norm(K[g] @ s) ** 2
    # say "x=1" on the outcome favoured by cz
    g1 = int(pr(1, z * c) > pr(0, z * c))
    G = pr(g1, z * c) - pr(g1, c)
    delta = 1 - sum(abs(np.diag(k)) ** 2 for k in K).sum() / M
    return G, delta

def full_device_M4(theta):
    """Whole Hilbert space of S and two rows of four pointers, rows written by the contact, random flips."""
    M = 4; z = signs(M); rows, _ = row_kets(M, 0, 0); rng = np.random.default_rng(SEED)
    N = 2 ** M; idx = lambda i, a, b: (i * N + a) * N + b
    bit = [1 << (M - 1 - i) for i in range(M)]
    R = np.zeros((M * N * N,) * 2)
    for i in range(M):
        for j in range(M):
            for a in range(N):
                for b in range(N):
                    R[idx(i, a ^ bit[i] ^ bit[j], b ^ bit[i] ^ bit[j]), idx(j, a, b)] += (1 - z[i] * z[j]) / M
    assert np.allclose(R @ R @ R, R)                      # so exp(-i theta R Y) = 1 - P + P cos - i R Y sin, P = R^2
    res = []
    for _ in range(6):
        fA, fB = rng.integers(N, size=2)
        fl = lambda v, f: v[np.arange(N) ^ f]
        basis = np.array([np.kron(np.eye(M)[i], np.kron(fl(rows[i], fA), fl(rows[i], fB))) for i in range(M)])
        def out(psi):   # amplitudes for probe result 0/1
            p0 = psi / np.sqrt(2); Rp = R @ p0; P = R @ Rp
            C = p0 - P + np.cos(theta) * P; S = np.sin(theta) * Rp
            return [C - S, C + S]                         # exp(-i th R Y)|+>
        c = basis.sum(0) / 2; cz = (z[:, None] * basis).sum(0) / 2
        pr = lambda k, s: np.linalg.norm(k) ** 2
        o0, o1 = out(c), out(cz)
        G = abs(np.linalg.norm(o1[0]) ** 2 - np.linalg.norm(o0[0]) ** 2)
        eA = eB = 0
        for i in range(M):
            for k in out(basis[i]):
                w = (abs(k.reshape(M, N, N)) ** 2).sum(0)
                eA += w.sum() - w[bit[i] ^ fA].sum(); eB += w.sum() - w[:, bit[i] ^ fB].sum()
        res.append((G, eA / M, eB / M))
    return np.array(res)

def sdp_min_delta(M, G):
    """min delta over all joint measurements {E_gk}: no symmetry used. Returns value and a repaired
    dual certificate (a lower bound valid whatever the solver did)."""
    import cvxpy as cp
    z = signs(M); c = np.ones(M) / np.sqrt(M)
    D = np.outer(z * c, z * c) - np.outer(c, c)
    E = [[cp.Variable((M, M), PSD=True) for k in range(M)] for g in (0, 1)]
    comp = sum(E[g][k] for g in (0, 1) for k in range(M)) == np.eye(M)
    gap = cp.trace(D @ sum(E[1])) >= G
    pr = cp.Problem(cp.Maximize(sum(E[g][k][k, k] for g in (0, 1) for k in range(M)) / M), [comp, gap])
    pr.solve(solver=cp.CLARABEL)
    Yd, mu = np.array(comp.dual_value), max(0.0, float(gap.dual_value))
    best = 0
    for S in (Yd, -Yd):                                       # sign convention of the solver
        S = (S + S.T) / 2; lam = -np.inf
        for g in (0, 1):
            for k in range(M):
                A = mu * g * D; A = A.copy(); A[k, k] += 1 / M
                lam = max(lam, np.linalg.eigvalsh(A - S)[-1])
        val = np.trace(S) + M * max(lam, 0) - mu * G
        best = max(best, 1 - val)
    return 1 - pr.value, best

def part1(M):
    o = []
    for G, d in {10: [(0.6, .020421), (1, .113726)], 12: [(0.6, .017032), (1, .095248)]}[M]:
        g, dl = probe_device(M, np.arcsin(G) / 2)
        s, lb = sdp_min_delta(M, G)
        o += [score(f"1 M={M} G={G}: probe contact, delta (G={g:.6f})", d, dl),
              score(f"1 M={M} G={G}: full unreduced SDP minimum", d, s),
              f"      certified lower bound on delta (repaired dual) {lb:.6f};  rival two-path law {(1-np.sqrt(1-G*G))/2:.3f}"]
    if M == 12:
        g0, d0 = probe_device(12, np.pi / 4)
        for e in (-.03, .03):
            g, dl = probe_device(12, np.pi / 4 * (1 + e))
            ok = g >= .995 and abs(dl - d0) <= .012
            o.append(f"  perturbation {e:+.0%} probe time, M=12: G={g:.6f} (need >=0.995), delta={dl:.6f}, shift {dl-d0:+.6f} (need <=0.012)  {'PASS' if ok else 'MISS'}")
    else:
        r = full_device_M4(np.pi / 4); g, dl = probe_device(4, np.pi / 4)
        o.append(f"  check, all 1024 dimensions at M=4, 6 random flip settings: G {r[:,0].min():.6f}..{r[:,0].max():.6f}, "
                 f"delta_A,B {r[:,1:].min():.6f}..{r[:,1:].max():.6f}; reduced M=4 device G={g:.6f} delta={dl:.6f}")
    return o

# ---------- parts 2 and 3: messages only, M=2 ----------
XX = np.kron(X2, X2)
def on(op, pos, dims):
    """op acting on subsystem pos"""
    a = np.eye(int(np.prod(dims[:pos]))); b = np.eye(int(np.prod(dims[pos + 1:])))
    return np.kron(np.kron(a, op), b)
def gentle(delta):
    v = 2 * np.sqrt(delta * (1 - delta))
    p, m = np.sqrt((1 + v) / 2), np.sqrt((1 - v) / 2)
    return [(p + m) / 2 * np.eye(4) + s * (p - m) / 2 * XX for s in (1, -1)]
def m2_states(n, flips):
    """|i>_S and n rows of two pointers, written by the contact, then latch flips. flips: n patterns 0..3"""
    rows, _ = row_kets(2, 0, 0)
    return [kron([np.eye(2)[i]] + [rows[i][np.arange(4) ^ f] for f in flips]) for i in (0, 1)]
def true_pattern(i, f): return (2 >> i) ^ f

def locc_original(n, delta, coin_p):
    """Each holder: gentle X_1X_2 reading of its own row. S read in X. Guess = parity of announced signs.
    coin_p: public coin probability of doing this at error delta/coin_p, otherwise touch nothing."""
    d0 = delta / coin_p; K = gentle(d0); dims = [2] + [4] * n
    sx = [np.array([[1, 1], [1, 1]]) / 2, np.array([[1, -1], [-1, 1]]) / 2]
    Gs, errs = [], []
    ops = {}
    for a in itertools.product((0, 1), repeat=n + 1):
        ops[a] = kron2([sx[a[0]]] + [K[s] for s in a[1:]])
    for flips in itertools.product(range(4), repeat=n):
        b = m2_states(n, flips); pl, mi = (b[0] + b[1]) / 2 ** .5, (b[0] - b[1]) / 2 ** .5
        G = sum(np.linalg.norm(U @ mi) ** 2 - np.linalg.norm(U @ pl) ** 2 for a, U in ops.items() if sum(a) % 2)
        Gs.append(coin_p * G)
        for i in (0, 1):
            w = sum(abs(U @ b[i]) ** 2 for U in ops.values()).reshape(dims)
            for j in range(n):
                m = np.moveaxis(w, j + 1, 0).reshape(4, -1).sum(1)
                errs.append(coin_p * (1 - m[true_pattern(i, flips[j])]))
    return min(Gs), max(Gs), max(errs)
def kron2(ops):
    r = np.eye(1)
    for o in ops: r = np.kron(r, o)
    return r

def ppt_M2(n, delta, cuts=True):
    """Largest flip-averaged gap over PPT operators, with one qubit label per holder.
    Averaging over local label shifts gives E_{g,k} = shift_k E_g (this keeps PPT and both scores)."""
    import cvxpy as cp
    d = 2 ** (n + 1); E = [cp.Variable((d, d), symmetric=True) for _ in (0, 1)]; con = []
    st = lambda i, m: i ^ m
    for g in (0, 1):
        con.append(E[g] >> 0)
        for cut in (range(1, 2 ** n) if cuts else []):         # subsets of holders; S side is the complement
            T = cp.bmat([[E[g][(i & ~cut) | (j & cut), (j & ~cut) | (i & cut)] for j in range(d)] for i in range(d)])
            con.append((T + T.T) / 2 >> 0)
    S = E[0] + E[1]                                           # S is the top bit
    for sr in (0, 1):
        for sc in (0, 1):
            for m in range(2 ** n):                           # sum over shifts is the identity
                val = sum(S[sr * 2 ** n + l, sc * 2 ** n + (l ^ m)] for l in range(2 ** n))
                con.append(val == float(sr == sc and m == 0))
    for j in range(n):
        con.append(sum(S[i, i] for i in range(d) if i >> j & 1) / 2 <= delta)
    XX_ = np.fliplr(np.eye(d))
    pr = cp.Problem(cp.Maximize(cp.trace(XX_ @ (E[0] - E[1])) / 2), con); pr.solve(solver=cp.CLARABEL)
    return pr.value

def hull(n, delta, m=41):
    """Best mixture of product instruments with unequal errors p_j (LP). By the argument in TESTS.md this
    is the exact optimum over all separable, hence all LOCC, instruments."""
    p = np.unique(np.r_[np.linspace(0, .5, m), delta]); g = np.array(list(itertools.product(p, repeat=n)))
    val = np.prod(2 * np.sqrt(g * (1 - g)), axis=1)
    r = linprog(-val, A_ub=g.T, b_ub=[delta] * n, A_eq=np.ones((1, len(g))), b_eq=[1], method='highs')
    return -r.fun

def part2():
    o = []
    for n, d, pred in [(2, .05, .19), (2, .15, .51), (3, .05, .12990), (3, .15, .38971)]:
        lo, hi, err = locc_original(n, d, 1 if n == 2 else d / .25)
        h, u = hull(n, d), ppt_M2(n, d)
        ok = pred - 2e-3 <= lo and err <= d + 1e-9 and hi <= pred + 1e-3 and h <= pred + 1e-3 and u >= pred - 1e-6
        o.append(f"  2 n={n} delta={d}: predicted {pred:.5f}  LOCC protocol {lo:.6f} (all flip settings {lo:.6f}..{hi:.6f}, worst error {err:.6f})"
                 f"  separable optimum {h:.6f}  PPT bound {u:.6f}  {'PASS' if ok else 'MISS'}")
        o.append(f"      rival coherent value {ppt_M2(n, d, False):.6f}, no protocol at all 0")
    return o

def part3():
    o = []
    for d, pred in [(.05, .43589), (.15, .71414)]:
        # Alice reads X fully and reports, S reads X, Bob reads gently then reads his address and reports it, Alice rewrites
        sx = [np.array([[1, 1], [1, 1]]) / 2, np.array([[1, -1], [-1, 1]]) / 2]
        PA = [(np.eye(4) + s * XX) / 2 for s in (1, -1)]; K = gentle(d)
        errs, Gs = {}, {}
        for fA, fB in itertools.product(range(4), repeat=2):
            b = m2_states(2, (fA, fB)); pl, mi = (b[0] + b[1]) / 2 ** .5, (b[0] - b[1]) / 2 ** .5
            G = 0; e = np.zeros((2, 2))
            for a in itertools.product((0, 1), repeat=3):
                U = kron2([sx[a[0]], PA[a[1]], K[a[2]]])
                if sum(a) % 2: G += np.linalg.norm(U @ mi) ** 2 - np.linalg.norm(U @ pl) ** 2
                for i in (0, 1):
                    wB = (abs(U @ b[i]) ** 2).reshape(8, 4).sum(0)      # Bob's pattern, copied to Alice
                    e[i, 1] += wB.sum() - wB[true_pattern(i, fB)]
                    e[i, 0] += wB.sum() - wB[true_pattern(i, fA)]
            errs[fA, fB], Gs[fA, fB] = e, G
        s, lb = sdp_min_delta(2, pred)
        tag = "" if d == .05 else " (not frozen, extra)"
        o += [score(f"3 delta={d}{tag}: gap with rewriting, unflipped", pred, Gs[0, 0]),
              f"      unflipped audit error A,B {errs[0,0].max(0)}; joint-measurement minimum error at this gap {s:.6f} (certified >= {lb:.6f})",
              f"      flip audit, worst error over 16 settings {max(e.max() for e in errs.values()):.6f} (predicted >= 0.25)  "
              f"{'PASS' if max(e.max() for e in errs.values()) >= .25 else 'MISS'};  mean over settings of Alice's error {np.mean([e[:,0].mean() for e in errs.values()]):.4f}"]
    return o

# ---------- part 4 ----------
def y_table(M, eps, q):
    """amplitude of the Y-reading list y on slot i, from the evolved pointers"""
    p, g = pointer(eps, q); yk = {1: np.array([1, 1j]) / 2 ** .5, -1: np.array([1, -1j]) / 2 ** .5}
    ys = np.array(list(itertools.product((1, -1), repeat=M)))
    a = {(n, s): np.vdot(yk[s], p[n]) for n in (0, 1) for s in (1, -1)}
    T = np.array([[np.prod([a[int(j == i), s] for j, s in enumerate(y)]) for y in ys] for i in range(M)])
    return T, ys, g
def part4():
    M = 6; T, ys, g = y_table(M, .1, .02); z = signs(M); c = np.ones(M) / M ** .5
    corr = np.exp(1j * g * ys.T)                              # slot phase to undo for list y
    TA = T * corr                                             # Alice: true readings always used
    o = []; law = abs(T) ** 2
    o.append(f"  4 readings law of a row: same for every slot and uniform, max deviation {abs(law-1/64).max():.1e}; quiet error, miss from evolved pointers 0.02, 0.1")
    def gap(TB):   # TB[i, outcome] corrected amplitudes (branch weights included)
        G = 0
        for s, x in ((z * c, 1), (c, -1)):
            amp = np.einsum('i,i,ia,ib->ab', z * c, s, TA, TB); G += x * (abs(amp) ** 2).sum()
        return G
    o.append(score("4 true pair", 1, gap(T * corr)))
    sw = (T[:, :, None] * corr[:, None, :] / 8).reshape(M, -1)   # true list y, corrected with independent y' (law 1/64)
    o.append(score("4 Bob swapped for an independent copy, same decoder", .04, gap(sw)))
    rows, _ = row_kets(M, .1, .02); Gr = (rows.conj() @ rows.T)
    base = np.outer(c, c) * (1 - np.outer(z, z)) * Gr          # S + Alice held, Bob traced
    o.append(score("4 best decoder without Bob (trace distance)", .2, tn(base) / 2))
    # rows without S: diagonal mixture over slots, whatever x is
    o.append(f"      rows without S (Alice alone, Bob alone, or both): state is sum_i |c_i z_i|^2 (row_i)(row_i)*, change with x = {abs(abs(c)**2-abs(z*c)**2).max():.1e}")
    rng = np.random.default_rng(SEED); N = 400000
    for name, swap, ex in (("true", 0, 1.0), ("swapped", 1, .04)):
        hit = []
        for s in (z * c, c):
            yA, yB, yC = rng.integers(64, size=(3, N))          # lists are uniform for every slot
            ph = 64 * T[:, yA] * T[:, yB] * corr[:, yA] * corr[:, yC if swap else yB]
            p1 = abs((z * c * s) @ ph) ** 2
            hit.append((rng.random(N) < p1).mean())
        se = np.sqrt(sum(h * (1 - h) for h in hit) / N)
        o.append(f"      Monte Carlo {name}: {hit[0]-hit[1]:.5f} +- {se:.5f} ({N} shots per setting), exact {ex}")
    return o

# ---------- part 5 ----------
def part5():
    M = 12; z = signs(M); c = np.ones(M) / M ** .5; o = []
    D = lambda Gr, z: tn(np.outer(c, c) * (1 - np.outer(z, z)) * Gr) / 2
    p, g = pointer(.1, .02)
    ov = lambda i, j: np.prod([np.vdot(p[int(k == i)], p[int(k == j)]) for k in range(M)])
    Gr = np.array([[ov(i, j) for j in range(M)] for i in range(M)])
    o.append(score("5a full coalition, no third row", 1, D(np.ones((M, M)), z)))
    o.append(score("5a full coalition, unheld third row", .2, D(Gr, z)))
    nq = np.prod([np.vdot(p[0], p[0]).real] * M)
    o.append(f"      named and quiet states of S, A, B are multiplied by the third row's norm: named {np.abs(np.diag(Gr)-1).max():.1e}, quiet {abs(nq-1):.1e} from 1, so unchanged")
    E = np.linspace(-9, 9, 6001); w = np.exp(-E ** 2 / 2); w /= w.sum()    # clock energies in units of sigma_E
    i = np.arange(M); ph = np.exp(-1j * .15 * np.outer(i, E)); Gc = (ph * w) @ ph.conj().T
    alt = (-1.0) ** i
    for name, zz, pred in (("halves", z, .7244), ("alternating", alt, .9942)):
        o.append(score(f"5b stopping at i*tau, Gaussian clock, {name}: best decoder", pred, D(Gc, zz)))
        r = np.outer(c, c) * Gc; cz = zz * c
        o.append(f"      other readings: fixed projector on c_z {(cz@(r*np.outer(zz,zz))@cz-cz@r@cz).real:.4f}; two-energy clock of the same spread, best decoder {D(np.cos(.15*(i[:,None]-i)), zz):.4f}")
    # 5c: the setting acts on a packet that is prepared after the seal; sealed S,A,B hold an earlier packet
    seal = [np.kron(np.outer(c, c), np.eye(1)) for x in (0, 1)]
    late = [np.outer(s, s) for s in (c, z * c)]
    o.append(score("5c late-only: D of sealed systems at T", 0, tn(seal[1] - seal[0]) / 2))
    o.append(f"      with the late packet added at T'>T: D = {tn(np.kron(seal[1], late[1]) - np.kron(seal[0], late[0]))/2:.6f}. True by construction, so weak evidence.")
    return o

# ---------- part 6 ----------
def ppt_M4(delta, cuts=True, solver='CLARABEL'):
    """PPT bound for S (4 levels) and two rows of 4 pointers with independent flips.
    Local flips fix E_{g,k} from E_{+,0}. Averages over the local sign symmetries Z_i(S)Z_i(A), Z_i(S)Z_i(B)
    and D_z on S reduce it to 4x4 blocks X_f, f=(f_A,f_B), between |i,e_i+f_A,e_i+f_B>. Partial
    transposition only moves entries between blocks. Row parity is flip-invariant up to a known shift: fix it."""
    import cvxpy as cp
    M = 4; z = signs(M); P = [f for f in range(16) if bin(f).count('1') % 2]; F = [(a, b) for a in P for b in P]
    X = {f: cp.Variable((M, M), symmetric=True) for f in F}; con = [X[f] >> 0 for f in F]; lagr = []
    for ca, cb in ((1, 0), (0, 1), (1, 1)) if cuts else ():
        for a, b in F:
            B = cp.bmat([[X[a ^ (ca * (1 << i ^ 1 << j)), b ^ (cb * (1 << i ^ 1 << j))][i, j] for j in range(M)] for i in range(M)])
            con.append((B + B.T) / 2 >> 0); lagr.append((ca, cb, a, b, con[-1]))
    S = sum(X.values())
    eq = [(i, j, S[i, j] == .5 * (i == j)) for i in range(M) for j in range(i, M) if z[i] == z[j]]
    con += [e[2] for e in eq]
    con += [sum(X[1 << i, b][i, i] for i in range(M) for b in P) * 2 / M >= 1 - delta,
            sum(X[a, 1 << i][i, i] for i in range(M) for a in P) * 2 / M >= 1 - delta]
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(1 - np.outer(z, z), S)) / M), con)
    pr.solve(solver=solver, **({'eps': 1e-7, 'max_iters': 200000} if solver == 'SCS' else {}))
    # Repaired certificate. For any PSD L_k, lA, lB >= 0 and any y the Lagrangian is const + sum_f <C_f, X_f>,
    # and sum_f tr X_f = 2, so the gap is at most const + 2 max(0, largest eigenvalue of any C_f).
    C = {f: (1 - np.outer(z, z)) / M for f in F}
    for ca, cb, a, b, k in lagr:
        w, V = np.linalg.eigh((k.dual_value + k.dual_value.T) / 2); L = (V * np.clip(w, 0, None)) @ V.T
        for i in range(M):
            for j in range(M):
                C[a ^ (ca * (1 << i ^ 1 << j)), b ^ (cb * (1 << i ^ 1 << j))][i, j] += L[i, j]
    lA, lB = (max(0., float(k.dual_value)) for k in con[-2:]); const = -(lA + lB) * (1 - delta)
    for i in range(M):
        for b in P: C[1 << i, b][i, i] += lA * 2 / M; C[b, 1 << i][i, i] += lB * 2 / M
    best = np.inf
    for sg in (1, -1):
        Ym = np.zeros((M, M))
        for i, j, k in eq: Ym[i, j] = Ym[j, i] = sg * float(k.dual_value) / (1 if i == j else 2)
        best = min(best, const + np.trace(Ym) / 2 + 2 * max(0, max(np.linalg.eigvalsh((c + c.T) / 2 - Ym)[-1] for c in C.values())))
    return pr.value, pr.status, best

def ppt_shift(delta, table, z):
    """Second reading of 'independent labels': row = one 4-level address, shifted by an unknown group element."""
    import cvxpy as cp
    M = 4; add = np.array(table); neg = [int(np.where(add[i] == 0)[0][0]) for i in range(M)]
    X = {(a, b): cp.Variable((M, M), symmetric=True) for a in range(M) for b in range(M)}
    con = [v >> 0 for v in X.values()]
    ix = lambda i, a, b: (i * M + a) * M + b
    for ca, cb in ((1, 0), (0, 1), (1, 1)):
        ent = {}
        for (a, b), v in X.items():
            for i in range(M):
                for j in range(M):
                    A, B, A2, B2 = add[i, a], add[i, b], add[j, a], add[j, b]
                    if ca: A, A2 = A2, A
                    if cb: B, B2 = B2, B
                    ent[ix(i, A, B), ix(j, A2, B2)] = v[i, j]
        rr, ss = np.array(list(ent)).T
        _, lab = connected_components(csr_matrix((np.ones(len(rr)), (rr, ss)), shape=(64, 64)), directed=False)
        for comp in [np.where(lab == l)[0] for l in set(lab)]:
            Bm = cp.bmat([[ent.get((r, s), 0) for s in comp] for r in comp]) if len(comp) > 1 else None
            if Bm is not None: con.append((Bm + Bm.T) / 2 >> 0)
    S = sum(X.values())
    con += [S[i, j] == .5 * (i == j) for i in range(M) for j in range(i, M) if z[i] == z[j]]
    con += [sum(X[neg[i], b][i, i] for i in range(M) for b in range(M)) * 2 / M >= 1 - delta,
            sum(X[a, neg[i]][i, i] for i in range(M) for a in range(M)) * 2 / M >= 1 - delta]
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(1 - np.outer(z, z), S)) / M), con); pr.solve(solver=cp.CLARABEL)
    return pr.value

def locc_M4(delta):
    """S announces which opposite pair {0,2} or {1,3} it is in and its sign there; each holder gently reads
    X_iX_j on that pair only."""
    M, N = 4, 16; z = signs(M); rows, _ = row_kets(M, 0, 0); v = 2 * np.sqrt(delta * (1 - delta))
    p, m = np.sqrt((1 + v) / 2), np.sqrt((1 - v) / 2); perm = np.arange(N); rng = np.random.default_rng(SEED)
    bit = [8 >> i for i in range(M)]; Gs, es = [], []
    for fA, fB in [(0, 0)] + [tuple(rng.integers(N, size=2)) for _ in range(40)]:
        A, B = rows[:, perm ^ fA], rows[:, perm ^ fB]
        def branches(amp):
            for pair in ((0, 2), (1, 3)):
                for sg in (1, -1):
                    st = sum(s * amp[i] / 2 ** .5 * np.outer(A[i], B[i]) for i, s in zip(pair, (1, sg)))
                    e = bit[pair[0]] ^ bit[pair[1]]
                    for a in (1, -1):
                        for b in (1, -1):
                            t = (p + m) / 2 * st + a * (p - m) / 2 * st[perm ^ e]
                            yield sg * a * b, (p + m) / 2 * t + b * (p - m) / 2 * t[:, perm ^ e]
        G = sum(np.linalg.norm(t) ** 2 for g, t in branches(z / 2) if g < 0) - sum(np.linalg.norm(t) ** 2 for g, t in branches(np.ones(4) / 2) if g < 0)
        Gs.append(G)
        for i in range(M):
            w = sum(abs(t) ** 2 for _, t in branches(np.eye(4)[i]))
            es += [1 - w[bit[i] ^ fA].sum(), 1 - w[:, bit[i] ^ fB].sum()]
    return min(Gs), max(Gs), max(es)

def part6a():
    lo, hi, e = locc_M4(.05); u, st, cert = ppt_M4(.05); u2, st2, cert2 = ppt_M4(.05, solver='SCS')
    c = ppt_M4(.05, cuts=False)[0]
    return [f"  6 M=4 n=2 delta=0.05 (conjecture 0.19): explicit LOCC {lo:.6f}..{hi:.6f}, worst error {e:.6f}",
            f"      PPT upper bound, independent pointer flips: {u:.6f} (Clarabel, {st}), {u2:.6f} (SCS, {st2}); bound certified by repaired duals {min(cert, cert2):.6f}; without PPT (coherent) {c:.6f}"]
def part6b():
    Z4 = [[(i + j) % 4 for j in range(4)] for i in range(4)]; V4 = [[i ^ j for j in range(4)] for i in range(4)]
    r = [(n, ppt_shift(.05, t, np.array(z))) for n, t, z in
         (("cyclic, halves", Z4, [1, 1, -1, -1]), ("cyclic, alternating", Z4, [1, -1, 1, -1]), ("bitwise", V4, [1, 1, -1, -1]))]
    return ["      other label groups (address shifted, not pointers flipped), PPT bound: " + "; ".join(f"{n} {v:.6f}" for n, v in r)]

JOBS = [(part1, 10), (part1, 12), (part2,), (part3,), (part4,), (part5,), (part6a,), (part6b,)]
def run(j):
    warnings.filterwarnings("ignore"); t = time.time(); r = j[0](*j[1:])
    print(f"[{j[0].__name__} {time.time()-t:.0f}s]", file=sys.stderr); return r
if __name__ == "__main__":
    print("P57 holdout, seed", SEED)
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(run, JOBS): print("\n".join(r), flush=True)
