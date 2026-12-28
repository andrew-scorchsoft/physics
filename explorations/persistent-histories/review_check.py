"""Referee's independent attacks on THEOREM.md. numpy only; shares no code with circuits.py.
python review_check.py lemmas | search SEED SECONDS | factor2 | clock | pulses | sharp | fanin | pairs | continuous | steered
Every number is a calculation; no measured data."""
import sys, time
import numpy as np
from itertools import product
rng = np.random.default_rng(0)
def rand_u(k, eps=None):
    H = rng.normal(size=(k, k)) + 1j * rng.normal(size=(k, k)); H = H + H.conj().T
    return expi(H * (eps if eps else 1))
def expi(H):
    w, v = np.linalg.eigh(H); return (v * np.exp(-1j * w)) @ v.conj().T
def nrm2(v): return float((np.abs(v)**2).sum())

# ---------- circuits as full matrices on R (d words) x A (a dims); index = word*a + ancilla ----------
def tnorm(M, d, a):                                       # half trace norm after reading R
    B = M.reshape(d, a, d, a)[np.arange(d), :, np.arange(d), :]
    return .5 * np.abs(np.linalg.eigvalsh((B + B.conj().transpose(0, 2, 1)) / 2)).sum()
def deph(M, d, a):
    B = M.reshape(d, a, d, a) * np.eye(d)[:, None, :, None]; return B.reshape(d * a, d * a)
def run(V0, Us, d, a):
    """V0 columns: sqrt(p_x)|x>|r_x>. Returns D(watched,unwatched), D(coherent,dephased), Q, sum eps_s, eps_T."""
    V, A = V0.copy(), V0.copy(); s = V0.sum(1); rho = V0 @ V0.conj().T
    own = np.eye(d).repeat(a, 0); eps = []
    for U in Us:
        V = U @ V; A = own * (U @ A); s = U @ s; rho = deph(U @ rho @ U.conj().T, d, a)
        eps.append(np.sqrt(nrm2((1 - own) * V)))
    c = np.outer(s, s.conj())
    return tnorm(c - rho, d, a), tnorm(c - V @ V.conj().T, d, a), max(1 - nrm2(A), 1e-300), sum(eps), eps[-1]

# ---------- Lemmas 1 and 2: worst-case constant found exactly as an eigenvalue ----------
def worst(U, d, a):
    """sup |K phi|^2 / sum_x |K P_x phi|^2, K = word-changing part of U."""
    off = np.kron(1 - np.eye(d), np.ones((a, a))); K = U * off; M = K.conj().T @ K
    P = deph(M, d, a); w, v = np.linalg.eigh(P); k = w > 1e-10
    if not k.any(): return 0.
    X = v[:, k] / np.sqrt(w[k]); return np.linalg.eigvalsh(X.conj().T @ M @ X)[-1]
def lemmas():
    global rng
    t0 = time.time(); best = {}
    while time.time() - t0 < 50:
        eps = 10**rng.uniform(-2.5, 0)
        # wires: r0 r1 r2 | a0 a1. layer types with sum of c in brackets
        def g1(): return rand_u(4, eps)                   # record + ancilla, c=1
        def ctl():                                        # controlled by record, c=0
            return np.kron(np.diag([1, 0]), rand_u(2)) + np.kron(np.diag([0, 1]), rand_u(2))
        def swapish():                                    # partial swap of word qubit with ancilla
            S = np.eye(4)[[0, 2, 1, 3]]; return expi(S * rng.uniform(0, 3))
        g = [g1, swapish, ctl][rng.integers(3)]; h = [g1, swapish, ctl][rng.integers(3)]
        U = np.einsum('abcd,efgh->aebfcgdh', g().reshape((2,) * 4), h().reshape((2,) * 4)).reshape(16, 16)
        c = (g is not ctl) + (h is not ctl); best[f'two pairs, sum c={c}'] = max(best.get(f'two pairs, sum c={c}', 0), worst(U, 4, 4))
        G = rand_u(4, eps); L = np.kron(G, g1())          # r0r1 gate (c=3) and r2,a0 gate (c=1)
        best['two-record gate + mixed, sum c=4'] = max(best.get('two-record gate + mixed, sum c=4', 0), worst(L, 8, 2))
        best['two-record gate alone, c=3'] = max(best.get('two-record gate alone, c=3', 0), worst(G, 4, 1))
        L = np.kron(rand_u(2, eps), np.kron(rand_u(2, eps), rand_u(2, eps)))
        best['three 1-qubit, sum c=3'] = max(best.get('three 1-qubit, sum c=3', 0), worst(L, 8, 1))
    for k, v in sorted(best.items()): print(f'{k}: worst constant found {v:.5f}')
    # light-cone version (Theorem 4): brickwork on r0 r1 r2 r3
    b = 0
    for _ in range(300):
        eps = 10**rng.uniform(-2, 0); I2 = np.eye(2)
        U = np.kron(rand_u(4, eps), rand_u(4, eps)); W = np.kron(np.kron(I2, rand_u(4, eps)), I2)
        b = max(b, worst(W @ U, 16, 1))                   # b = 4 here, allowed n^2 2^(b-1) = 128
    print(f'Theorem 4, two brick layers on 4 qubits: worst constant {b:.3f}, allowed 128')

# ---------- Random-restart evolutionary maximisation of the three ratios ----------
def subgroups(n):
    out = {(0,)}
    for k in range(1, n + 1):
        for gens in product(range(1, 2**n), repeat=k):
            S = {0}
            for g in gens: S |= {s ^ g for s in S}
            out.add(tuple(sorted(S)))
    return sorted(out, key=len)
def search(seed, seconds):
    global rng
    rng = np.random.default_rng(seed); t0 = time.time(); best = {}
    while time.time() - t0 < seconds:
        n = int(rng.integers(1, 4)); m = int(rng.integers(1, 4)); m = min(m, 5 - n) if n + m > 5 and rng.random() < .8 else m
        N = int(rng.integers(1, 7)); d, a = 2**n, 2**m; subs = subgroups(n)
        # G_j can move x to x+s only for s in a random subgroup, so c = |subgroup| - 1; arbitrary on A
        ch = [subs[rng.integers(len(subs))] for _ in range(N)]; cs = [len(s) - 1 for s in ch]
        if sum(cs) == 0: continue
        x = np.arange(d); masks = [np.kron(np.isin(x[:, None] ^ x[None], s), np.ones((a, a))) for s in ch]
        which = int(rng.integers(3)); target = [None, .003, .03, .1, .3, .6][rng.integers(6)]; W = sum(cs); C = max(cs)
        def build(p):
            V0 = np.zeros((d * a, d), complex)
            for i in range(d): V0[i * a:(i + 1) * a, i] = p[0][i] * p[1][i] / np.linalg.norm(p[1][i])
            return V0 / np.linalg.norm(p[0]), [expi((H + H.conj().T) * M / 2) for H, M in zip(p[2:], masks)]
        def score(p):
            Dw, Dc, Q, se, eT = run(*build(p), d, a); b = np.sqrt(W * Q)
            if Q < 1e-9: return -1, 0, Q
            r = [Dw / (b + Q / 2), Dc / (2 * b + Q), Dc / ((2 * C**.5 + 1) * se + eT**2 / 2)][which]
            return r - (0 if target is None else 2 * abs(np.log(Q / target)) * .1), r, Q, Dc / (b + Q / 2)
        sc = 10**rng.uniform(-1.5, 0)
        p = [np.ones(d) + .3 * rng.normal(size=d), np.eye(1, a) + .1 * rng.normal(size=(d, a))]
        p += [sc * (rng.normal(size=(d * a, d * a)) + 1j * rng.normal(size=(d * a, d * a))) / np.sqrt(a * d) for _ in range(N)]
        cur = score(p); sig = .3; t1 = time.time()
        while time.time() - t1 < min(12, seconds / 5) and time.time() - t0 < seconds and sig > 1e-5:
            q = [p[0] + sig * rng.normal(size=d) * (rng.random() < .5), p[1] + sig * rng.normal(size=(d, a)) * (rng.random() < .5)]
            q += [H + sig * (rng.normal(size=H.shape) + 1j * rng.normal(size=H.shape)) * np.abs(H).mean() * (rng.random() < .6) for H in p[2:]]
            new = score(q)
            if new[0] > cur[0]: p, cur = q, new; sig *= 1.3
            else: sig *= .97
        key = (['T1 D/(sqrt(WQ)+Q/2)', 'Cor D/(2sqrt(WQ)+Q)', 'T2 ratio'][which], str(target))
        if cur[1] > best.get(key, (0,))[0]: best[key] = (cur[1], cur[2], n, m, N, W)
    for k, v in sorted(best.items()): print(seed, k, f'max {v[0]:.4f} at Q={v[1]:.4f} n={v[2]} anc={v[3]} gates={v[4]} W={v[5]}')

# ---------- Is the factor 2 in the corollary needed? ----------
def factor2():
    """J weak gates exp(-i th X_1 Y_c), then, only if c=1, the reflection (2|u><u|-1)X_1 on the word."""
    Y = np.array([[0, -1j], [1j, 0]]); X = np.array([[0, 1], [1, 0]])
    for n in (1, 2, 3, 4):
        d = 2**n; X1 = np.kron(X, np.eye(d // 2)); R = (2 * np.ones((d, d)) / d - np.eye(d)) @ X1
        fix = np.kron(np.eye(d), np.diag([1, 0])) + np.kron(R, np.diag([0, 1]))
        V0 = np.kron(np.eye(d), [[1], [0]]) / d**.5 + 0j
        for J, ang in ((4, .02), (30, .02), (30, .4), (1000, .02)):
            th = ang / J; G = np.cos(th) * np.eye(2 * d) - 1j * np.sin(th) * np.kron(X1, Y)
            Dw, Dc, Q, se, eT = run(V0, [G] * J + [fix], d, 2); W = J + d - 1; b = np.sqrt(W * Q)
            print(f'n={n} J={J} angle={ang}: D/(sqrt(WQ)+Q/2)={Dc/(b+Q/2):.4f}  D/(2sqrt(WQ)+Q)={Dc/(2*b+Q):.4f}  watched-unwatched/(sqrt(WQ)+Q/2)={Dw/(b+Q/2):.4f}  limit 2-2/d={2-2/d}')

# ---------- Theorem 3 with a write time decided off the record ----------
def clock():
    """Wires: cell (blank,0,1) x control q. q=|+>. Step 1 writes 1 if q=0. Step 2 writes 1 if q=1."""
    P = np.eye(3)[[2, 1, 0]]                              # swaps blank and 1
    S1 = np.kron(P, np.diag([1, 0])) + np.kron(np.eye(3), np.diag([0, 1]))
    S2 = np.kron(P, np.diag([0, 1])) + np.kron(np.eye(3), np.diag([1, 0]))
    s = np.kron([1, 0, 0], [1, 1]) / 2**.5 + 0j; r = np.outer(s, s)
    for S in (S1, S2): s = S @ s; r = deph(S @ r @ S.T, 3, 2)
    print('final cell reads 1 with prob', round((np.abs(s[4:])**2).sum(), 12), '; written entries changed: never, so Q=0, W=0')
    print('watched against unwatched distance', tnorm(np.outer(s, s.conj()) - r, 3, 2))

# ---------- Repeated pulses: per-word error at every sub-layer, and one audit at a random sub-layer ----------
def pulses():
    H1 = np.array([[1, 1], [1, -1]]) / 2**.5
    for n in (2, 3, 4, 5, 6):
        d = 2**n; H = np.ones((1, 1))
        for _ in range(n): H = np.kron(H, H1)
        wt = np.array([n - 2 * bin(i).count('1') for i in range(d)]); s2 = 1 - 2 * (np.arange(d) > 0)
        def ops(eta):
            C = (H * np.cos(eta * wt)) @ H; S = (H * np.sin(eta * wt)) @ H
            w = lambda v: np.stack([C @ v[0] - S @ v[1], S @ v[0] + C @ v[1]])
            ch = lambda v: np.stack([v[0], H @ v[1]]); ph = lambda v: np.stack([v[0], s2[:, None] * v[1]])
            return [ch, ph, ch, w] * 2                    # s then w, twice, applied in this order
        for K in (1, 2, 4, 8, 32, 128):
            L = ops(np.pi / (4 * n * K)) * K; e = []; v = np.stack([np.eye(d), np.zeros((d, d))]); u = v.sum(2, keepdims=True) / d**.5
            for f in L: v = f(v); u = f(u); e.append(1 - np.einsum('bxx->x', np.abs(v)**2).min())
            gap = (np.abs(u[1])**2).sum() - (np.abs(v[1])**2).sum() / d; txt = ''
            if n <= 4 and K <= 8:                          # audit after sub-layer s, then finish; idle for as long again
                G = []
                for s in range(1, len(L) + 1):
                    v = np.stack([np.eye(d), np.zeros((d, d))]); u = v.sum(2, keepdims=True) / d**.5
                    for f in L[:s]: u, v = f(u), f(v)
                    # one column per audit outcome; the two meter values stay coherent
                    Uc = np.stack([np.diag(u[0, :, 0]), np.diag(u[1, :, 0])])
                    Vc = np.stack([(np.eye(d)[:, :, None] * v[b][:, None, :]).reshape(d, -1) for b in (0, 1)])
                    for f in L[s:]: Uc, Vc = f(Uc), f(Vc)
                    G.append((np.abs(Uc[1])**2).sum() - (np.abs(Vc[1])**2).sum() / d)
                txt = f' mean gap with one random audit={np.mean(G):.3f}, with an equal idle period after={(np.mean(G)+gap)/2:.3f}'
            print(f'n={n} K={K} gap={gap:.4f} worst e={max(e):.2e} e/(pi^2/(16nK^2)+2/2^n)={max(e)/(np.pi**2/16/n/K**2+2/d):.3f}{txt}')

# ---------- The two leading-order examples ----------
def sharp():
    X = np.array([[0, 1], [1, 0]]); I = np.eye(2)
    for n, T in ((1, 1), (2, 3), (3, 4), (4, 5)):
        d = 2**n; xs = np.arange(d)
        for th in (1e-3, .1 / (n * T)):                    # cat state held as one logical control: every Z_c agrees
            Us = []
            for t in range(T):
                for j in range(n):
                    Xj = np.kron(np.kron(np.eye(2**j), X), np.eye(2**(n - 1 - j)))
                    Us.append(np.cos(th) * np.eye(2 * d) - 1j * np.sin(th) * np.kron(Xj, np.diag([1, -1])))
            V0 = np.kron(np.eye(d), [[1], [1]]) / (2 * d)**.5 + 0j
            Dw, Dc, Q, *_ = run(V0, Us, d, 2); W = n * T
            print(f'small gates n={n} T={T} th={th:.4f}: watched {Dw/np.sqrt(W*Q):.5f} dephased {Dc/np.sqrt(W*Q):.5f}  Q/(1-cos^2nT)={Q/(1-np.cos(th)**(2*W)):.6f}')
        for v in (1e-3, .1):
            rot = np.array([[np.cos(v), -np.sin(v)], [np.sin(v), np.cos(v)]]); u = np.ones((d, d)) / d
            G = np.kron(np.eye(d) - u, I) + np.kron(u, rot); V0 = np.kron(np.eye(d), [[1], [0]]) / d**.5 + 0j
            Dw, Dc, Q, *_ = run(V0, [G], d, 2); b = np.sqrt((d - 1) * Q)
            print(f'global gate n={n} angle={v}: watched {Dw/b:.5f} dephased {Dc/b:.5f} Q/formula={Q*d*d/(d-1)/np.sin(v)**2:.6f}')

# ---------- Fan-in is not fan-out ----------
def fanin():
    """A permutation gate where word 0 can become any other word, yet no word has more than two sources."""
    for d in (4, 6):
        a = d; free = {x: list(range(a)) for x in range(d)}; U = np.zeros((d * a, d * a)); used = {x: 0 for x in range(d)}
        def move(x, y, k):
            for _ in range(k): U[y * a + free[y].pop(), x * a + used[x]] = 1; used[x] += 1
        for y in range(1, d): move(0, y, 1)
        for k in range(1, d): move(k, k - 1, d - k)
        for x in range(d): move(x, x, a - used[x])
        assert np.allclose(U @ U.T, np.eye(d * a))
        nz = np.abs(U.reshape(d, a, d, a)).sum((1, 3)) * (1 - np.eye(d)) > 0
        print(f'd={d}: most sources of one word (c) = {nz.sum(1).max()}, most wrong words one word can become = {nz.sum(0).max()}')

# ---------- Second pass ----------
def pairs():
    """BLIND.md Circuit B. The GHZ state is held as one logical control g, since only Z_g is ever used."""
    for n in (4, 6):
        d = 2**n; h = n // 2; x = np.arange(d); bit = lambda i: (x >> i) & 1
        cz = 1 - 2 * (sum(bit(i) for i in range(h)) % 2)
        for t in range(1, h + 1):
            for name, th in (('quarter turn', np.pi / (2 * t * n)), ('half turn', np.pi / (t * n))):
                L = ['cz']
                for r in range(t): L.append([(1 << i) | (1 << (h + (i + r) % h)) for i in range(h)])
                L.append('cz')
                def f(v, l):                              # v[g, word, column]
                    if l == 'cz': return np.stack([v[0], cz[:, None] * v[1]])
                    for m in l: v = np.cos(th) * v + 1j * np.sin(th) * v[:, x ^ m]
                    return v
                g0 = np.ones((2, 1, 1)) / 2**.5; V = g0 * np.eye(d)[None] + 0j; u = V.sum(2, keepdims=True) / d**.5; e = []
                states = []
                for l in L: V, u = f(V, l), f(u, l); e.append(1 - (np.abs(V[:, x, x])**2).sum(0)); states.append((V, u))
                def coh(v): return (v[0].conj() * v[1]).sum()      # meter coherence summed over words and columns
                zc, zd = coh(u), coh(V) / d; ph = (zc - zd) / abs(zc - zd)
                gap = abs(zc - zd); aud = []                      # best equatorial verdict; probability = 1/2 + Re(..)
                for k in range(len(L)):                           # audit after layer k+1, then finish; fixed verdict
                    V, u = states[k]; Uc = np.stack([np.diag(u[g, :, 0]) for g in (0, 1)])
                    Vc = np.stack([(np.eye(d)[:, :, None] * V[g][:, None, :]).reshape(d, -1) for g in (0, 1)])
                    for l in L[k + 1:]: Uc, Vc = f(Uc, l), f(Vc, l)
                    aud.append((np.conj(ph) * (coh(Uc) - coh(Vc) / d)).real)
                e = np.array(e)
                print(f'n={n} t={t} {name}: best gap={gap:.4f} logical-Y gap={abs((zc-zd).imag):.4f} worst e={e.max():.4f} bound theta^2 tn/2={th*th*t*n/2:.4f} spread over words={np.ptp(e,axis=1).max():.1e} e by layer={np.round(e.max(1),4)} mean gap, one audit during these layers={np.mean(aud):.3f} least={min(aud):.3f}')

def continuous():
    """Two record qubits, two ancilla qubits, H = record-preserving part H0 + 1-local flips. A look every tau."""
    r = np.random.default_rng(5); X = np.array([[0, 1], [1, 0]]); I = np.eye(2); worst = {}
    for trial in range(60):
        herm = lambda k: (lambda M: M + M.conj().T)(r.normal(size=(k, k)) + 1j * r.normal(size=(k, k)))
        V = np.kron(np.kron(X, I), herm(4)) + np.kron(np.kron(I, X), herm(4)); V *= r.uniform(.2, 1.5) / np.linalg.norm(V, 2)
        for scale in (0, 1, 30):
            H0 = np.zeros((16, 16), complex)
            for i in range(4): H0[4*i:4*i+4, 4*i:4*i+4] = herm(4)
            H0 *= scale / np.linalg.norm(H0, 2); eta = np.linalg.norm(V, 2)
            V0 = np.zeros((16, 4), complex)
            for i in range(4): V0[4*i, i] = .5
            for N in (4, 32, 256):
                U = expi((H0 + V) / N); Dw, Dc, Q, *_ = run(V0, [U] * N, 4, 4)
                b = np.sqrt(2 * N * Q) + Q / 2; full = b + eta**2 / N * (1 + 2**.5 / 2)
                k = (scale, N); w = worst.get(k, (0, 0, 0)); worst[k] = (max(w[0], Dw / full), max(w[1], Dw / b), max(w[2], Q / (eta**2 / N)))
    for k, v in worst.items(): print(f'|H0|={k[0]} looks={k[1]}: worst D/bound={v[0]:.3f} D/(leading terms only)={v[1]:.3f} Q/(eta_V^2 T tau)={v[2]:.3f}')

def steered():
    """Theorem 3 again: one shared "nothing written" cell, used at whichever step, is not enough."""
    # cells: K (blank,1), N (blank,"nothing"), control q. Step 1: q=0 writes K, q=1 writes N. Step 2: the other one.
    X = np.array([[0, 1], [1, 0]]); I = np.eye(2); P0, P1 = np.diag([1, 0]), np.diag([0, 1])
    K = np.kron(np.kron(X, I), I); N = np.kron(np.kron(I, X), I); q0, q1 = (np.kron(np.eye(4), P) for P in (P0, P1))
    s = np.kron([1, 0, 0, 0], [1, 1]) / 2**.5 + 0j; rho = np.outer(s, s)
    for G in (K @ q0 + N @ q1, N @ q0 + K @ q1): s = G @ s; rho = deph(G @ rho @ G.T, 4, 2)
    print('one shared "nothing" cell: Q=W=0, distance', round(tnorm(np.outer(s, s.conj()) - rho, 4, 2), 6))

if __name__ == '__main__':
    a = sys.argv[1:] or ['clock']
    search(int(a[1]), float(a[2])) if a[0] == 'search' else {'lemmas': lemmas, 'factor2': factor2, 'clock': clock, 'pulses': pulses, 'sharp': sharp, 'fanin': fanin, 'pairs': pairs, 'continuous': continuous, 'steered': steered}[a[0]]()
