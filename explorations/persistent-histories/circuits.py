"""Exact gate-level simulation of the two matching circuits in THEOREM.md. Usage: python circuits.py  (about 20 s)

Checks, for every basis word and after every layer, that the word is still readable, then compares the interference
gap with the bounds. Q is the chance that a watcher who looks after every layer ever sees the word change. W counts
the wrong words each gate could write. No measured data."""
import numpy as np
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1]).astype(complex)
I = np.eye(2); H = (X + Z) / 2**.5; CX = np.kron(np.diag([1, 0]), I) + np.kron(np.diag([0, 1]), X)
CH = np.kron(np.diag([1, 0]), I) + np.kron(np.diag([0, 1]), H)
A = (I - 1j * X) / 2**.5                       # A Z A^dag = Y up to sign, fixed below
if np.allclose(A @ Z @ A.conj().T, -Y): A = A.conj().T
assert np.allclose(A @ Z @ A.conj().T, Y)

def act(psi, G, q):
    k = len(q); p = np.moveaxis(psi, q, range(k)); s = p.shape
    return np.moveaxis((G @ p.reshape(2**k, -1)).reshape(s), range(k), q)

def fan(c):                                    # copy one control onto n wires in ceil(log2 n) layers
    out, have = [], 1
    while have < len(c):
        out.append([(CX, [c[i], c[have + i]]) for i in range(min(have, len(c) - have))]); have *= 2
    return out

def inv(layers): return [[(G.conj().T, q) for G, q in L] for L in reversed(layers)]

def simulate(n, N, layers, verdict):
    """verdict: (wire, projector) for the final bit. Returns gap, worst e over words and layers, Q, W, depth."""
    d = 2**n; cols = np.zeros((2**N, d), complex); cols[np.arange(d) * 2**(N - n), np.arange(d)] = 1
    sh = (2,) * N + (d,); full = cols.sum(1).reshape(sh[:-1] + (1,)) / d**.5; un = cols.reshape(sh); mon = un.copy()
    keep = np.zeros((d, 2**(N - n), d)); keep[np.arange(d), :, np.arange(d)] = 1; keep = keep.reshape(sh)
    e = 0; W = 0
    for L in layers:
        used = [i for _, q in L for i in q]; assert len(used) == len(set(used)), "gates in a layer overlap"
        for G, q in L:
            full, un, mon = act(full, G, q), act(un, G, q), act(mon, G, q)
            rec = [i for i, w in enumerate(q) if w < n]
            if rec:                             # gates that are diagonal in the word can't change it
                g = G.reshape((2,) * (2 * len(q))); k = len(q)
                for i in rec:
                    if max(np.abs(np.take(np.take(g, a, i), 1 - a, k + i - 1)).max() for a in (0, 1)) > 1e-12: W += 1
        mon = mon * keep; e = max(e, 1 - (np.abs(un * keep)**2).sum(tuple(range(N))).min())
    Q = 1 - (np.abs(mon)**2).sum() / d
    w, P = verdict; pf, pu = act(full, P, [w]), act(un, P, [w])
    return (np.abs(pf)**2).sum() - (np.abs(pu)**2).sum() / d, e, Q, W, len(layers)

def one_shot(n, eta):
    """Cat state on n controls, one layer of weak rotations, undo the cat. Record wires 0..n-1."""
    c = list(range(n, 2 * n)); R = np.cos(eta) * np.eye(4) - 1j * np.sin(eta) * np.kron(X, Z)
    L = [[(H, [c[0]])]] + fan(c) + [[(R, [j, c[j]]) for j in range(n)]] + inv(fan(c))
    ph = np.exp(-2j * n * eta) if n * eta < np.pi / 2 else -1
    v = np.array([1, -1j * np.sign(np.sin(2 * n * eta)) if n * eta < np.pi / 2 - 1e-9 else -1]) / 2**.5
    return simulate(n, 2 * n, L, (c[0], np.outer(v, v.conj())))

def toffoli_not(k):                            # flips the last wire when all k controls are 1
    G = np.eye(2**(k + 1), dtype=complex); G[-2:, -2:] = X; return G

def rounds(n, K, total=np.pi / 2):
    """K rounds of W S W S with W = exp(-i eta X_tot Y_c); S flips the sign when c = 1 and some X_j = -1.
    Each round is a rotation by 2 n eta on the uniform word state only. n must be 2 or 4 here."""
    c = list(range(n, 2 * n)); eta = total / (2 * n * K); f = fan(c)
    R = np.cos(eta) * np.eye(4) - 1j * np.sin(eta) * np.kron(X, Z)
    Wr = [[(A.conj().T, [c[0]])]] + f + [[(R, [j, c[j]]) for j in range(n)]] + inv(f) + [[(A, [c[0]])]]
    t = list(range(2 * n, 2 * n + n)); N = 3 * n      # t[j] = 1 when control on and X_j = +1
    ch = [[(CH, [c[j], j]) for j in range(n)]]
    T1 = np.kron(np.diag([1, 0]), np.eye(4)) + np.kron(np.diag([0, 1]), np.kron(np.diag([1, 0]), X) + np.kron(np.diag([0, 1]), I))
    t1 = [[(T1, [c[j], j, t[j]]) for j in range(n)]]
    if n == 2: tree = []; last = [t[0], t[1]]
    else:
        u = [N, N + 1]; N += 2; tof = toffoli_not(2)
        tree = [[(tof, [t[0], t[1], u[0]]), (tof, [t[2], t[3], u[1]])]]; last = u
    CZ = np.diag([1, 1, 1, -1]).astype(complex)
    S = f + ch + t1 + tree + [[(CZ, last), (Z, [c[0]])]] + inv(tree) + inv(t1) + inv(ch) + inv(f)
    return simulate(n, N, (Wr + S + Wr + S) * K, (c[0], np.diag([0, 1]).astype(complex)))

if __name__ == "__main__":
    print("One weak collective pulse. Bound A: (2 sqrt(C)+1) sum of sqrt(e) over layers; bound B: 2 sqrt(WQ)+Q")
    for n in (2, 3, 4, 5, 6):
        G, e, Q, W, T = one_shot(n, np.pi / (2 * n)); print(f"n={n} gap={G:.4f} (1-cos^n(pi/n))/2={.5*(1+1)-.5*(1-np.cos(np.pi/n)**n):.4f} e={e:.4f} Q={Q:.4f} pi^2/(4n)={np.pi**2/4/n:.4f} W={W} layers={T}")
    for n in (2, 4, 6):
        G, e, Q, W, T = one_shot(n, .02 / n); print(f"weak n={n} gap={G:.6f} sqrt(WQ)={np.sqrt(W*Q):.6f} ratio={G/np.sqrt(W*Q):.5f}")
    print("Repeated rounds, word corrected inside the rare branch")
    for n, Ks in ((2, (1, 2, 4, 8)), (4, (1, 2, 4, 8, 16))):
        for K in Ks:
            G, e, Q, W, T = rounds(n, K); print(f"n={n} K={K} gap={G:.4f} worst e at any layer={e:.5f} e*n*K^2={e*n*K*K:.3f} Q={Q:.4f} 2sqrt(WQ)+Q={2*np.sqrt(W*Q)+Q:.3f} layers={T}")
