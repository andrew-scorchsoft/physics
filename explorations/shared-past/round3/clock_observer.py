"""Is the clock an observer?  Checks for CLOCK-OBSERVER.md.   Under a minute.
  OPENBLAS_NUM_THREADS=1 python3 clock_observer.py
Notation: signal slot i, clock hand offset k, row label a=i+k (mod N).  Free evolution is undone.
sigma_i is the clock's own state when the event was in slot i.  D is a trace distance.
"""
import numpy as np
from math import comb
rng = np.random.default_rng(2912)
dag = lambda A: A.conj().T
tn = lambda A: np.linalg.svd(A, compute_uv=False).sum()
def sq(A):
    w, v = np.linalg.eigh((A + dag(A)) / 2); return (v * np.sqrt(np.clip(w, 0, None))) @ dag(v)
fid = lambda a, b: tn(sq(a) @ sq(b))
def rvec(n): v = rng.normal(size=n) + 1j * rng.normal(size=n); return v / np.linalg.norm(v)
def shift(n): return np.roll(np.eye(n), 1, axis=0)
halves = lambda M: np.array([1] * (M // 2) + [-1] * (M // 2))
alt = lambda M: np.array([1, -1] * (M // 2))

def stamped(phi, rows, M):
    """amplitude tensor [slot, hand, row] for a flat packet; rows[a] = row state for label a"""
    N = len(phi)
    return np.array([[phi[k] * rows[(i + k) % N] for k in range(N)] for i in range(M)]) / np.sqrt(M)
def clock_states(T): return [M_ @ dag(M_) * len(T) for M_ in T]
def D_without_clock(T, z):
    """trace distance on signal+row, computed directly (not through a fidelity)"""
    M, N, L = T.shape
    A = T.transpose(0, 2, 1).reshape(M * L, N); B = (z[:, None, None] * T).transpose(0, 2, 1).reshape(M * L, N)
    return tn(A @ dag(A) - B @ dag(B)) / 2
def spread(S): return max(tn(a - b) / 2 for a in S for b in S)
def Fpm(S, z): return fid(sum(s for s, t in zip(S, z) if t > 0) * 2 / len(z), sum(s for s, t in zip(S, z) if t < 0) * 2 / len(z))

print("1. Stamping by looking at the hand, N = M = 8, random (blurred) clock state")
M = N = 8
for name, rows in [("perfect row", np.eye(N)),
                   ("imperfect row, shift-symmetric", np.array([np.roll(np.r_[np.sqrt([.7, .2, .1]), np.zeros(N - 3)], a) for a in range(N)])),
                   ("coarse row, one label per 2 hands", np.eye(N)[np.arange(N) // 2]),
                   ("random row states", np.array([rvec(4) for _ in range(N)]))]:
    T = stamped(rvec(N), rows, M); S = clock_states(T)
    print(f"   {name:36s} slot trace in clock {spread(S):.4f}   joint test without clock {D_without_clock(T, halves(M)):.4f}   fidelity rule {Fpm(S, halves(M)):.4f}")
sharp = np.eye(N)[3]
T = stamped(sharp, np.eye(N)[np.arange(N) // 2], M); print(f"   sharp hand, coarse row: trace {spread(clock_states(T)):.4f}, test {D_without_clock(T, halves(M)):.4f}")
S = [np.outer(np.eye(N)[(3 + i) % N], np.eye(N)[(3 + i) % N]) for i in range(M)]
print(f"   clock STOPPED by the event: trace {spread(S):.4f}, joint test without it {Fpm(S, halves(M)):.4f}")

print("2. Energy: stamp V = sum |i><i| |k><k| X^(i+k) against total and clock-only evolution, N = 4")
n = 4; X = shift(n); V = np.zeros((n**3,) * 2)
for i in range(n):
    for k in range(n):
        V += np.kron(np.kron(np.diag(np.eye(n)[i]), np.diag(np.eye(n)[k])), np.linalg.matrix_power(X, (i + k) % n))
tot = np.kron(np.kron(dag(X), X), np.eye(n)); clk = np.kron(np.kron(np.eye(n), X), np.eye(n))
print(f"   |[V, total step]| = {np.linalg.norm(V @ tot - tot @ V):.1e}   |[V, clock step]| = {np.linalg.norm(V @ clk - clk @ V):.2f}")

print("3. Left-out clocks = a random offset with law |phi|^2 (signal, two rows, joint clock state), M = 4")
M = 4; ph = rvec(M * M).reshape(M, M); psi = np.zeros((M,) * 5, complex); mix = 0
for i in range(M):
    for k in range(M):
        for l in range(M): psi[i, (i + k) % M, (i + l) % M, k, l] += ph[k, l] / 2
R = psi.reshape(M**3, M * M); R = R @ dag(R)
for k in range(M):
    for l in range(M):
        v = np.zeros((M,) * 3)
        for i in range(M): v[i, (i + k) % M, (i + l) % M] = .5
        mix = mix + abs(ph[k, l])**2 * np.outer(v, v)
print(f"   difference {np.linalg.norm(R - mix):.1e}")
F4 = np.exp(-2j * np.pi * np.outer(range(M), range(M)) / M) / 2
for x, z in [(0, np.ones(M)), (1, halves(M))]:
    q = np.einsum('ai,bj,ck,ijkuv->abcuv', F4, F4, F4, z[:, None, None, None, None] * psi)
    P = (abs(q)**2).sum((3, 4)); p0 = sum(P[a, b, c] for a in range(M) for b in range(M) for c in range(M) if (a + b + c) % M == 0)
    print(f"   sign {'on ' if x else 'off'}: three separate Fourier readings sum to 0 with probability {p0:.4f} (clocks absent, labels destroyed)")

print("4. Bound: joint test without clock >= 2 p_max - 1.  Attack with random and coarse rows")
worst = 9
for t in range(4000):
    M = N = int(rng.choice([4, 6, 8])); p = rng.uniform(.5, 1); e = abs(rvec(N - 1))**2 * (1 - p)
    phi = np.sqrt(np.r_[p, e]); L = int(rng.integers(2, N + 1))
    rows = np.array([rvec(L) for _ in range(N)]) if t % 2 else np.eye(L)[rng.integers(0, L, N)] * rng.choice([1, -1], N)[:, None]
    z = rng.permutation(halves(M)); worst = min(worst, D_without_clock(stamped(phi, rows, M), z) - (2 * p - 1))
print(f"   smallest margin over 4000 trials {worst:.4f} (must be >= 0)")

print("5. Coarse row: tick = b slots, clock hand spread evenly over w slots, M = N = 32, fast and slow sign")
M = N = 32
print("     b  w   trace   test(slow)  test(alternating)")
for b in (1, 4, 8):
    for w in (1, 2, 4, 8):
        phi = np.zeros(N); phi[:w] = w**-.5
        T = stamped(phi, np.eye(N)[np.arange(N) // b], M)
        print(f"    {b:2d} {w:2d}   {spread(clock_states(T)):.3f}   {D_without_clock(T, halves(M)):.3f}       {D_without_clock(T, alt(M)):.3f}")

print("6. Ladder clock with N levels, energy-conserving stamp: how many slots can row+clock name?")
def ladder(N):
    D = 2 * N - 1; P = np.zeros((N, N))                      # P[e_final, e_initial]
    for m in range(-(N - 1), N):
        c = [(e + m, e) for e in range(N) if 0 <= e + m < N]
        for f, e in c: P[f, e] = 1 / D / len(c)
    pe = P.sum(0); V0 = np.zeros((N * N * N, N))             # clock x row(N^2 labels) <- clock, blank row
    for f in range(N):
        for e in range(N): V0[f * N * N + f * N + e, e] = np.sqrt(P[f, e] / pe[e])
    return V0, np.sqrt(pe)
for N in (1, 2, 3, 4):
    V0, phi = ladder(N); assert np.allclose(dag(V0) @ V0, np.eye(N)); out = []
    for M in (2 * N - 1, 2 * N + 3):
        U = lambda s: np.exp(2j * np.pi * s * np.arange(N) / M)
        st = [np.kron(U(i), np.ones(N * N)) * (V0 @ (U(-i) * phi)) for i in range(M)]
        G = np.array(st).conj() @ np.array(st).T; ok = (abs(np.diag(sq(G)))**2).mean()
        cl = [s.reshape(N, N * N) @ dag(s.reshape(N, N * N)) for s in st]
        out.append(f"M={M}: named right {ok:.4f} (ceiling {min(1,(2*N-1)/M):.4f}), slot trace in clock {spread(cl):.1e}")
    print(f"   N={N}  " + "   ".join(out))
N, M, best = 2, 5, 0
for t in range(3000):
    Q = np.linalg.qr(rng.normal(size=(8, 2)) + 1j * rng.normal(size=(8, 2)))[0]; phi = rvec(2)
    U = lambda s: np.exp(2j * np.pi * s * np.arange(2) / M)
    st = np.array([np.kron(U(i), np.ones(4)) * (Q @ (U(-i) * phi)) for i in range(M)]); best = max(best, (np.diag(sq(st.conj() @ st.T)).real**2).mean())
print(f"   N=2, M=5, 3000 random conserving stamps: best {best:.4f}, ceiling 0.6")

print("7. The influencer's clock I, relational sign z(i-f), M = 8, blurred I")
M = 8; z = halves(M); f2 = abs(rvec(M))**2; flat = np.ones(M) / np.sqrt(M)
sh = [np.roll(z, f) for f in range(M)]; r1 = sum(p * np.outer(flat * s, flat * s) for p, s in zip(f2, sh))
print(f"   influence on/off with I absent: D = {tn(np.outer(flat, flat) - r1) / 2:.4f}")
u = lambda s0: sum(np.outer(flat * np.roll(z, f + s0), flat * np.roll(z, f + s0)) for f in range(M)) / M
print(f"   pattern shifted by 2 slots or not: I absent and uniform D = {tn(u(0) - u(2)) / 2:.4f};  I present and sharp D = {np.sqrt(1 - (z @ np.roll(z, 2) / M)**2):.4f}")
g = np.array([[sum(f2[f] * sh[f][i] * sh[f][j] for f in range(M)) for j in range(M)] for i in range(M)])
print(f"   overlaps of I's states between slots 0 and 1..4: {np.round(g[0, 1:5], 3)} (sharp I: all +-1)")

print("8. Did the event happen at all?  overlap of clock with/without stamp, evenly blurred over w slots")
for w in (1, 2, 4, 8):
    p = np.full(w, 1 / w); print(f"   w={w}: {np.sqrt((p**2).sum()):.3f}", end="")
print()

print("9. A clock whose rate the stored event changes: phase Theta if stored for the whole run; n clock atoms")
def dicke(th, n): return np.array([np.sqrt(comb(n, j) / 2**n) * np.exp(1j * th * j) for j in range(n + 1)])
def gap(Theta, n, M, z):
    v = [dicke(Theta * (1 - i / M), n) for i in range(M)]
    return Fpm([np.outer(a, a.conj()) for a in v], z)
for Theta, lab in [(np.pi, "pi"), (0.1, "0.1")]:
    for n in (1, 3, 10):
        print(f"   Theta={lab:4s} n={n:2d}:  slow sign M=2 {gap(Theta,n,2,halves(2)):.4f}  M=12 {gap(Theta,n,12,halves(12)):.4f}  M=64 {gap(Theta,n,64,halves(64)):.4f}   alternating M=12 {gap(Theta,n,12,alt(12)):.4f}")
r = np.sin(np.pi / 4) / (np.pi / 4); print(f"   closed form, Theta=pi, n=1, many slots: {np.sqrt(1 - r*r*np.sin(np.pi/4)**2):.4f}")

print("10. The clock comes too: undo the stamp locally, M = N = 6, blurred clock")
M = 6; phi = rvec(M); T = stamped(phi, np.eye(M), M); W = np.zeros_like(T)
for k in range(M):
    for a in range(M): W[:, k, (a - k) % M] = T[:, k, a]
want = np.einsum('ij,k->ikj', np.eye(M) / np.sqrt(M), phi); print(f"   row now reads the slot and the clock is back in its first state: error {np.linalg.norm(W - want):.1e}")

# ------------------------------------------------------------------ the classical clock
def watched(N, T, n_ticks, gamma, offset=0.0, extra=1):
    """Wheel clock with N hands, T slots per tick, full simulation.  At every tick the surroundings
    take a copy of the hand; gamma = overlap of the copies of two different hands (0 = perfect copies).
    An event in slot i=(tick n, part s) makes the row copy the hand at time n+(s+offset)/T.
    Returns amplitudes [slot, row, outside]."""
    H = np.fft.fft(np.eye(N)) / np.sqrt(N); e = np.arange(N)
    step = lambda t: dag(H) @ np.diag(np.exp(-2j * np.pi * e * t / N)) @ H     # hand basis, step(1) = one tick on
    assert np.allclose(step(1) @ np.eye(N)[0], np.eye(N)[1])
    cp = sq((1 - gamma) * np.eye(N) + gamma * np.ones((N, N)))                 # cp[:,h] = state of a copy of hand h
    M = n_ticks * T; out = []
    for i in range(M):
        n, s = divmod(i, T); f = (s + offset) / T
        A = np.eye(N)[0].astype(complex)[:, None, None]                         # [hand, row, outside]
        A = np.concatenate([A] + [0 * A] * (N - 1), 1)
        for t in range(n_ticks + extra):
            A = np.einsum('hro,eh->hroe', A, cp).reshape(N, N, -1)              # surroundings look
            if t == n:
                A = np.einsum('gh,hro->gro', step(f), A)
                A = np.array([np.roll(A[h], h, axis=0) for h in range(N)])      # stamp: row = hand
                A = np.einsum('gh,hro->gro', step(1 - f), A)
            else: A = np.einsum('gh,hro->gro', step(1), A)
        out.append(A.transpose(1, 2, 0).reshape(N, -1))
    return np.array(out) / np.sqrt(M)
def Dsr(A, z):
    M = len(A); a = A.reshape(-1, A.shape[2]); b = (z[:, None, None] * A).reshape(-1, A.shape[2]); return tn(a @ dag(a) - b @ dag(b)) / 2

print("11. A CLASSICAL clock: hand copied into the surroundings at every tick; signal+row kept, all else outside")
print("    events exactly on ticks (T=1), perfect copies:", *[f"N={N}, ticks={k}: D={Dsr(watched(N, 1, k, 0.), halves(k)):.4f}" for N, k in [(2, 4), (3, 4), (4, 4)]], sep="  ")
print("    events between ticks, perfect copies, sign constant on each tick (two ticks) / balanced inside each tick")
for N in (2, 3, 4, 5):
    A = watched(N, 8, 2, 0., offset=.5);
    print(f"      N={N}:  slow {Dsr(A, halves(16)):.4f}  formula (2N^2+1)/(3N^2) = {(2*N*N+1)/(3*N*N):.4f}    alternating {Dsr(A, alt(16)):.4f}   two halves of a tick {Dsr(A, np.tile(halves(8), 2)):.4f}")
print("    imperfect copies, N=3, slow sign, overlap gamma of two copies:", *[f"{g}: {Dsr(watched(3, 6, 2, g, offset=.5), halves(12)):.4f} (formula {1-(1-g)*8/27:.4f})" for g in (1, .99, .9, .5, 0)], sep="  ")
print("    same, more looks after the event (extra ticks), gamma=0.9:", *[f"{x}: {Dsr(watched(2, 6, 2, .9, offset=.5, extra=x), halves(12)):.4f}" for x in (1, 3, 5, 7)], sep="  ")

print("12. A copy of the ROW leaks out.  Private hand (kept, uniform) against public hand (copied outside), M = 8")
M = 8; z = halves(M);
for w in (1, 2, 4, 8):
    p = np.zeros(M); p[:w] = 1 / w
    priv = [np.diag(np.roll(p, i)) for i in range(M)]
    pub = [np.diag([p[k] * ((i + k) % M == a) for a in range(M) for k in range(M)]) for i in range(M)]
    print(f"    offset spread over {w} slots: joint test left {Fpm(priv, z):.4f} if the hand is private, {Fpm(pub, z):.4f} if public")

print("13. Surroundings hold the event's TICK in K copies of overlap v (4 ticks of 4 slots)")
M, B = 16, 4
for v, K in [(.9, 1), (.9, 10), (.5, 10)]:
    c = sq((1 - v**K) * np.eye(B) + v**K * np.ones((B, B)))
    S = [np.outer(c[i // B], c[i // B]) for i in range(M)]
    print(f"    v={v}, K={K}: v^K={v**K:.4f}  sign constant on ticks {Fpm(S, halves(M)):.4f}   balanced inside ticks {Fpm(S, alt(M)):.4f}")
