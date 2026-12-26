"""T11-106: what do faulty circuits do to one run? Circuit-level Pauli noise, simulated with Stim (pip install stim).
Model: every two-qubit gate has depolarising error p2, every one-qubit layer p1, every readout flips with pm, all-to-all links.
Each party measures its stabiliser basis with one-qubit gates and CZs only. IDLE is the depolarising chance per qubit per layer of gates, with a greedy schedule. Usage: [IDLE=x] hardware.py p2 p1 pm shots label"""
import sys, os, math, numpy as np, stim
from multiprocessing import Pool
from spectral import omega, kl
from field_square import F, kst
IDLE = float(os.environ.get('IDLE', 0))
def rand_iso(rng, n, r, start=()):
    """random independent commuting Pauli products (x|z bits) extending start"""
    J = lambda a, b: (a[:n]@b[n:]+a[n:]@b[:n]) & 1
    S = [np.array(s) for s in start]; red = []
    def reduce(v):
        for p, w in red:
            if v[p]: v = v ^ w
        return v
    def add(v):
        w = reduce(v.copy())
        if not w.any(): return False
        red.append((int(np.argmax(w)), w)); return True
    for s in S: add(s)
    while len(S) < r:
        # random vector in the commutant of S: solve by Gram-Schmidt with random partners
        A = np.array([np.r_[s[n:], s[:n]] for s in S], dtype=np.uint8) if S else np.zeros((0, 2*n), np.uint8)
        v = nullvec(A, 2*n, rng)
        if add(v): S.append(v)
    return S
def nullvec(A, N, rng):
    A = A.copy(); piv = []; r = 0
    for c in range(N):
        if r == len(A): break
        k = np.flatnonzero(A[r:, c])
        if len(k) == 0: continue
        k = k[0]+r; A[[r, k]] = A[[k, r]]
        for i in np.flatnonzero(A[:, c]):
            if i != r: A[i] ^= A[r]
        piv.append(c); r += 1
    v = rng.integers(0, 2, N).astype(np.uint8); v[piv] = 0
    for i, c in enumerate(piv): v[c] = (A[i] @ v) & 1
    return v
def pauli(v, n): return stim.PauliString(["IXZY"[v[i]+2*v[n+i]] for i in range(n)]) if False else stim.PauliString("".join("IXZY"[int(v[i])+2*int(v[n+i])] for i in range(n)))
def measure_circuit(gens, n):
    prep = stim.Tableau.from_stabilizers([pauli(g, n) for g in gens]).to_circuit("graph_state")
    c = stim.Circuit()
    for op in prep:
        if op.name == "RX": c.append("H", op.targets_copy())        # R then H, so the inverse ends with H and a Z readout
        elif op.name not in ("TICK", "R"): c.append(op)
    return c.inverse()
def add_noisy(full, c, off, n, p2, p1):
    cz = 0
    for op in c:
        t = [q.value+off for q in op.targets_copy()]
        if op.name in ("CZ", "CX", "CY"):
            pairs = [t[i:i+2] for i in range(0, len(t), 2)]; cz += len(pairs)          # these all commute, so any order will do
            deg = np.bincount(np.array(t)-off, minlength=n); pairs.sort(key=lambda e: -deg[e[0]-off]-deg[e[1]-off])
            while pairs:
                used, layer, rest = set(), [], []
                for e in pairs: (rest if used & set(e) else layer).append(e); used |= set(e) if e in layer[-1:] else set()
                full.append(op.name, sum(layer, [])); full.append("DEPOLARIZE2", sum(layer, []), p2); pairs = rest; DEPTH[0] += 1
                if IDLE: full.append("DEPOLARIZE1", range(off, off+n), IDLE)
        else: full.append(op.name, t); full.append("DEPOLARIZE1", t, p1)
    return cz
def win_rate(x, y, M, n, p2, p1, pm, shots):
    cx, cy = measure_circuit(x, n), measure_circuit(y, n); full = stim.Circuit()
    full.append("H", range(n)); full.append("CX", [q for i in range(n) for q in (i, i+n)]); full.append("DEPOLARIZE2", [q for i in range(n) for q in (i, i+n)], p2)
    g = add_noisy(full, cx, 0, n, p2, p1)+add_noisy(full, cy, n, n, p2, p1)
    full.append("X_ERROR", range(2*n), pm); full.append("M", range(2*n))
    ta, tb = cx.to_tableau(), cy.to_tableau()
    for e in M:
        P = pauli(e, n); a = ta(P) if len(ta) == n else None; b = tb(P)
        za, zb = a.pauli_indices("Z"), b.pauli_indices("Z"); assert not a.pauli_indices("XY") and not b.pauli_indices("XY")
        full.append("DETECTOR", [stim.target_rec(i-2*n) for i in za]+[stim.target_rec(i-n) for i in zb])
    det = full.compile_detector_sampler().sample(shots); return 1-det.any(1).mean(), g
def pad(c, n):
    c = c.copy(); c.append("I", range(n)); return c
def job_cliff(a):
    n, m, p2, p1, pm, shots, seed = a; rng = np.random.default_rng(seed); M = rand_iso(rng, n, m); x = rand_iso(rng, n, n, M); y = rand_iso(rng, n, n, M)
    return win_rate(x, y, M, n, p2, p1, pm, shots)
def job_field(a):
    k, p2, p1, pm, shots, seed = a; rng = np.random.default_rng(seed); f = FS[k]; q, N = f.q, 2*k; dual = DB[k]
    u, w = f.pts[rng.integers(q+1)], f.pts[rng.integers(q+1)]; mul = lambda a, b: int(f.M[a, b])
    def T(u, w):          # X part: bits of a in the basis 2^i. Z part: bits of Tr(b e_i)
        a = (mul(u[0], w[0]), mul(u[0], w[1])); b = (mul(u[1], w[1]), mul(u[1], w[0]))
        return np.array([a[j] >> i & 1 for j in (0, 1) for i in range(k)]+[f.tr[mul(b[j], 1 << i)] for j in (0, 1) for i in range(k)], dtype=np.uint8)
    B = [(1 << i, 0) for i in range(k)]+[(0, 1 << i) for i in range(k)]
    x = [T(u, z) for z in B]; y = [T(z, w) for z in B]; M = [T((mul(1 << i, u[0]), mul(1 << i, u[1])), w) for i in range(k)]
    return win_rate(x, y, M, N, p2, p1, pm, shots)
DEPTH = [0]
FS = {k: F(k) for k in range(1, 8)}; DB = {k: None for k in range(1, 8)}
if __name__ == "__main__":
    p2, p1, pm = map(float, sys.argv[1:4]); shots = int(sys.argv[4]); label = " ".join(sys.argv[5:])
    print(f"# {label}: two-qubit error {p2}, one-qubit {p1}, readout {pm}")
    # sanity: with no noise quantum players always win
    if p2 == 0: shots = 50
    R = 24
    with Pool(2) as P:
        print("Clifford game (correlated settings): n, best m, two-qubit gates, win chance, classical limit, bits per run | CHSH, magic square bits on the same pairs")
        ch = .5+math.sqrt(2)/4*(1-16/15*p2)*(1-4/3*p1)**4*(1-2*pm)**2; ms_w = None
        ms = np.mean([r[0] for r in P.map(job_field, [(1, p2, p1, pm, shots, 900+s) for s in range(48)])])
        for n in (6, 8, 10, 12, 16, 20, 24, 30, 40, 60) if p2 == 0 or not IDLE else (6, 10, 16, 20, 24, 30, 40):
            best = (-1,)
            for m in sorted({max(1, n//2-2), n//2-1, n//2}) if n < 20 else (n//2,) if p2 == 0 else (max(2, n//3), n//2):
                r = P.map(job_cliff, [(n, m, p2, p1, pm, shots, 100*n+m+1000*s) for s in range(R)]); w = float(np.mean([a[0] for a in r])); g = np.mean([a[1] for a in r])+n
                best = max(best, (kl(w, omega(n, m)), m, g, w, omega(n, m)))
            print(f"{n:3d} {best[1]:3d} {best[2]:6.0f} {best[3]:.4f} {best[4]:.2e} {best[0]:6.2f} | {n*kl(ch, .75):.2f} {n/2*kl(ms, 8/9):.2f}", flush=True)
        print("Field square (independent settings): n, gates, win chance, classical limit, bits per run | CHSH, magic square bits on the same pairs")
        for k in range(1, 8):
            r = P.map(job_field, [(k, p2, p1, pm, shots, 77+s) for s in range(48)]); w = float(np.mean([a[0] for a in r])); lim = kst(2**k+1)/(2**k+1)**2
            print(f"{2*k:3d} {np.mean([a[1] for a in r])+2*k:5.0f} {w:.4f} {lim:.4f} {kl(w, lim):6.3f} | {2*k*kl(ch, .75):.2f} {k*kl(ms, 8/9):.2f}", flush=True)
