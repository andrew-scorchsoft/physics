"""T11-106 on IonQ Forte Enterprise: random runs of the Clifford game C(n,m), as short circuits, with that machine's published figures.
Each player measures a random stabiliser basis: one-qubit gates, then CZs along a graph, then H and readout. Many graphs do the same job,
so each player searches for one with few CZs, using only their own basis. Alice has qubits 0..n-1, Bob n..2n-1.
Usage: ionq_circuits.py            simulate sizes with the figures IonQ published for 25 December 2026"""
import secrets, math, sys, numpy as np, stim
from multiprocessing import Pool
from hardware import rand_iso
from spectral import omega, kl
def graph(G, n, role):
    """role[q] in 0,1,2: which of Z, X, Y acts as 'Z' on qubit q. Returns the graph (with diagonal), or None if this choice doesn't work."""
    X, Z = G[:, :n], G[:, n:]
    #          'Z' is Z: (x', z') = (x, z)   'Z' is X, 'X' is Z: (z, x)   'Z' is Y, 'X' is Z: x' = x+z, z' = x
    A = np.where(role == 0, X, np.where(role == 1, Z, X ^ Z)); B = np.where(role == 0, Z, X)
    T = np.concatenate([A, B], 1).astype(np.uint8)
    for c in range(n):
        p = np.flatnonzero(T[c:, c])
        if len(p) == 0: return None
        p = p[0]+c; T[[c, p]] = T[[p, c]]; k = np.flatnonzero(T[:, c]); k = k[k != c]; T[k] ^= T[c]
    return T[:, n:]
def short(G, n, rng, tries):
    best = (999,); done = 0
    while done < tries:
        role = rng.integers(0, 3, n); A = graph(G, n, role)
        if A is None: continue
        done += 1
        e = (A.sum()-np.trace(A.astype(int)))//2; better = True
        while better:
            better = False
            for q in rng.permutation(n):
                for r in range(3):
                    if r == role[q]: continue
                    new = role.copy(); new[q] = r; A2 = graph(G, n, new)
                    if A2 is None: continue
                    e2 = (A2.sum()-np.trace(A2.astype(int)))//2
                    if e2 < e: role, A, e, better = new, A2, e2, True
        if e < best[0]: best = (int(e), role.copy(), A.copy())
    return best
def side(best, n, off):
    e, role, A = best; ops = []
    for q in range(n):                                   # bring the acting 'Z' to Z and the graph's 'X' (or 'Y' if the diagonal is 1) to X
        r, d = role[q], A[q, q]
        # one-qubit gate as the images wanted: acting Z -> Z, vertex Pauli -> X
        Zr = {0: "Z", 1: "X", 2: "Y"}[r]; Xr = "X" if r == 0 else "Z"
        if d: Xr = ({"X", "Y", "Z"}-{Zr, Xr}).pop()
        g = {("Z", "X"): [], ("Z", "Y"): ["s"], ("X", "Z"): ["h"], ("X", "Y"): ["s", "h", "s"], ("Y", "Z"): ["h", "s", "h", "s"], ("Y", "X"): ["v"]}
        ops += [(k, q+off) for k in FIX[(Zr, Xr)]]
    ops += [("cz", i+off, j+off) for i in range(n) for j in range(i) if A[i, j]]
    return ops+[("h", q+off) for q in range(n)]
STIM = {"h": "H", "s": "S", "cz": "CZ", "cnot": "CX"}
def _fix():
    """shortest H,S word that sends (acting Z, vertex Pauli) to (Z, X), up to sign"""
    import itertools; out = {}
    for L in range(7):
        for w in itertools.product("hs", repeat=L):
            c = stim.Circuit("I 0"); [c.append(STIM[g], 0) for g in w]; t = c.to_tableau(); im = {p: str(t(stim.PauliString(p)))[1] for p in "XYZ"}
            inv = {v: k for k, v in im.items()}; out.setdefault((inv["Z"], inv["X"]), list(w))
    return out
FIX = _fix()
def game(n, m, rng, tries=6):
    M = rand_iso(rng, n, m); sets = [np.array(rand_iso(rng, n, n, M), dtype=np.uint8) for _ in range(2)]
    s = [side(short(G, n, rng, tries), n, i*n) for i, G in enumerate(sets)]
    ops = [("h", i) for i in range(n)]+[("cnot", i, i+n) for i in range(n)]+s[0]+s[1]; checks = []
    for i in range(2):
        c = stim.Circuit(); c.append("I", range(n)); [c.append(STIM[o[0]], [q-i*n for q in o[1:]]) for o in s[i]]; t = c.to_tableau()
        for j, e in enumerate(M):
            P = t(stim.PauliString("".join("IXZY"[int(e[q])+2*int(e[n+q])] for q in range(n)))); assert not P.pauli_indices("XY")
            k = [int(q)+i*n for q in P.pauli_indices("Z")]
            if i == 0: checks.append([k, None, 0, 0]); sg = 0
            else: checks[j][1] = k
            checks[j][3] ^= int(P.sign.real < 0)
    # Bell pairs give Y.Y = -1, so the rule includes the number of Y's in each product. Both players' own signs are known in advance.
    for j, e in enumerate(M): checks[j][2] = checks[j][3] ^ int((e[:n] & e[n:]).sum() % 2)
    return ops, [k[:3] for k in checks]
def circuit(ops, n, p2=0, p1=0, pm=0, pz=0):
    """one gate at a time, as on Forte. pz: chance of a phase flip on every waiting qubit during one two-qubit gate"""
    c = stim.Circuit()
    for o in ops:
        c.append(STIM[o[0]], o[1:])
        if len(o) == 3: c.append("DEPOLARIZE2", o[1:], p2); c.append("Z_ERROR", [q for q in range(2*n) if q not in o[1:]], pz)
        else: c.append("DEPOLARIZE1", o[1:], p1)
    c.append("X_ERROR", range(2*n), pm); c.append("M", range(2*n)); return c
def wins(R, checks): return np.all([R[:, k[0]+k[1]].sum(1) % 2 == k[2] for k in checks], 0)
def job(a):
    n, m, noise, shots = a; rng = np.random.default_rng(secrets.randbits(128)); ops, ch = game(n, m, rng)
    assert wins(circuit(ops, n).compile_sampler().sample(50), ch).all()
    return wins(circuit(ops, n, *noise).compile_sampler().sample(shots), ch).mean(), sum(len(o) == 3 for o in ops), sum(len(o) == 2 for o in ops)
if __name__ == "__main__":
    f2, f1, sp, t2, tg = .991, .9998, .9961, .95, .00065     # qpu.forte-enterprise-1, medians
    base = (1.25*(1-f2), 1.5*(1-f1), 1-sp); pz = .5*(1-math.exp(-tg/t2)); c2 = .5*(1-math.exp(-(tg/t2)))
    with Pool(2) as P:
        for name, z in (("no waiting errors", 0), ("waiting errors from T2 = 0.95 s, nothing done to cancel them", pz)):
            print(name+": pairs, m, gates (two-qubit, one-qubit), win chance, classical limit, bits per run")
            for n, m in ((4, 2), (6, 3), (8, 3), (8, 4), (10, 4), (10, 5), (12, 5), (12, 6), (14, 6)):
                r = np.array(P.map(job, [(n, m, base+(z,), 400)]*30)); w, g2, g1 = r.mean(0); o = omega(n, m)
                print(f"{n:3d} {m:2d}  {g2:4.0f} {g1:4.0f}  {w:.3f}  {o:.3f}  {kl(w, o) if w > o else 0:.2f}", flush=True)
