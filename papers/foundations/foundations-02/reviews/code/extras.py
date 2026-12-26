"""Extra numbers for the referee report: magic squares against the Clifford game, the budget table, and what the GHZ check assumes."""
import math, numpy as np
from noise_check import kl, run
C = lambda w: w*math.log2(w/.75)+(1-w)*math.log2((1-w)/.25)
print("bits per ideal CHSH", C(.5+2**.5/4), " per ideal square", math.log2(9/8))
def cap(o, B):
    lo, hi = o, 1-1e-15
    for _ in range(200): m = (lo+hi)/2; lo, hi = (m, hi) if kl(m, o) < B else (lo, m)
    return lo
print("caps at 20 pairs", [round(cap(6.57e-3, B), 4) for B in (.5, 1, 2, 3, 5)], " evidence at 45, 55, 65%:", [round(kl(w, 6.57e-3), 2) for w in (.45, .55, .65)])
# GHZ in log depth. idle error on every qubit at every layer (as in ghz_check.py), or only on qubits already entangled
def ghz(n, p2, p1, pm, idle, everyone, shots=20000, seed=1):
    rng = np.random.default_rng(seed); fx = np.zeros((shots, n), bool); fz = np.zeros((shots, n), bool); have = 1
    def dep(q, p): k = rng.random((shots, len(q))) < p; r = rng.integers(1, 4, k.shape); fx[:, q] ^= k & (r & 1 > 0); fz[:, q] ^= k & (r & 2 > 0)
    live = np.zeros(n, bool); live[0] = True; ql = 0
    while have < n:
        a = np.arange(min(have, n-have)); b = a+have; fx[:, b] ^= fx[:, a]; fz[:, a] ^= fz[:, b]
        fz[:, b] &= live[b] | everyone    # Z on |0> does nothing
        k = rng.random((shots, len(a))) < p2; r = rng.integers(1, 16, k.shape)
        fx[:, a] ^= k & (r & 1 > 0); fz[:, a] ^= k & (r & 2 > 0); fx[:, b] ^= k & (r & 4 > 0); fz[:, b] ^= k & (r & 8 > 0); live[b] = True; have += len(a)
        q = np.arange(n) if everyone else np.flatnonzero(live); ql += len(q); dep(q, idle)
    dep(np.arange(n), 2*pm); return ((fx == fx[:, :1]).all(1) & (fz.sum(1) % 2 == 0)).mean(), ql
for lab, a in (("A, idle on every qubit", (1.25*7.9e-4, 0, 4.8e-4, 1.5*5.7e-4, True)), ("A, idle only once entangled", (1.25*7.9e-4, 0, 4.8e-4, 1.5*5.7e-4, False)), ("B", (2.5e-3, 0, 4.8e-4, 0, True))):
    print(lab, {n: tuple(round(float(x), 3) for x in ghz(n, *a)) for n in (48, 60, 94)}, "measured .79 .78 .64")
A = (1.25*7.9e-4, 1.5*2.5e-5, 4.8e-4)
for f in (.25, .5, .75): print(f"20 pairs, idle time per layer x{f}, linear plus coherent", run(20, 10, A+(1.5*5e-4*f, 1.5*.7e-4*f*f), 40, 1000)[:2])
# magic square under A and B, crude: win = chance that no fault flips the shared cell. 48 circuits of the authors' file give .9973 and .9955
for w in (.9973, .9955): print("ten magic squares:", round(10*kl(w, 8/9), 2), " twenty:", round(20*kl(w, 8/9), 2))
