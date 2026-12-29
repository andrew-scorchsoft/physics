"""F-BEAT, test 2. Does one ripple of total energy density travel at one speed?

Two Majorana species g, e on n sites, with different hoppings and a contact interaction:
  H = sum_j (1+d) i g_j g_j+1 + (1-d) i e_j e_j+1 + (interaction u).
On spins: h_j = (1+d) Y_j X_j+1 - (1-d) X_j Y_j+1 + u Z_j Z_j+1, fermions antiperiodic.
At d=0 this is a rotated XXZ chain with anisotropy u, Luttinger K = pi/(2(pi - arccos u)).
We act on the vacuum with H_q = sum_j exp(iqj) h_j, q = 2*(2pi/n), and read off the spectrum of the result
at low energy (below 1.75 times the lowest line; lattice-scale states are cut, as in Koo-Saleur work).
One cone: one line. Two cones: two lines.
D = rms relative spread of energy among the low lines.
Expected: the mismatch operator has dimension K + 1/K, so D ~ n^-(K+1/K-2); free matter (u=0): no decay.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh_tridiagonal

def build(n, d, u):
    par = (-1) ** (n // 2)                       # vacuum parity
    s = np.arange(2 ** n, dtype=np.int64)
    pc = np.zeros_like(s)
    for j in range(n): pc ^= (s >> j) & 1
    s = s[pc == (0 if par == 1 else 1)]
    pos = np.full(2 ** n, -1, dtype=np.int32); pos[s] = np.arange(len(s))
    z = [1 - 2 * ((s >> j) & 1) for j in range(n)]
    bonds = []
    for j in range(n):
        k = (j + 1) % n
        sign = par if j == n - 1 else 1          # keeps the fermions antiperiodic
        amp = sign * 1j * ((1 + d) * z[j] - (1 - d) * z[k])
        tgt = pos[s ^ ((1 << j) | (1 << k))]
        bonds.append((tgt, amp, u * z[j] * z[k]))
    return len(s), bonds

def matrix(N, bonds, w):
    r = np.concatenate([b[0] for b in bonds]); c = np.tile(np.arange(N, dtype=np.int32), len(bonds))
    v = np.concatenate([wi * b[1] for wi, b in zip(w, bonds)])
    diag = sum(wi * b[2] for wi, b in zip(w, bonds))
    return sp.csr_matrix((v, (r, c)), shape=(N, N)) + sp.diags(diag)

def lines(n, d, u, steps=160):
    N, bonds = build(n, d, u)
    H = matrix(N, bonds, np.ones(n))
    e0, g = eigsh(H, k=1, which="SA", tol=1e-11); e0, g = e0[0], g[:, 0]
    v = matrix(N, bonds, np.exp(2j * np.pi * 2 * np.arange(n) / n)) @ g
    v /= np.linalg.norm(v); al, be, old, b = [], [], 0, 0
    for _ in range(min(steps, N - 1)):
        w = H @ v - b * old; a = np.vdot(v, w).real; w -= a * v
        b = np.linalg.norm(w); al.append(a)
        if b < 1e-9: break
        be.append(b); old, v = v, w / b
    E, V = eigh_tridiagonal(al, be[:len(al) - 1]); W = V[0] ** 2; E = E - e0
    ok = W > 1e-10; E, W = E[ok], W[ok]
    low = E < 1.75 * E[0]
    E, W = E[low], W[low]; tot = W.sum(); m = (W * E).sum() / tot
    return np.sqrt((W * (E - m) ** 2).sum() / tot) / m, tot, E[:4] * n / (4 * np.pi), (W / tot)[:4]

if __name__ == "__main__":
    import sys
    sizes = [8, 10, 12, 14, 16, 18]
    for u in (0.0, -0.5, -0.8, -0.9):
        K = np.pi / (2 * (np.pi - np.arccos(u))); x = K + 1 / K - 2
        for d in (0.05, 0.0):
            D = []
            for n in sizes:
                r = lines(n, d, u); D.append(r[0])
                if n in (sizes[0], sizes[-1]) :
                    print(f"  u={u:+.1f} d={d} n={n}: low weight {r[1]:.3f}; lines v={np.round(r[2],4)} share={np.round(r[3],4)}", flush=True)
            loc = [-np.log(D[i+1]/D[i])/np.log(sizes[i+1]/sizes[i]) if D[i] > 1e-6 else float('nan') for i in range(len(D)-1)]
            print(f"u={u:+.1f} d={d}: D(n)={np.array2string(np.array(D),precision=5)}\n   decay power {np.round(loc,3)}  expected K+1/K-2 = {x:.3f}", flush=True)
