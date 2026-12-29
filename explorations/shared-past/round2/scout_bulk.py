"""Toy check for SCOUT-BULK.md. About a minute, one process.

A random code C(1 bit x) + E -> A B.  rho_x is a random rank-s state on A B
(dim d each).  Compare the joint test, the one-region tests, and a one-way
message protocol: B measures a random basis on (B + half of an r-dimensional
maximally entangled pair), A makes the best test on (A + other half).
Also: largest Schmidt-rank-r overlap found by see-saw, which enters the bound
for every separable or message protocol helped by a rank-r shared state.
D_AB = 1 by construction (orthogonal supports).
Control: a stabiliser code, where a logical Pauli is a product of two Paulis, so
reading it by messages is exact by algebra; only the hiding is computed.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
rng = np.random.default_rng(20261229)

def tn(H): return np.abs(np.linalg.eigvalsh(H)).sum()
def haar(n, k):
    g = rng.normal(size=(n, k)) + 1j * rng.normal(size=(n, k))
    q, r = np.linalg.qr(g); return q * (np.diag(r) / abs(np.diag(r)))

def pair(d, s):
    q = haar(d * d, 2 * s)
    return [q[:, :s].reshape(d, d, s), q[:, s:].reshape(d, d, s)]

def one_way(V, d, s, r, shots):
    """gap of the message protocol; V[x][a,b,e] orthonormal in e, weight 1/s."""
    out = 0.
    for _ in range(shots):
        b = haar(d * r, 1)[:, 0].reshape(d, r).conj()      # one random outcome
        K = [np.einsum('abe,bk->ake', v, b).reshape(d * r, s) / np.sqrt(s * r) for v in V]
        out += tn(K[0] @ K[0].conj().T - K[1] @ K[1].conj().T) / 2
    return out / shots * d * r                             # d*r outcomes

def seesaw(V, d, s, r, tries=3, it=25):
    """max of d^2 <v|rho0-rho1|v> over unit v of Schmidt rank r."""
    best = 0
    for _ in range(tries):
        B = haar(d, r)                                     # basis on B
        for t in range(it):
            K = [np.einsum('abe,bk->ake', v, B.conj()).reshape(d * r, s) for v in V]
            w, U = np.linalg.eigh(K[0] @ K[0].conj().T - K[1] @ K[1].conj().T)
            A = np.linalg.qr(U[:, -1].reshape(d, r))[0]
            K = [np.einsum('abe,ak->bke', v, A.conj()).reshape(d * r, s) for v in V]
            w, U = np.linalg.eigh(K[0] @ K[0].conj().T - K[1] @ K[1].conj().T)
            B = np.linalg.qr(U[:, -1].reshape(d, r))[0]
        best = max(best, w[-1] * d * d / s)
    return best

print("(D_AB=1 is by construction)\n  d    s  r  s/(d r)  D_A    D_AB  message gap  gap*sqrt(s/dr)  max rank-r value")
for d, s, rs in [(8, 2, (1,)), (8, 8, (1,)), (8, 32, (1, 2, 4, 8)), (16, 4, (1,)), (16, 16, (1,)),
                 (16, 64, (1, 4)), (16, 128, (1, 2, 4, 8)), (24, 288, (1, 4, 12))]:
    V = pair(d, s)
    R = [np.einsum('abe,cbe->ac', v, v.conj()) / s for v in V]
    DA = tn(R[0] - R[1]) / 2
    for r in rs:
        g = one_way(V, d, s, r, 12)
        m = seesaw(V, d, s, r) if d <= 16 and r <= 4 else np.nan
        print(f"{d:3d} {s:4d} {r:2d} {s/d/r:7.2f}  {DA:.3f}  1.000  {g:8.3f} {g*np.sqrt(s/d/r):12.3f} {m:14.2f}")

# Stabiliser control: random stabiliser code states on n+n qubits, tested by the product Pauli.
def sympl(u, v, n): return (u[:n] @ v[n:] + u[n:] @ v[:n]) % 2
def stab(nq, k):
    """k independent commuting Paulis, then the last one is the record of x."""
    G = []
    while len(G) < k:
        v = rng.integers(0, 2, 2 * nq)
        for i, g in enumerate(G):
            if sympl(g, v, nq):               # fix by adding a partner that anticommutes with g only
                while True:
                    w = rng.integers(0, 2, 2 * nq)
                    if all(sympl(h, w, nq) == (h is g) for h in G): break
                v = (v + w) % 2
        M = np.array(G + [v]);
        # GF(2) rank
        A = M.copy(); r = 0
        for c in range(A.shape[1]):
            p = [i for i in range(r, len(A)) if A[i, c]]
            if not p: continue
            A[[r, p[0]]] = A[[p[0], r]]
            for i in range(len(A)):
                if i != r and A[i, c]: A[i] ^= A[r]
            r += 1
            if r == len(A): break
        if r == len(M): G.append(v)
    return G
hid = 0; N = 40
for _ in range(N):
    nq, k = 8, 2                              # 4+4 qubits, rank 2^6 of 2^8: s/d = 4
    G = stab(nq, k); L = G[-1]
    A = [0, 1, 2, 3, 8, 9, 10, 11]; B = [4, 5, 6, 7, 12, 13, 14, 15]
    both = all(any((c0 * G[0] + L)[S] % 2) for S in (A, B) for c0 in (0, 1))
    hid += both
print(f"stabiliser: {hid}/{N} codes hide x from A and from B; every one is read with gap 1 by two local Paulis and one message")
