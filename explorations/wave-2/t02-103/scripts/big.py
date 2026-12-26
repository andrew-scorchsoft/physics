"""Large eliminations modulo a 22-bit prime with block matrix products in double precision (exact: every sum stays
below 2^53). Set the prime before importing ff users: `import big` first, then n4, n3, ..."""
import numpy as np
import ff
PB = 4194301                                   # largest prime below 2^22
def use_small_prime():
    """switch the exact-arithmetic helpers to PB (must be called before other modules copy ff.P)"""
    ff.P = PB
def echelon(M, nb=256):
    """forward elimination in place on a float64 matrix with entries in [0,PB); returns pivot columns.
    Afterwards rows [0,len(piv)) are in echelon form."""
    p = float(PB); m, n = M.shape; r = 0; piv = []; c = 0
    while c < n and r < m:
        c1 = min(n, c+nb); W = M[r:, c:c1].copy(); mm = m-r; perm = np.arange(mm); L = np.zeros((mm, c1-c)); k = 0; pc = []
        # factor the panel W = (row-permuted) L U, right-looking, one column at a time
        for j in range(c1-c):
            nz = np.flatnonzero(W[k:, j])
            if len(nz) == 0: continue
            q = k+nz[0]
            if q != k: W[[k, q]] = W[[q, k]]; L[[k, q]] = L[[q, k]]; perm[[k, q]] = perm[[q, k]]
            iv = float(pow(int(W[k, j]), PB-2, PB)); W[k] = np.mod(W[k]*iv, p); L[k, k] = 1; f = W[k+1:, j].copy()
            W[k+1:, j:] = np.mod(W[k+1:, j:]-np.outer(f, W[k, j:]), p); L[k+1:, k] = f; L[k, k+0] = iv  # store scale on the diagonal
            pc.append(c+j); k += 1
            if k == mm: break
        M[r:] = M[r:][perm]; M[r:, c:c1] = W
        if k and c1 < n:
            T = M[r:r+k, c1:]                                  # solve for the pivot rows, then update the rest
            for i in range(k):
                if i: T[i] = np.mod(T[i]-np.mod(L[i, :i] @ T[:i], p), p)
                T[i] = np.mod(T[i]*L[i, i], p)
            for s in range(r+k, m, 2048):
                e = min(m, s+2048); M[s:e, c1:] = np.mod(M[s:e, c1:]-np.mod(L[s-r:e-r, :k] @ T, p), p)
        r += k; piv += pc; c = c1
    return piv
if __name__ == "__main__":
    rng = np.random.default_rng(0); A = rng.integers(0, PB, (300, 40)).astype(float); B = rng.integers(0, PB, (40, 700)).astype(float)
    M = np.mod(np.mod(A[:, :20] @ B[:20], PB)+np.mod(A[:, 20:] @ B[20:], PB), PB); M[:, 5] = 0
    print("rank 40 expected:", len(echelon(M, 64)))
    use_small_prime(); import ff as f2; M = rng.integers(0, PB, (500, 600)); M[250:] = 3*M[:250] % PB
    print("rank 250 expected:", len(echelon(M.astype(float).copy(), 64)), f2.rank(M.astype(object)))
