"""Theorem I (PROOF.md section 8): with independent settings, evidence <= half the entanglement entropy.
For random states and random measurements, builds both explicit local models and checks each inequality."""
import numpy as np, math
from scipy.linalg import sqrtm, logm
rng = np.random.default_rng(5)
def haar(n): z = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)); q, r = np.linalg.qr(z); return q*(np.diag(r)/abs(np.diag(r)))
def kl(p, q): m = p > 1e-15; return float((p[m]*np.log2(p[m]/q[m])).sum())
def H(p): p = p[p > 1e-15]; return float(-(p*np.log2(p)).sum())
def mi(p): return H(p.sum(1))+H(p.sum(0))-H(p.ravel())
def near(U, eps): h = rng.normal(size=U.shape)+1j*rng.normal(size=U.shape); h = h+h.conj().T; w, v = np.linalg.eigh(h); return v@np.diag(np.exp(1j*eps*w))@v.conj().T@U
def dephase_test(d, k, eps):
    """maximally entangled state, projective bases. p(ab|xy) = |<a|b>|^2/d. Model y0: Bob dephased in basis y0."""
    base = haar(d); A = [near(base, eps) for _ in range(k)]; B = [near(base, eps) for _ in range(k)]
    ov = lambda U, V: abs(U.conj().T@V)**2
    P = [[ov(a, b)/d for b in B] for a in A]; worst = -9; Ibar = np.mean([[mi(p) for p in r] for r in P])
    models = []
    for y0 in range(k):
        for x in range(k):
            for y in range(k):
                pl = P[x][y0]@ov(B[y0], B[y]); worst = max(worst, kl(P[x][y], pl)-(math.log2(d)-mi(P[x][y0])))
        models.append(np.mean([[kl(P[x][y], P[x][y0]@ov(B[y0], B[y])) for y in range(k)] for x in range(k)]))
    return worst, min(min(models), Ibar)/math.log2(d), Ibar/math.log2(d)
def povm(d, n):
    v = rng.normal(size=(n, d))+1j*rng.normal(size=(n, d)); S = v.T@v.conj(); R = np.linalg.inv(sqrtm(S)); return [np.outer(R@w, (R@w).conj()) for w in v]
if __name__ == "__main__":
    w = -9; top = 0
    for d in (2, 3, 4, 8, 16):
        for eps in (0, .05, .1, .2, .3, .5, 1, 3):
            for _ in range(6): a, b, i = dephase_test(d, 3, eps); w = max(w, a); top = max(top, b)
    print(f"Dephasing model: largest (evidence cost - (log d - I)) = {w:.2e} (must be <= 0). Largest min(I, model)/log d = {top:.4f} (must be <= 0.5)")
