"""Route A: F_Q(inside) <= 4 Var(H - Phi) for any Phi acting only outside. Takes about 10 s."""
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(0)


def herm(n):
    m = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); return (m + m.conj().T) / 2


def qfi(r, dr):
    w, v = np.linalg.eigh(r); d = v.conj().T @ dr @ v; s = w[:, None] + w[None, :]
    return 2 * np.sum(np.where(s > 1e-12, abs(d)**2 / np.where(s > 1e-12, s, 1), 0))


def pair(HA, rest, Phi, psi, na, nb):
    """rest = everything else in H, on both parts. Returns (F_Q of the inside about time, 4 Var(H-Phi))."""
    H = np.kron(HA, np.eye(nb)) + rest; K = H - np.kron(np.eye(na), Phi)
    mean = lambda X: (psi.conj() @ X @ psi).real
    M = psi.reshape(na, nb); HM = (H @ psi).reshape(na, nb)
    return qfi(M @ M.conj().T, -1j * (HM @ M.conj().T - M @ HM.conj().T)), 4 * (mean(K @ K) - mean(K)**2)


worst = 0
for _ in range(4000):
    na, nb = rng.integers(2, 5), rng.integers(2, 6)
    psi = rng.normal(size=na * nb) + 1j * rng.normal(size=na * nb); psi /= np.linalg.norm(psi)
    f, v = pair(herm(na), herm(na * nb) * rng.uniform(0, 1), herm(nb), psi, na, nb); worst = max(worst, f / v)
print('4,000 random systems, largest ratio F_Q / 4Var:', worst)


def minus_ratio(x, na=3, nb=4):
    i = 0; hs = []
    for n in (na, nb):
        m = (x[i:i + n * n] + 1j * x[i + n * n:i + 2 * n * n]).reshape(n, n); i += 2 * n * n; hs.append(m + m.conj().T)
    p = x[i:i + na * nb] + 1j * x[i + na * nb:]; p = p / np.linalg.norm(p)
    f, v = pair(hs[0], np.zeros((na * nb,) * 2), hs[1], p, na, nb); return -f / max(v, 1e-9)


print('optimised ratio:', -min(minimize(minus_ratio, rng.normal(size=74), method='BFGS', options=dict(maxiter=80)).fun for _ in range(3)))
E = np.linspace(-12, 12, 241); P = np.linspace(-14, 14, 281)
for s in (1, 2, 3):
    for d in (0.3, 1.):
        psi = np.exp(-E[:, None]**2 / 4 / s**2 - (E[:, None] - P[None, :])**2 / 4 / d**2); psi /= np.linalg.norm(psi)
        r = psi @ psi.T; K = E[:, None] - P[None, :]; v = (psi**2 * K**2).sum() - (psi**2 * K).sum()**2
        print(f'spread {s} error {d}: F_Q {qfi(r, -1j*(E[:, None]-E[None, :])*r):.4f}, formula {4*s*s*d*d/(s*s+d*d):.4f}, 4Var {4*v:.4f}')
