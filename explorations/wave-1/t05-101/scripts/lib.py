"""Shared pieces: build the generator of a memoryless quantum process and read off its modes."""
import numpy as np


def generator(H, jumps):
    """Matrix of rho -> -i[H,rho] + sum(L rho L* - {L*L,rho}/2), acting on rho flattened row by row."""
    d = len(H); I = np.eye(d)
    S = -1j * (np.kron(H, I) - np.kron(I, H.T))
    for L in jumps:
        P = L.conj().T @ L
        S = S + np.kron(L, L.conj()) - 0.5 * (np.kron(P, I) + np.kron(I, P.T))
    return S


def modes(H, jumps):
    """(scrambling rates, frequencies) of all d^2 modes."""
    w = np.linalg.eigvals(generator(H, jumps))
    return -w.real, w.imag


def bohr(H):
    E = np.linalg.eigvalsh(H)
    return np.subtract.outer(E, E).ravel()


def traceless(L):
    return L - np.trace(L) / len(L) * np.eye(len(L))


def random_jumps(rng, d, n, hermitian):
    out = []
    for _ in range(n):
        L = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        if rng.random() < 0.5:                       # rank one, where the bound is tightest
            v = rng.normal(size=d) + 1j * rng.normal(size=d)
            u = v if hermitian else rng.normal(size=d) + 1j * rng.normal(size=d)
            L = np.outer(u, v.conj())
        if hermitian: L = (L + L.conj().T) / 2
        out.append(traceless(L) * rng.exponential())
    return out


def sacrifice(E, e):
    """Theorem C. For distinct levels E (shifted to mean zero) find the state phi to watch so that
    H, cut into blocks phi / not-phi, has levels exactly (1-e)E. Returns levels, lost level, phi."""
    E = np.sort(E - np.mean(E)); d = len(E); mu = (1 - e) * E
    for m in range(d):
        k = np.delete(mu, m)
        if all(E[i] < k[i] < E[i + 1] for i in range(d - 1)):
            w = [np.prod(k - E[i]) / np.prod(np.delete(E, i) - E[i]) for i in range(d)]
            return E, m, np.sqrt(np.array(w))
    raise ValueError("e is too large for this set of levels")
