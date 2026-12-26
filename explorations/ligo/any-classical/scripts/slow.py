"""A classical-message gravity with Newton's pull that hardly heats a solid, because the messages are slow.

Units hbar = mass = 1. N atoms in a row, each held by a spring (frequency 1) and joined to its neighbours.
Each region has its own pointer (X, Y), a quantum mode with damping Om, coupled as g x X. The pointer's outgoing
signal is measured there. The result is smoothed over 1/Om, broadcast, and each region pushes its own atom by
-sum_j k_ij z_j. Everything is local operations plus classical messages, so it can't entangle.
Below frequency Om the mean pull is Newton's. Above it both the pull and the noise fade.

Two methods: (1) step the full covariance matrix in time; (2) add up the noise spectrum at each mode's frequency.
"""
import numpy as np
from scipy.linalg import expm


def chain(n, w0=1.0, js=0.15, kg=1e-3):
    """Spring matrix and gravity gradients falling as 1/r^3."""
    S = np.eye(n) * w0 ** 2 + js * (2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1))
    i = np.arange(n); r = np.abs(i[:, None] - i[None]).astype(float); np.fill_diagonal(r, 1)
    k = -2 * kg / r ** 3; np.fill_diagonal(k, 0)
    return S, k


def system(S, k, g, Om):
    """Drift A and diffusion N for v = (x, p, X, Y, z); vacuum variance is 1/2."""
    n = len(S); I = np.eye(n); O = np.zeros((n, n))
    gain = np.sqrt(Om / 2) / g            # y = -gain * (outgoing Y), so <y> = x at low frequency
    # outgoing Y = sqrt(2 Om) Y - Yin ; dz/dt = Om (y - z)
    A = np.block([[O, I, O, O, O],
                  [-S, O, -g * I, O, -k],
                  [O, O, -Om * I, O, O],
                  [-g * I, O, O, -Om * I, O],
                  [O, O, O, -Om * gain * np.sqrt(2 * Om) * I, -Om * I]])
    # noises: Xin, Yin (variance 1/2 each). Yin enters Y and, with the opposite sign, the record
    B = np.zeros((5 * n, 2 * n))
    B[2*n:3*n, :n] = np.sqrt(2 * Om) * I
    B[3*n:4*n, n:] = np.sqrt(2 * Om) * I
    B[4*n:, n:] = Om * gain * I
    return A, 0.5 * B @ B.T


def white(S, k, q):
    """The memoryless model with the same pull: d = q + k^2/(4q)."""
    n = len(S); O = np.zeros((n, n))
    A = np.block([[O, np.eye(n)], [-S - k, O]])
    N = np.zeros((2*n, 2*n)); N[n:, n:] = q * np.eye(n) + k @ k / (4 * q)
    return A, N


def grow(A, N, V, dt, steps):
    m = len(A)
    big = expm(np.block([[-A, N], [np.zeros((m, m)), A.T]]) * dt)
    F = big[m:, m:].T; Q = F @ big[:m, m:]
    out = [V]
    for _ in range(steps):
        V = F @ V @ F.T + Q; V = (V + V.T) / 2; out.append(V)
    return out


def start(S, extra):
    w2, U = np.linalg.eigh(S); w = np.sqrt(w2); n = len(S)
    V = np.zeros(((2 + extra) * n,) * 2)
    V[:n, :n] = U @ np.diag(.5 / w) @ U.T; V[n:2*n, n:2*n] = U @ np.diag(.5 * w) @ U.T
    if extra:
        V[2*n:4*n, 2*n:4*n] = .5 * np.eye(2 * n)
    return V


def energy(V, S):
    n = len(S); return .5 * np.trace(V[n:2*n, n:2*n]) + .5 * np.trace(S @ V[:n, :n])


def slow_rate_spectrum(S, k, g, Om):
    """Sum over modes of (force noise at the mode's frequency)/2."""
    w2, U = np.linalg.eigh(S); w = np.sqrt(w2)
    f = Om ** 2 / (w ** 2 + Om ** 2)
    kick = g ** 2 / Om * f                      # pointer's push on its atom
    q = g ** 2 / Om; read = 1 / (4 * q) * f     # noise of the smoothed record, seen as a position
    kk = U.T @ k @ U
    return .5 * (kick.sum() + ((kk ** 2).sum(1) * read).sum())


def never_entangles(A, N, n, side):
    """Least eigenvalue of the evolution's positivity matrix, for the state and with side B transposed.

    Both must be zero or more: then the evolution can't entangle A with B, from any start. Do this with the
    springs between atoms switched off, because those are electric forces and do entangle.
    """
    m = 5 * n; J = np.zeros((m, m)); I = np.eye(n)
    J[:n, n:2*n] = I; J[n:2*n, :n] = -I; J[2*n:3*n, 3*n:4*n] = I; J[3*n:4*n, 2*n:3*n] = -I
    f = np.ones(m); f[n:2*n][side] = -1; f[3*n:4*n][side] = -1
    out = []
    for t in (np.ones(m), f):
        a = A * t[:, None] * t[None]
        out.append(np.linalg.eigvalsh(N * t[:, None] * t[None] - .5j * (a @ J + J @ a.T)).min())
    return out


def report(n=6, kg=1e-3, Om=1e-2):
    S, k = chain(n, kg=kg)
    q = .5 * np.sqrt(np.mean(np.sum(k ** 2, 1)))      # best strength for the memoryless model
    floor = .5 * np.trace(q * np.eye(n) + k @ k / (4 * q))
    A, N = white(S, k, q); W = grow(A, N, start(S, 0), 5.0, 400)
    r_white = (energy(W[-1], S) - energy(W[200], S)) / (5.0 * 200)
    g = np.sqrt(q * Om)
    A, N = system(S, k, g, Om); Z = grow(A, N, start(S, 3), 5.0, 1200)
    r_slow = (energy(Z[-1], S) - energy(Z[600], S)) / (5.0 * 600)
    # static pull: hold the atoms at x and read the settled record
    A5 = A.reshape(5 * n, 5 * n); x = np.linspace(-1, 1, n)
    M = A5[2*n:, 2*n:]; z = np.linalg.solve(M, -A5[2*n:, :n] @ x)[2*n:]
    side = np.arange(n) % 2 == 0
    return dict(Om=Om, floor=floor, white=r_white, slow=r_slow, spectrum=slow_rate_spectrum(S, k, g, Om),
                static_error=np.abs(z - x).max(), ppt=min(never_entangles(*system(*chain(n, js=0, kg=kg), g, Om), n, side)), growth=np.linalg.eigvals(A).real.max())


if __name__ == "__main__":
    print("   Om    memoryless (formula, simulated)    slow (simulated, spectrum)    slow/memoryless   Newton error   entangling test (0 = never)")
    for Om in (3e-1, 1e-1, 3e-2, 1e-2, 3e-3):
        r = report(Om=Om)
        print(f"{r['Om']:6.0e}   {r['floor']:.4e}  {r['white']:.4e}      {r['slow']:.4e}  {r['spectrum']:.4e}"
              f"      {r['slow']/r['floor']:.2e}       {r['static_error']:.0e}      {r['ppt']:+.1e}")
