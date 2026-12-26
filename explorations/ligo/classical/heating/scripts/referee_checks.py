"""Referee's own checks of the heating formula. Written before opening the
author's scripts. Three tests, all in units with hbar = K(alpha-beta) = 1.

 1. Two interacting particles on a ring with overlapping mass profiles: the
    energy put in by the loss term, computed straight from the density matrix,
    against sum_i int |m_i'|^2 / M_i. Also a two-particle 'atom' whose mass
    profile hangs on its nucleus, or on its centre of mass.
 2. The least value of int |grad m|^2 for mass M inside a ball of radius a,
    found numerically, against 45 M^2/(4 pi a^5).
 3. A quantum oscillator coupled to a classical one: does the back-reaction
    cancel the heating?
"""
import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov, eigh_tridiagonal

# ---------------------------------------------------------------- test 1
n, L = 30, 10.0
x = np.arange(n) * L / n
k = 2 * np.pi * np.fft.fftfreq(n, L / n)
F = np.exp(1j * np.outer(k, x)) / np.sqrt(n)
P2 = (F.conj().T * k**2) @ F                       # p^2 on the ring
I = np.eye(n)

def bump(centre, mass, width):
    """A smooth periodic lump of the given mass, cut off below the grid scale."""
    q = 2 * np.pi * np.arange(-5, 6) / L
    c = np.exp(-q**2 * width**2 / 2) * mass / L
    return np.real(np.sum(c[:, None] * np.exp(1j * q[:, None] * (x[None, :] - centre)), axis=0))

def grad2(mass, width):
    q = 2 * np.pi * np.arange(-5, 6) / L
    return np.sum(q**2 * np.exp(-q**2 * width**2)) * mass**2 / L

def heat(M1, M2, V, density):
    """-Tr[H (rate * rho)] with rate = int (m - m')^2, rho thermal."""
    X1, X2 = np.meshgrid(x, x, indexing="ij")
    H = np.kron(P2, I) / (2 * M1) + np.kron(I, P2) / (2 * M2) + np.diag(V(X1 - X2).ravel())
    m = np.array([density(a, b) for a, b in zip(X1.ravel(), X2.ravel())])
    G = m @ m.T * (L / n)
    d = np.diag(G)
    R = d[:, None] + d[None, :] - 2 * G
    w, U = np.linalg.eigh(H)
    p = np.exp(-(w - w[0]) / 0.7); p /= p.sum()
    rho = (U * p) @ U.conj().T
    return -np.real(np.trace(H @ (R * rho)))

V = lambda r: 3.0 * np.cos(2 * np.pi * r / L) + 1.5 * np.cos(4 * np.pi * r / L)
M1, M2 = 1.0, 2.5
got = heat(M1, M2, V, lambda a, b: bump(a, M1, 1.0) + bump(b, M2, 0.8))
print("1. two particles, overlapping, interacting: direct %.6f  sum rule %.6f"
      % (got, grad2(M1, 1.0) / M1 + grad2(M2, 0.8) / M2))
Mn, me = 4.0, 0.5
got = heat(Mn, me, V, lambda a, b: bump(a, Mn + me, 1.0))
print("   atom, mass pinned to nucleus: direct %.6f  int|m'|^2/M_nuc %.6f  int|m'|^2/M_atom %.6f"
      % (got, grad2(Mn + me, 1.0) / Mn, grad2(Mn + me, 1.0) / (Mn + me)))

# ---------------------------------------------------------------- test 2
N = 4000
h = 1.0 / N
r = (np.arange(N) + 0.5) * h                       # m on midpoints, m(1) = 0
rf = np.arange(1, N) * h                           # faces between midpoints
diag = np.zeros(N); w = 4 * np.pi * rf**2 / h
diag[:-1] += w; diag[1:] += w; diag[-1] += 4 * np.pi / (h / 2)
A = np.diag(diag[:1])                              # solved below by banded solve
from scipy.linalg import solve_banded
ab = np.zeros((3, N)); ab[1] = diag; ab[0, 1:] = -w; ab[2, :-1] = -w
c = 4 * np.pi * r**2 * h                           # mass functional
u = solve_banded((1, 1), ab, c)
print("2. least int|grad m|^2 a^5/M^2 = %.6f   45/(4 pi) = %.6f" % (1 / (c @ u), 45 / (4 * np.pi)))
print("   same, uniform ball smoothed over nothing: infinite (a sharp edge has infinite gradient)")
s = 1.0
print("   Gaussian of rms width s per axis: %.5f M^2/s^5" % (3 / (16 * np.pi**1.5)))

# ---------------------------------------------------------------- test 3
# dq = p dt;  dp = (-w^2 q - lam z) dt + noise D0;  dz = v dt;
# dv = (-W^2 z - lam q - g v) dt + noise D2.   hbar = mass = 1.
# Second moments obey dC/dt = A C + C A^T + S.
print("3. quantum oscillator (w=1) + classical oscillator (W); heating rate D0/2 = 0.5")
for W, lam, g in [(1.0, 0.0, 0.0), (1.0, 0.2, 0.0), (1.0, 0.2, 0.3), (30.0, 0.2, 0.3)]:
    A = np.array([[0, 1, 0, 0], [-1, 0, -lam, 0], [0, 0, 0, 1], [-lam, 0, -W**2, -g]], float)
    D0 = 1.0; D2 = lam**2 / (4 * D0)               # least noise the trade-off allows
    S = np.diag([0, D0, 0, D2])
    C = np.diag([0.5, 0.5, 0, 0]); T, m = 200.0, 20000; dt = T / m
    B = np.kron(A, np.eye(4)) + np.kron(np.eye(4), A)
    E = expm(np.block([[B, S.reshape(-1, 1)], [np.zeros((1, 17))]]) * T)
    CT = (E @ np.append(C.ravel(), 1))[:16].reshape(4, 4)
    Em = 0.5 * (CT[1, 1] + CT[0, 0]); tot = Em + 0.5 * (CT[3, 3] + W**2 * CT[2, 2]) + lam * CT[0, 2]
    line = "   W=%4.0f lam=%.1f field damping=%.1f: matter gained %.2f, all gained %.2f, no-field value %.2f" % (
        W, lam, g, Em - 0.5, tot - 0.5, D0 / 2 * T)
    if lam and g:
        Cs = solve_continuous_lyapunov(A, -S)
        line += "; settles at %.3g" % (0.5 * (Cs[1, 1] + Cs[0, 0]))
    print(line, "" if g else " (D0+D2)T/2 = %.2f" % ((D0 + D2) / 2 * T))
