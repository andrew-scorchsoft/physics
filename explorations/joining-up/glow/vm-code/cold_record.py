"""Best try at a counterexample: monitor with a LOWERING operator (cold, clock-framed) and feed the record back.

One oscillator, x = (b + b^+)/sqrt2. Record r dt = <c + c^+> dt + dW, then a kick exp(-i k r x dt).
Average pull of the record on matter: force = -K <x>.
The glow is the chance per time of leaving the ground state. One step is built from Kraus operators and
averaged over r by Gauss-Hermite quadrature, so no feedback master equation is assumed.
"""
import numpy as np
from scipy.linalg import expm

n = 14
b = np.diag(np.sqrt(np.arange(1, n)), 1)
x = (b + b.T) / np.sqrt(2)
p = (b - b.T) / (1j * np.sqrt(2))
nodes, wts = np.polynomial.hermite_e.hermegauss(24)
wts = wts / wts.sum()


def step(rho, c, k, dt):
    out = np.zeros_like(rho)
    for y, w in zip(nodes, wts):
        dY = y * np.sqrt(dt)                          # ostensible measure: r dt = dY
        M = expm(-1j * k * x * dY) @ (np.eye(n) + c * dY - 0.5 * c.conj().T @ c * dt
                                      + 0.5 * c @ c * (dY**2 - dt))
        out += w * M @ rho @ M.conj().T
    return out


def measure(c, k, dt=1e-5):
    g = np.zeros((n, n), complex); g[0, 0] = 1
    glow = 1 - step(g, c, k, dt)[0, 0].real
    v = expm(-1j * 0.3 * p) @ np.eye(n)[:, 0]          # displaced: <x> = 0.3, <p> = 0
    rho = np.outer(v, v.conj())
    f = lambda kk: np.trace(p @ step(rho, c, kk, dt)).real
    return glow / dt, (f(k) - f(0)) / dt / 0.3


print("Record's average pull held at K = 1. Floor for independent noise is K/2 = 0.5")
for g in (0.5, 4, 16, 64):
    k = 1 / (2 * np.sqrt(g))
    r1 = measure(np.sqrt(g) * x, k)
    k2 = 1 / np.sqrt(2 * g)
    r2 = measure(np.sqrt(g) * b, k2)
    print(f"  strength {g:4}: read x directly: glow {r1[0]:.4f}, pull {r1[1]:+.3f} | "
          f"read with lowering operator: glow {r2[0]:.4f} (K^2/4g = {1 / (4 * g):.4f}), pull {r2[1]:+.3f}")
