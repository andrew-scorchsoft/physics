"""Vacuum pair rates for a real scalar chi of mass m = 1, at lowest order.

Coupling J = m^2 chi^2. One pair has strength R(s) = m^4 beta/(4 pi), beta = sqrt(1 - 4 m^2/s).
Noise N(P) on J gives  rate per 4-volume = int d^4P/(2 pi)^4 N(P) R(s).
Signature (+,-,-,-), clock at rest, so P.n = w.
"""
import numpy as np
from scipy.integrate import dblquad, quad

PI = np.pi
beta = lambda s: np.sqrt(max(0.0, 1 - 4 / s)) if s > 4 else 0.0
R = lambda s: beta(s) / (4 * PI)


def by_P(N, wmax):
    """int d^4P/(2pi)^4 N(w,k) R, with w < wmax. Uses w and pair mass."""
    f = lambda M, w: 4 * PI * np.sqrt(max(w * w - M * M, 0)) * M * N(w, M * M) * R(M * M)
    return dblquad(f, 2, wmax, lambda w: 2, lambda w: w, epsrel=1e-7)[0] / (2 * PI) ** 4


def by_pair(S, emax):
    """The same for N = S(w) only: a double integral over the two particles' energies."""
    # (1/2) int d3p1 d3p2 /((2pi)^6 4 E1 E2) |2 m^2|^2 S(E1+E2);  d3p/(2E) = 2 pi p dE
    f = lambda e2, e1: (2 * PI) ** 2 * np.sqrt((e1**2 - 1) * (e2**2 - 1)) * S(e1 + e2)
    return 0.5 * 4 * dblquad(f, 1, emax - 1, lambda e: 1, lambda e: max(1, emax - e), epsrel=1e-7)[0] / (2 * PI) ** 6


print("1. Section XIV as printed: D0 constant, local kernels. Energy cut at w < W")
for W in (10, 20, 40, 80, 160):
    a, b = by_P(lambda w, s: 1.0, W), by_pair(lambda w: 1.0, W)
    print(f"   W = {W:4d}  rate/D0 = {a:.4e} (pairs one by one {b:.4e})   rate/W^4 = {a / W**4:.3e}")
print(f"   limit of rate/W^4 = {PI / 3 / (4 * PI) / (2 * PI) ** 4:.3e}")

print("2. The same noise with a clock of width sigma: D0 exp(-(sigma w)^2/2). Finite, with a frame")
for sg in (0.1, 0.3, 1.0, 2.0):
    S = lambda w: np.exp(-(sg * w) ** 2 / 2)
    W = min(400, 2 + 12 / sg)
    print(f"   sigma m = {sg}:  rate/D0 = {by_P(lambda w, s: S(w), W):.5e}, one by one {by_pair(S, W):.5e}, "
          f"massless form {(1 / (4 * PI)) * (4 * PI / 3) * 2 / sg**4 / (2 * PI) ** 4:.3e}")

print("3. Relativistic average F = g/s, g = 1: least noise N = |F|. Pair masses 2m to 20m, rapidity below eta")
I = quad(lambda s: 0.5 * s * R(s) / s, 4, 400)[0] * 4 * PI / (2 * PI) ** 4
for eta in (1, 2, 4, 8, 16):
    print(f"   eta < {eta:2d}: rate/g = {I * quad(lambda e: np.sinh(e) ** 2, 0, eta)[0]:.3e}")

print("4. Same average, decoherence D quiet above the clock's frequency. Positivity then sets M = F^2/(4D)")
sg = 1.0
for W in (4, 6, 8, 10):
    N = lambda w, s: 0.5 / s * (np.exp(-(sg * w) ** 2 / 2) + np.exp((sg * w) ** 2 / 2))
    print(f"   W = {W:2d}: rate/g = {by_P(N, W):.3e}")

print("5. Average ALSO smeared by the clock, as in eq (42): F = (g/s) exp(-2 (sigma w)^2). N = |F|")
for sg in (0.1, 0.3, 1.0):
    for W in (2 + 3 / sg, 2 + 6 / sg):
        print(f"   sigma m = {sg}, W = {W:5.1f}: rate/g = {by_P(lambda w, s: np.exp(-2 * (sg * w) ** 2) / s, W):.5e}")

print("6. Quantum environment, TCL rate of eq (63) for energy gained E, m_E = 1, g = 1, per clock-cell volume")
for sg in (0.3, 1.0, 2.0, 4.0):
    # d3k/((2pi)^3 2E) = p dE/(4 pi^2)
    kap = lambda w: np.sqrt(2 * PI) * sg * quad(
        lambda e: np.sqrt(e * e - 1) * np.exp(-(sg * (w + e)) ** 2 / 2), 1, 1 + 12 / sg)[0] / (4 * PI**2)
    ws = np.linspace(2, 2 + 10 / sg, 400)
    k = np.array([kap(w) for w in ws])
    pk = np.array([quad(lambda M: 4 * PI * np.sqrt(max(w * w - M * M, 0)) * M * R(M * M), 2, w)[0] if w > 2 else 0
                   for w in ws])
    print(f"   sigma m = {sg}: excitation rate = {np.trapezoid(k * pk, ws) / (2 * PI) ** 4:.3e}")
