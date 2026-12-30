"""Numerical checks of MODEL.md, separate from the frozen tests. OpenAI Codex.

Use c = hbar = 4*pi*kappa = 1. The shell test concerns the linearised
Hamiltonian. The ray test propagates the positive continuum band, not a
finite-width wavefunction. These are synthetic consistency checks.
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solveh_banded
from scipy.optimize import brentq

X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])


def gaps(u):
    """Project physical terms into the rotated singlet subspace."""
    theta = np.pi / 4 + u / 2
    v = np.kron(np.eye(2), np.array([0, 1, -1, 0])[:, None] / np.sqrt(2))
    swap_v = v.reshape(2, 2, 2, 2).swapaxes(0, 1).reshape(8, 2)
    v = np.cos(theta) * v - 1j * np.sin(theta) * swap_v
    x, y, z = [v.conj().T @ np.kron(p, np.eye(4)) @ v for p in (X, Y, Z)]
    pair = (np.kron(x, x) + np.kron(y, y)) / 2
    return np.array([np.ptp(np.linalg.eigvalsh(h)) for h in (z / 2, pair)])


def shell_test(n, charges):
    """Pinned at R=16. Use radial finite volumes from the source shell at 1.

    Inside the shell the regular solution has no radial flux. Each exterior
    face has area proportional to its squared midpoint radius. Solve for the
    responses at 1, 2, 4 and 8 to unit shell loads at the same radii.
    """
    weights = n * (1 + (np.arange(15 * n) + 0.5) / n) ** 2
    k = np.zeros((2, len(weights)))
    k[0] = weights
    k[0, 1:] += weights[:-1]
    k[1, :-1] = -weights[:-1]
    idx = np.array([0, 1, 3, 7]) * n
    loads = np.zeros((len(weights), 4))
    loads[idx] = np.eye(4)
    g = solveh_banded(k, loads, lower=True)[idx]
    np.testing.assert_allclose(g, g.T, atol=1e-11)

    # Reference occupations have zero charge. Match each *isolated*
    # excitation energy by varying the bare gap B, with charge slope*B.
    def calibrate(energy, slope, diagonal):
        def residual(bare):
            return bare - (slope * bare) ** 2 * diagonal / 2 - energy

        return brentq(residual, 0, 2 * energy, xtol=1e-20)

    energy = 1e-6
    ratios = []
    for slope in charges:
        counts = []
        for source in charges:
            q = source * calibrate(energy, source, g[0, 0])
            # After subtracting the isolated dressing the fractional gap
            # change is the cross energy divided by isolated probe energy.
            b = np.array([calibrate(energy, slope, d) for d in g.diagonal()[1:]])
            counts.append(np.diff(np.log1p(-q * g[0, 1:] * slope * b / energy)))
        ratios.append((counts[1] - counts[0]) / energy)
    return np.array(ratios)


def band(x, p, mass, strength, power=2):
    """Two-dimensional slice with a pinned boundary at R=64."""
    u = strength * (1 / np.linalg.norm(x) - 1 / 64)
    f = 1 - np.sin(u)
    h = mass * f * Z + f**power * (p[0] * X + p[1] * Y)
    return np.linalg.eigvalsh(h)[-1]


def ray(power):
    """Integrate the refracted ray to the far plane using x as parameter."""
    length, strength = 12.0, 1e-5
    steps = 1e-4 * np.eye(4)

    def rhs(x, state):
        y, px, py, _ = state
        z = np.array([x, y, px, py])

        def energy(w):
            return band(w[:2], w[2:], 0, strength, power)

        ex, ey, vx, vy = [(energy(z + h) - energy(z - h)) / 2e-4 for h in steps]
        return np.array([vy, -ex, -ey, 1]) / vx

    sol = solve_ivp(rhs, (-length, length), [1, 1, 0, 0], method="DOP853",
                    atol=1e-12, rtol=1e-11, max_step=0.5)
    assert sol.success
    y, px, py, time = sol.y[:, -1]
    np.testing.assert_allclose(band([length, y], [px, py], 0, strength, power),
                               band([-length, 1], [1, 0], 0, strength, power),
                               rtol=1e-9)
    # Impact parameter one. Keep the finite endpoints and boundary offset.
    return np.array([-np.arctan2(py, px) * np.hypot(length, 1) / length,
                     (time - 2 * length) / (np.arcsinh(length) - length / 64)]) / strength


def main():
    h = 1e-5
    charges = (gaps(-h) - gaps(h)) / (2 * h * gaps(0))
    np.testing.assert_allclose(charges, [1, 2], atol=1e-9, rtol=0)
    print("Normalised source slopes", charges)
    target = np.array([[1/4, 1/8], [1/2, 1/4]])
    coarse, fine = [shell_test(n, charges) for n in (8, 64)]
    assert np.max(abs(fine - target)) < np.max(abs(coarse - target)) / 10
    np.testing.assert_allclose(fine, target, rtol=3e-5)
    print("Log shifts / E, A and B probes, radii 2->4 and 4->8\n", fine)

    x, dx = np.array([2., 0.]), np.array([1e-4, 0.])
    # A packet with both rest and kinetic terms. Reverse its momentum to
    # test for an odd part of the scalar source response.
    scale = 1 / np.linalg.norm(x) - 1 / 64
    for sign in (-1, 1):
        p = sign * np.array([0.6, 0.8])
        slope = (band(x, p, 2, -h / scale) - band(x, p, 2, h / scale)) / (2 * h)
        np.testing.assert_allclose(slope / band(x, p, 2, 0), 6 / 5, rtol=1e-9)

    for m in (0.7, 3.5):
        def energy(position, momentum):
            return band(position, momentum, m, 0.05)

        force = (energy(x - dx, 0 * dx) - energy(x + dx, 0 * dx)) / (2 * dx[0])
        dp = m * dx
        curvature = (energy(x, dp) + energy(x, -dp) - 2 * energy(x, 0 * dp)) / dp[0]**2
        u = 0.05 * (1 / 2 - 1 / 64)
        np.testing.assert_allclose(force * curvature, -(1 - np.sin(u))**3 *
                                   np.cos(u) * 0.05 / 4, rtol=1e-6)
        print("Mass and initial radial acceleration", m, force * curvature)

    for power in (0, 1, 2):
        coefficients = ray(power)
        np.testing.assert_allclose(coefficients, [2 * power] * 2, atol=0.001)
        print("Hopping exponent, normalised bend and delay", power, coefficients)


if __name__ == "__main__":
    main()
