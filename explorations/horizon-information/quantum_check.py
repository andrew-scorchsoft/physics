"""Independent checks of the prescribed quantum probe in quantum.md."""
from math import comb, factorial, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import eval_hermite, roots_hermite


def readout(g):
    # Remove the common exp(-x^2) from bra and ket before quadrature.
    x, w = roots_hermite(200)
    w = w / sqrt(pi)
    phase = np.exp(0.5j * g * x**2)
    amplitudes = []
    for n in range(32):
        h = eval_hermite(n, x) / sqrt(2**n * factorial(n))
        amplitudes.append(w @ (h * phase))
        k = n // 2
        prob = (0.0 if n % 2 else comb(2*k, k) / 4**k
                * (g*g / (4 + g*g))**k / sqrt(1 + g*g/4))
        assert abs(abs(amplitudes[-1])**2 - prob) < 2e-13
    y_psi = (g + 1j) * x * phase  # -i d/dx, omitting the ground state
    mixed = w @ abs((x * phase + y_psi) / sqrt(2))**2
    number = (w @ (x**2 + abs(y_psi)**2) - 1) / 2
    overlap2 = abs(w @ phase**2)**2
    assert abs(overlap2 - 1/sqrt(1 + g*g)) < 2e-13
    return np.array(amplitudes), number, mixed


def smooth(g, width):
    # Synthetic smooth tide, unit bare frequency, z = proper time / width.
    def equation(z, state):
        force = g * 2 * np.sin(pi*z)**2 - width
        return (np.array([[0, width], [force, 0]]) @ state.reshape(2, 2)).ravel()

    sol = solve_ivp(equation, (0, 1), np.eye(2).ravel(), method="DOP853",
                    rtol=1e-12, atol=1e-14)
    assert sol.success
    mat = sol.y[:, -1].reshape(2, 2)
    assert abs(np.linalg.det(mat) - 1) < 1e-11
    return np.linalg.norm(mat - [[1, 0], [g, 1]])


if __name__ == "__main__":
    for ratio in (0.0, 0.125, 0.5, 1.0):
        b, omega = 0.5, 0.095
        delta_m = b**3 * (ratio * omega)**2 / 2
        a, n, low = readout(-2*ratio)
        other, m, high = readout(2*ratio)
        _, transverse, _ = readout(-ratio)
        assert np.max(abs(a.conj() - other)) < 1e-13
        assert abs(n - m) < 1e-13
        total = n + 2*transverse
        assert abs(total - 3*delta_m/(b**3 * omega**2)) < 1e-12
        assert abs(high - low - 2*ratio) < 1e-12
        print("P/omega, total, mixed variances:", ratio, total, low, high)
    np.testing.assert_allclose([low, high], [0.5, 2.5], atol=1e-12, rtol=0)
    for g in (-2, -1, 1, 2):
        errors = [smooth(g, 10.0**(-k)) for k in (2, 3, 4, 5, 6)]
        print("shear and transfer errors:", g, errors)
        assert all(e2 < 0.11*e1 for e1, e2 in zip(errors, errors[1:]))
        assert errors[-1] < 5e-6
