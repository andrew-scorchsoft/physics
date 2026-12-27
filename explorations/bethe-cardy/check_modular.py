"""Check the exact rearrangement in cancellation.md from the modular side.

The only imported inputs are the parameters (3.15) and table 2 grids.
The direct product implementation in check_orbit.py supplies a separate
comparison at the end. This is floating point evidence, not a proof.
"""

import numpy as np

from check_direct import grid, potentials

TAU = 2j * np.pi


def wrap(x):
    return x - TAU * np.rint(x.imag / (2 * np.pi))


def modes(eps, eta, count):
    omega, delta = potentials(eps, eta)
    q = np.exp(-TAU / omega)
    y = np.exp(-TAU * (delta + (1 + eta) / 2) / omega)
    m = np.arange(1, count + 1)
    u, v = y[:, None] ** m, (q / y)[:, None] ** m
    c = eta * (v - u).sum(axis=0) / (1 - q**m)
    z = y if eta == -1 else q / y
    np.testing.assert_allclose(1 - c, (1 - z[:, None]**m).prod(axis=0) / (1 - q**m))
    # Coefficients of U + V. For an adjoint the two characters coincide.
    chi = (delta - omega + eta / 2)[:, None]
    b = 1j / (2 * np.pi * m) - q**m / (omega * (1 - q**m))
    a1, a2 = b - (chi + 0.5) / omega, b + (chi - 0.5) / omega
    uv = ((a1*u - a2*v).sum(axis=0) - 2*q**m) / (m * (1 - q**m))
    return m, c, uv


def predicted_norm(eps, eta, points=1024):
    m, c, _ = modes(eps, eta, 96)
    # Midpoint quadrature for the common limiting row norm.
    x = (np.arange(points) + 0.5) / (2 * points)
    s = np.sin(2 * np.pi * np.outer(x, m))
    kernel = (s * (4 * c / (1 - c))) @ s.T
    return 1 + abs(kernel).sum(axis=1).max() / (2 * points)


def remainder(group, n, eps, eta, count=192):
    k, scale = grid(group, n)
    t = k / (2 * scale)
    eye = np.eye(n)
    i, j = np.triu_indices(n, 1)
    alpha = np.vstack((eye[i] - eye[j], eye[i] + eye[j]))
    if group != "D":
        alpha = np.vstack((alpha, eye if group == "B" else 2*eye))
    d = np.zeros(n, dtype=complex)
    # Follow the zero logarithm branch, without wrapping the Newton residual.
    for e in np.linspace(1, eps, 9) if eps > 1 else [eps]:
        m, c, uv = modes(e, eta, count)
        omega, delta = potentials(e, eta)
        q = np.exp(-TAU / omega)
        y = np.exp(-TAU * (delta + (1 + eta) / 2) / omega)
        radius = max(abs(y).max(), abs(q/y).max(), abs(q))
        for _ in range(30):
            phase = 2 * np.pi * np.outer(alpha @ (t + d), m)
            # Check both signs of every root throughout continuation.
            ratio = radius * np.exp(abs(phase[:, 0].imag).max())
            assert ratio**count < 1e-16, (group, n, e, eta, ratio)
            cos = np.cos(phase)
            residual = d + alpha.T @ (np.sin(phase) @ (c / (np.pi*m))) / scale
            jac = eye + alpha.T @ ((cos @ (2*c))[:, None] * alpha) / scale
            if abs(residual).max() < 2e-14:
                break
            d -= np.linalg.solve(jac, residual)
        else:
            raise ArithmeticError((group, n, eps, eta, e))
    ratios = np.sin(np.pi * (alpha @ (t+d))) / np.sin(np.pi * (alpha @ t))
    sign, ld = np.linalg.slogdet(jac)
    value = (0.5 * TAU * eta * scale * (d @ d)
             + (n + 2*cos.sum(axis=0)) @ uv + 2*np.log(ratios).sum()
             - np.log(sign) - ld)
    return wrap(value), abs(sign * np.exp(ld) / (1-c).prod() - 1)


def limiting_remainder(eps, eta, count=96):
    """The convergent series in limit.md, using the first count modes."""
    m, c, uv = modes(eps, eta, 2*count)
    lam = 1 - c
    x = np.zeros_like(lam)
    x[1::2] = 2 * lam[:count] / lam[1::2]
    h = ((1 + (-1)**m - x) / (np.pi*m))[:count]
    char = (x[:count]**2 - x[1::2]) / 2
    return wrap(0.5 * TAU * eta / 4 * (h @ h) + uv[:count] @ char
                + np.pi * h[1::2].sum() - np.pi**2 / 2 * (m[:count] @ (h*h))
                - np.log(lam[:count]).sum())


def main():
    from check_orbit import solve

    worst = 0
    for eta in (+1, -1):
        limit_norm = predicted_norm(1.82, eta)
        assert abs(limit_norm - predicted_norm(1.82, eta, 512)) < 1e-4
        print(f"eta={eta:+} limiting inverse norm at 1.82: {limit_norm:.6f}")
        for eps in (1.0, 1.82):
            limit = limiting_remainder(eps, eta)
            assert abs(wrap(limit - limiting_remainder(eps, eta, 160))) < 1e-12
            print(f"eps={eps:.2f} limiting correction: {limit:.11f}")
            for group in "BCD":
                errors = []
                for n in (4, 8, 16, 32):
                    value, det_error = remainder(group, n, eps, eta)
                    direct = solve(group, n, eps, eta, check=False)[0]
                    worst = max(worst, abs(wrap(value - direct)))
                    errors.append(abs(wrap(value - limit)))
                    if n == 32:
                        assert det_error < 0.3
                print(group, "errors at ranks 4, 8, 16 and 32:",
                      *(f"{v:.3g}" for v in errors))
                assert errors[-1] < 1e-7
    print("Largest direct/modular difference over 48 cases:", worst)
    assert worst < 1e-9


if __name__ == "__main__":
    main()
