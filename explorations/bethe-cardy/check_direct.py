"""Independent test of arXiv:2612.35637, Appendix B.1.5 (NumPy only).

Differentiate the original theta product in (B.1), with nome exp(2 pi i omega).
Neither the modular Fourier series nor an assumed inverse enters this calculation.
For reproducible timings use OPENBLAS_NUM_THREADS=1 python check_direct.py.
"""

import numpy as np

TAU_I = 2j * np.pi


def potentials(eps, eta):
    """The two rays and chemical potentials of section 3.1.4, equation (3.15)."""
    omega = eps * (eta + 1j * np.sqrt(3)) / 2
    r = np.array([0.62, 0.65, 0.73])
    xi = np.array([0.021 + 0.013j, -0.017 + 0.019j, -0.004 - 0.032j])
    delta = r * (omega - eta / 2) + xi
    a = delta.real - omega.real * delta.imag / omega.imag
    assert np.all((0 < -eta * a) & (-eta * a < 1))  # (B.16)
    return omega, delta


def grid(family, n):
    """Return 2 P t_i (integers) and P = gamma h^vee, table 2 and (B.29)."""
    j = np.arange(n - 1, -1, -1)
    return {
        "B": (2 * j + 1, 2 * n - 1),
        "C": (2 * j + 2, 2 * n + 2),
        "D": (2 * j, 2 * n - 2),
    }[family]


def pair_derivative(t, omega, delta, eta):
    """Sum eta omega (log P)'/(2 pi i) over all three chirals and a root pair."""
    q = np.exp(TAU_I * omega)
    x = delta[:, None, None] + omega * np.array([-t, t])
    # theta_0(x) = product_{m>=0} (1-z q^m)(1-q^(m+1)/z).
    z = np.exp(TAU_I * x)
    w = q / z
    derivative = 0.5 - x / (omega - eta / 2)
    # Once the factors are small the omitted tail is bounded by geometric sums.
    while max(abs(z).max(), abs(w).max()) > 1e-18 * (1 - abs(q)):
        derivative += z / (1 - z) - w / (1 - w)
        z *= q
        w *= q
    return eta * omega * derivative.sum(axis=(0, 1))


def jacobian(family, n, eps, eta):
    """Build the complete normalised F'(0) in the orthogonal coordinates."""
    k, p = grid(family, n)
    omega, delta = potentials(eps, eta)
    weight = pair_derivative(np.arange(2 * p + 1) / (2 * p), omega, delta, eta)
    # Each positive root alpha and its negative contribute weight * alpha alpha^T.
    minus = weight[abs(k[:, None] - k)]
    plus = weight[k[:, None] + k]
    np.fill_diagonal(minus, 0)
    np.fill_diagonal(plus, 0)
    diagonal = (minus + plus).sum(axis=1)
    if family == "B":
        diagonal += weight[k]             # e_i
    if family == "C":
        diagonal += 4 * weight[2 * k]     # 2 e_i
    return (np.diag(diagonal) + plus - minus) / p


def operators(positive, u, eps, eta):
    """Evaluate the undifferentiated Bethe operators (B.1) at small rank."""
    omega, delta = potentials(eps, eta)
    roots = np.vstack([positive, -positive])
    x = delta[:, None] + roots @ u
    q = np.exp(TAU_I * omega)
    z = np.exp(TAU_I * x)
    theta = np.ones_like(z)
    # Here eps is 0.1 or 1.82, so |q|^110 < 2e-26 in both cases.
    for m in range(110):
        theta *= (1 - z * q**m) * (1 - q**(m + 1) / z)
    factors = np.exp(np.pi * 1j * (x - x**2 / (omega - eta / 2))) / theta
    sign = (-1.0) ** positive.sum(axis=0)
    return sign * np.prod(factors.prod(axis=0)[:, None] ** roots, axis=0)


def check_roots(family, n=7):
    """Check (3.4), (B.2), the derivative and the leading displacement (3.7)."""
    k, p = grid(family, n)
    e = np.eye(n)
    i, j = np.triu_indices(n, 1)
    positive = [e[i] + e[j], e[i] - e[j]]
    if family in ("B", "C"):
        positive.append(e if family == "B" else 2 * e)
    roots = np.vstack(positive)
    t = k / (2 * p)
    np.testing.assert_allclose(roots.T @ roots, p * np.eye(n))
    s1 = 2j * roots.T @ np.sin(2 * np.pi * (roots @ t))
    sign = 1 if family == "C" else -1
    np.testing.assert_allclose(s1, sign * 2j * np.sin(4 * np.pi * t), atol=1e-13)
    for eta in (+1, -1):
        # Differentiate the raw operators numerically, taking logs of ratios
        # close to unity to avoid any ambiguity in the branches.
        omega, _ = potentials(1.82, eta)
        h = 1e-6
        columns = []
        for v in e:
            upper = operators(roots, omega * t + h * v, 1.82, eta)
            lower = operators(roots, omega * t - h * v, 1.82, eta)
            columns.append(np.log(upper / lower) / (2 * h))
        direct = eta * omega * np.column_stack(columns) / (TAU_I * p)
        np.testing.assert_allclose(jacobian(family, n, 1.82, eta), direct,
                                   rtol=0, atol=1e-8)

        # Test the first Newton step against (3.7). The modular variables
        # appear only on the prediction side of this comparison.
        omega, delta = potentials(0.1, eta)
        q0 = operators(roots, omega * t, 0.1, eta)
        f0 = eta * omega * np.log(q0) / (TAU_I * p)
        step = np.linalg.solve(jacobian(family, n, 0.1, eta), -f0)
        qt = np.exp(-TAU_I / omega)
        yt = np.exp(-TAU_I * (delta + (eta + 1) / 2) / omega)
        leading = -sign * eta * omega * np.sin(4 * np.pi * t) / (np.pi * p)
        leading *= (qt / yt - yt).sum()
        assert abs(step - leading).max() < 2e-6 * abs(leading).max()


def main():
    for family in "BCD":
        check_roots(family)
    print("Maximum absolute row sum of the inverse of F'(0), (3.15)")
    print("eta   eps     N              B              C              D")
    for eta in (+1, -1):
        for eps in (0.03, 0.5, 1.0, 1.82):
            for n in (20, 100, 200, 400):
                norms = []
                for family in "BCD":
                    matrix = jacobian(family, n, eps, eta)
                    inverse = np.linalg.inv(matrix)
                    norm = np.linalg.norm(inverse, ord=np.inf)
                    residual = np.linalg.norm(matrix @ inverse - np.eye(n), ord=np.inf)
                    assert residual < 1e-11
                    if eps == 0.03:  # The small-epsilon limit in (B.36).
                        assert np.linalg.norm(matrix - np.eye(n), ord=np.inf) < 1e-12
                    norms.append(norm)
                print(f"{eta:+3d} {eps:5.2f} {n:5d}", *(f"{v:14.10f}" for v in norms))


if __name__ == "__main__":
    main()
