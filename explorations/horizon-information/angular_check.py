"""Check the round marginal surface bounds in angular.md. Requires SciPy."""

from math import cosh, exp, expm1, fsum, isclose, pi, sin, sqrt
from random import Random

from scipy.integrate import quad


def check(a, b, tol=2e-12):
    if not isclose(a, b, rel_tol=tol, abs_tol=tol):
        raise AssertionError((a, b))


def kernel_series(z):
    """g and the derivative of h=(g-g(0))/z from the power series."""
    if not 0 <= z < 1:
        raise ValueError(z)
    value0 = pi / cosh(pi * sqrt(3) / 2)
    # h = a1 + a2 z + ... . Use the recurrence a_n / a_(n-1).
    coefficient = value0
    hs = [value0]
    derivatives = []
    for n in range(2, 10000):
        coefficient *= (n * (n - 1) + 1) / n**2
        hs.append(coefficient * z ** (n - 1))
        derivatives.append((n - 1) * coefficient * z ** (n - 2))
        if derivatives[-1] < 1e-19:
            h = fsum(hs)
            return value0 + z * h, h, fsum(derivatives)
    raise ArithmeticError("Power series did not converge")


def kernel_spectral(z):
    """Integrate the Legendre generating function with a Laplace weight."""
    beta = sqrt(3) / 2
    t = 2 * z - 1

    def integrand(s):
        r = exp(-s)
        poisson = -expm1(-2 * s) / (1 - 2 * t * r + r * r) ** 1.5
        return exp(-s / 2) * sin(beta * s) * poisson / beta

    value, err = quad(integrand, 0, 84, epsabs=2e-14, epsrel=2e-14, limit=200)
    if err > 5e-13:
        raise ArithmeticError(err)
    return value


def floors(kernel):
    return kernel(0), kernel(0.5), 0.25 * kernel(0) + 0.75 * kernel(2 / 3)


def test_moments():
    """Cross-check the inverse, sharp competitor and noisy minorant."""
    g0 = kernel_spectral(0)
    rng = Random(6027)
    for _ in range(100):
        z = [rng.uniform(0, 0.92) for _ in range(6)]
        weights = [rng.random() for _ in z]
        p = [w / sum(weights) for w in weights]
        m = sum(w * y for w, y in zip(p, z))
        s = sum(w * y**2 for w, y in zip(p, z))
        t = [2 * y - 1 for y in z]
        # Transfer the two Legendre coefficients via 1/(1+l(l+1)).
        d = sum(w * x for w, x in zip(p, t)) / 3
        q = sum(w * (3 * x**2 - 1) / 2 for w, x in zip(p, t)) / 7
        check((1 + 3 * d) / 2, m)
        check(1 / 3 + 3 * d / 2 + 7 * q / 6, s)
        b, weight = s / m, m * m / s
        check(weight * b, m)
        check(weight * b**2, s)
        sharp = (1 - weight) * g0 + weight * kernel_spectral(b)
        actual = sum(w * kernel_spectral(y) for w, y in zip(p, z))
        if sharp > actual + 2e-12:
            raise AssertionError((sharp, actual))
        _, h, v = kernel_series(b)
        u = h - b * v
        check(g0 + u * m + v * s, sharp)
        for sign_m in (-1, 1):
            for sign_s in (-1, 1):
                m_obs, s_obs = m + sign_m * 0.01, s + sign_s * 0.02
                lower = g0 + u * m_obs + v * s_obs - abs(u) * 0.01 - v * 0.02
                if lower > sharp + 2e-12:
                    raise AssertionError((lower, sharp))


def main():
    a = floors(lambda z: kernel_series(z)[0])
    b = floors(kernel_spectral)
    print("Constraint                 Power series      Spectral integral")
    for label, left, right in zip(("Positive source", "Zero dipole", "Zero dipole and quadrupole"), a, b):
        check(left, right)
        print(f"{label:27} {left:.12f}    {right:.12f}")
    for i in range(20):
        check(kernel_series(i / 20)[0], kernel_spectral(i / 20))
    test_moments()
    print("20 kernel comparisons and 100 source and noise checks passed.")


if __name__ == "__main__":
    main()
