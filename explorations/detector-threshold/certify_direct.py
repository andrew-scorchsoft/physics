"""D58. Exact reduction and ball enclosure of the direct count square.

Use python-flint 0.9.0. Append --check for separate floating-point quadrature
of the squared response (NumPy and SciPy). See DIRECT_BOUND.md.
"""
from math import factorial, prod

from flint import arb, ctx, fmpq, fmpq_poly

# The b_j of MEAN.md, with common denominator 80000 B.
LAYERS = [fmpq(x, 79403) for x in (80000, -893010, 2729690, -4341160, 3760800, -1336320)]
X = fmpq_poly([0, 1])


def rising(z, n):
    return prod(z + j for j in range(n))


def moment(z):
    return sum(b * rising(z, j) / factorial(j) for j, b in enumerate(LAYERS))


def mellin_coefficients():
    """Verify the polynomial identity after clearing the denominators."""
    difference = moment(X / 2) * moment((1 - X) / 2)
    coefficients = {}
    for n in (2, 3, 4):
        term = (8 * (X + 1) * (2 - X) * rising(X / 2, n)
                * rising((1 - X) / 2, n) / rising(fmpq(1, 2), 2 * n))
        # Every term with a larger index vanishes at -2n.
        coefficients[n] = difference(-2 * n) / term(-2 * n)
        difference -= coefficients[n] * term
    assert difference == 0
    return coefficients


def exact_integral():
    """Coefficients of 1, sqrt(2) and sqrt(2) log(1+sqrt(2))."""
    constant = radical = logarithm = fmpq(0)
    for n, a in mellin_coefficients().items():
        k = 2 * n - 1
        factor = a / (12 * 2**k)
        first, r = divmod((1 - X**2)**k * (1 - 2 * X**2), 2 - X**2)
        second, s = divmod((X**2 - 1)**k * (2 - X**2), X**2)
        assert r.is_constant() and s.is_constant()
        first, second = first.integral(), second.integral()
        at_root = second % (X**2 - 2)
        constant += factor * (first(1) - second(1) + at_root[0] + s[0])
        radical += factor * (at_root[1] - s[0] / 2)
        logarithm += factor * r[0] / 2
    return constant, radical, logarithm


def certify():
    ctx.prec = 160
    a, b, d = exact_integral()
    print("Exact coefficients:", a, b, d)
    root = arb(2).sqrt()
    integral = arb(a) + root * (arb(b) + arb(d) * (1 + root).log())
    scaled = 1152 * arb(6).sqrt() * arb.pi() * integral
    rate = arb("1.259323972", "0.000000001")
    square = scaled / rate**2
    assert arb("3.891443349") < square < arb("3.891443362")
    print("lambda_*^2 ||Q||^2 =", scaled)
    print("||Q||^2 in (3.891443349, 3.891443362)")
    return scaled


def quadrature(order):
    """Integrate the response before squaring. No Mellin transforms."""
    import numpy as np
    from scipy.special import gamma, gammaincc, roots_legendre

    layers = np.array([1, -11.162625, 34.121125, -54.2645, 47.01, -16.704, 0])
    derivative = np.diff(layers) / (79403 / 80000)

    def h(t):
        result = np.zeros_like(t)
        for j, b in enumerate(derivative):
            d = b / factorial(j)
            result += d * (gamma(j + 1) * gammaincc(j + 1, t*t)
                           - t * gamma(j + 0.5) * gammaincc(j + 0.5, t*t)) / 2
        return result

    nodes, weights = roots_legendre(order)
    # Both s and a-s are squared variables on [0,8]^2.
    x = 4 * (1 + nodes)
    dx2 = 8 * x * weights
    s = x[:, None]**2
    a = s + x[None, :]**2
    total = 0
    for q, w in zip((1 + nodes) / 2, weights / 2):
        response = ((1 - s/a) * np.exp(-(1 - q)*a) * h(q*a)) @ dx2
        total += w * (1 - q) * (response**2 @ dx2)
    return np.pi**3 / (2 * (np.pi / 24)**2.5) * total


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="also run numerical quadrature")
    args = parser.parse_args()
    value = certify()
    if args.check:
        for order in (48, 80):
            estimate = quadrature(order)
            print(f"Quadrature at order {order}: {estimate:.12f} (error {estimate-float(value):.2g})")
        assert abs(estimate - float(value)) < 1e-9
