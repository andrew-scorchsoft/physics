"""Independent finite Gaussian and endpoint checks for STRIP-REF.md."""

from math import comb, factorial

import sympy as sp


x, y, H, j, Z, c, n = sp.symbols("x y H j Z c n")
r = x + y
u = j * (x - y)


def wick(power):
    """One complex component with squared attenuation c, variance (1-c)/H."""
    return sum(
        comb(power, k) ** 2 * factorial(k) * (c * x) ** (power - k)
        * ((1 - c) / H) ** k for k in range(power + 1)
    )


def generator(poly):
    """On the coefficient of exp(-r^2+u), with the source axis diagonal."""
    result = 0
    for v, eps in ((x, 1), (y, -1)):
        slope = -2 * r + eps * j
        first = sp.diff(poly, v) + slope * poly
        result += v * (sp.diff(first, v) + slope * first) + (1 - H * v) * first
    return sp.expand(result)


for m in range(9):
    p = wick(m)
    # Integrate the residual normalised exponential law, E[x^k]=k!/H^k.
    integrated = sum(coef * factorial(k) / H ** k
                     for (k,), coef in sp.Poly(p, x).terms())
    assert sp.cancel(integrated - factorial(m) / H ** m) == 0
    slope = (-H * sp.diff(p, c)).subs(c, 1)
    assert sp.cancel(slope - m * x ** (m - 1) * (m - H * x)) == 0

first = generator(r ** 4)
pred = r ** 3 * (20 + 8 * u) + r ** 4 * (
    -22 * r + 4 * r ** 3 - 4 * r * u + r * j ** 2 - H * (4 - 2 * r ** 2 + u)
)
assert sp.expand(first - pred) == 0
second = sp.Poly(generator(first), x, y, H, j)
assert min(a + b - d for a, b, d, _ in second.monoms()) == 2
weighted = (8 - 16 * (n + 1) + 4 * (n + 1) * (n + 2)
            + 2 * n * (5 - 4 * (n + 1)) + 2 * n * (2 * n + 1))
assert sp.expand(weighted) == 0
weak = generator(generator(r ** 3)).subs({y: 0, j: 0, H: Z / x})
assert sp.expand(weak).coeff(x, 1) == 72 - 60 * Z + 9 * Z ** 2
print("Finite Wick moments, derivative, all n, endpoint and weaker saturation pass.")
