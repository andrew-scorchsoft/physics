"""Reproduce the zero count in MEAN.md using python-flint 0.9.0."""
from fractions import Fraction as Q
from math import factorial, prod

from flint import arb, arb_poly, ctx, fmpq


def coefficients():
    """Check the moment conditions over the rationals before using balls."""
    A = [Q(x) for x in "1 -11.162625 34.121125 -54.2645 47.01 -16.704".split()]
    b = [a / Q(79403, 80000) for a in A]

    def term(t, k):
        return b[k] * prod(t + i for i in range(k)) / factorial(k)

    def derivative(t):
        return sum(term(t, k) * sum(1 / (t + i) for i in range(k))
                   for k in range(len(b)))

    for t in (Q(1, 2), Q(1), Q(3, 2)):
        assert sum(term(t, k) for k in range(len(b))) == 0
    assert derivative(Q(1)) == Q(1, 3)
    assert derivative(Q(3, 2)) == -Q(170737, 3 * 79403)
    return [arb(fmpq(x.numerator, x.denominator)) for x in b]


def series(b, kappa, pi, N, R):
    """D(z) = A(z) log z + B(z), through degree N-1, with a common tail."""
    c = pi / 24
    a = [arb(0), arb(0)]
    d = [arb(0), kappa]
    for j in range(2, N + 1):
        m = arb(j + 2) / 2
        w = [x * (m + k).gamma() / factorial(k) for k, x in enumerate(b)]
        C = pi / (2 * (m * c.log()).exp() * 4**j * factorial(j) * factorial(j + 1))
        if j == N:
            E = C * sum(abs(x) for x in w)
            ratio = R * (m + 5).sqrt() * 2 / (4 * c.sqrt() * (j + 1) * (j + 2))
            assert ratio < arb(1) / 2
            tail = 2 * (N + 20) * E * R**N
            assert tail < arb(10)**-40
            return a, d, tail
        L = arb(2).log() + (arb(j + 1).digamma() + arb(j + 2).digamma()) / 2
        a.append(-C * sum(w) / 2)
        d.append(C * sum(x * (L - ((m + k).digamma() - c.log()) / 4)
                         for k, x in enumerate(w)))


def cover_lip(A, B, error, pi, left, right, level=0):
    """Enclose D(-x+i0) away from the nonpositive real axis on whole intervals."""
    mid = (left + right) / 2
    step = arb(0, (right - left) / 2)
    x = mid + step
    assert x.contains(left) and x.contains(right) and x > 0
    # Translate both polynomials at the dyadic midpoint before interval evaluation.
    shift = arb_poly([-mid, -1])
    aval = A(shift)(step)
    if not (pi * aval + error).contains(0):
        return 1
    if aval * x.log() + B(shift)(step) + error > 0:
        return 1
    assert level < 18
    return (cover_lip(A, B, error, pi, left, mid, level + 1)
            + cover_lip(A, B, error, pi, mid, right, level + 1))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the certificate assertions.")
    ctx.prec = 448
    b = coefficients()
    pi, N, R = arb.pi(), 192, 625
    delta = arb(1) / 4
    kappa = arb(6).sqrt() * 170737 / (8 * 79403)
    a, d, tail = series(b, kappa, pi, N, R)
    ir = (sum((abs(a[j]) * (pi - delta.log()) + abs(d[j])) * delta**(j - 1)
              for j in range(2, N)) + tail) / kappa
    assert ir < arb(596) / 1000
    theta = pi / 16
    scale = arb(1).exp() * (4 * theta).cos()
    sup = abs(b[0]) + sum(abs(b[k]) * (k / scale)**k / factorial(k)
                          for k in range(1, len(b)))
    uv = 8 * pi * sup / (theta.sin()**3 * R**2)
    assert uv < arb(987) / 1000
    A, B = arb_poly(a), arb_poly(d)
    error = arb(0, tail.upper())
    assert pi * A(-delta) + error > 0
    count = cover_lip(A, B, error, pi, delta, arb(R))
    print("Series tail", tail.str(8), "IR", ir.str(10), "UV", uv.str(10))
    print("Upper lip covered in", count, "intervals")


if __name__ == "__main__":
    main()
