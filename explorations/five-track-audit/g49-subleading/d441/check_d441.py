"""Exact arithmetic consequences and tail powers, not a numerical metric check."""
from fractions import Fraction as F
from math import factorial


def partitions(n, lower=1):
    if not n:
        yield ()
    for j in range(lower, n + 1):
        for p in partitions(n-j, j):
            yield (j,) + p


def bulk(n):
    return sum((F(1, j) for j in range(1, n + 1) if n % j == 0), F(0))


def coefficient(p):
    out = F(1)
    for j in p:
        out *= bulk(j)
    for j in set(p):
        out /= factorial(p.count(j))
    return out


assert {p: coefficient(p) for p in partitions(3)} == {
    (1, 1, 1): F(1, 6), (1, 2): F(3, 2), (3,): F(4, 3)}
assert {p: coefficient(p) for p in partitions(4)} == {
    (1, 1, 1, 1): F(1, 24), (1, 1, 2): F(3, 4),
    (1, 3): F(4, 3), (2, 2): F(9, 8), (4,): F(7, 4)}
assert F(3) - F(3, 2) - F(1, 6) == F(4, 3)
# The two angular-transgression powers. If a term can grow at infinity,
# multiplying by its Gaussian-scale factor t^(2h) still makes it vanish.
for base, p, expected in [(1, 3, [-17, -11, -5, 1]),
                          (3, 4, [-21, -15, -9, -3, 3])]:
    exponents = [base - 6*(p-h) for h in range(p+1)]
    assert exponents == expected
    for h, e in enumerate(exponents):
        if e >= -1:
            assert 2*h-e-1 > 0
        elif h:
            assert 2*h > 0
# Relative centre metric weights and the eliminated centre Gram matrix.
assert F(2*1, 2+1) == F(2, 3)
assert F(2*2, 2+2) == 1
assert 2*2 - 1*1 == 3
print("D441 exact partition, reduced-centre and angular tail power checks passed")
