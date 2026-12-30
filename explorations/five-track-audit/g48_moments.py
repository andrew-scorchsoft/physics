"""Independent G48 checks. Pure Python rational arithmetic, no Bessel library."""

from fractions import Fraction as F
from math import factorial, comb
from decimal import Decimal, localcontext


def disp(x):
    with localcontext() as ctx:
        ctx.prec = 20
        return f"{Decimal(x.numerator) / Decimal(x.denominator):.16E}"


G = F(5, 264)
p = F(6, 11)
cs = (F(7, 18) - p / 9, F(1, 3) - p / 12, F(1, 4) - p / 16, F(1, 6), F(0), F(0))
gs = ((3 - 8 * p) / 72, (4 - 4 * p) / 96, 0, 0, 0, 0)
assert cs == (F(65, 198), F(19, 66), F(19, 88), F(1, 6), 0, 0) and gs == (
    -G,
    G,
    0,
    0,
    0,
    0,
)
print("channels", list(zip(cs, gs)))


# Monomial basis: shifted Legendre from binomial expansion of Rodrigues
def coeff(K):
    a = [0] * (K + 1)
    for j in range(1, K + 1):
        for i in range(j + 1):
            a[i] += (
                (-1) ** (i + 1)
                * (2 * j + 1)
                * j
                * (j + 1)
                * comb(j, i)
                * comb(j + i, i)
            )
    return a


def moment(a, n):
    return sum(F(v, i + n + 1) for i, v in enumerate(a))


# At any real q<=2, the J0 Taylor terms decrease beyond N>=R.
# The integrated first omitted term majorises the truncation error since |p|<=S.
def residual(ms, S, R, q, N):
    x = -((F(q) * R / 2) ** 2)
    s = (
        4 * G / R**2 * sum(ms[n] * x**n / factorial(n) ** 2 for n in range(len(ms)))
        + G * q**2
    )
    err = 4 * G * S / R**2 * abs(x) ** (N + 1) / (factorial(N + 1) ** 2 * (N + 2))
    return s, err


# log R = 2*atanh((R-1)/(R+1)), geometric positive tail
def bounds_log(R, N=420):
    x = F(R - 1, R + 1)
    lo = 2 * sum(x ** (2 * n + 1) / (2 * n + 1) for n in range(N))
    return (lo, lo + 2 * x ** (2 * N + 1) / ((2 * N + 1) * (1 - x * x)))


N = 240
data = [
    (12, 4, "9.86405180106e-12", "5.54332660522e-12"),
    (20, 6, "3.40083854809e-19", "1.49028470234e-19"),
    (32, 10, "1.59872716892e-27", "3.61863272445e-28"),
    (80, 24, "2.85379528811e-66", "8.20006049177e-68"),
]
for K, R, b, ref in data:
    a = coeff(K)
    ms = [moment(a, n) for n in range(N + 1)]
    assert ms[: K + 1] == [int(i == 1) for i in range(K + 1)]
    S = sum((2 * j + 1) * j * (j + 1) for j in range(K + 1))
    assert S == K * (K + 1) ** 2 * (K + 2) // 2 == -a[0]
    A = 8 * G * S / R**4
    lo, hi = bounds_log(R)
    margin = (75 - hi) / 4 - A
    assert margin > 0 and hi - lo < F("1e-30")
    j = K + 1
    term = lambda j: F(j * (j + 1) * R ** (2 * j), factorial(2 * j))
    ratio = term(j + 1) / term(j)
    assert ratio < 1
    bound = 4 * G / R**2 * term(j) / (1 - ratio)
    assert abs(bound / F(b) - 1) < F("5e-12")
    if K == 32:
        assert A == F(1122, 125) and bound < F("1.599e-27")
    if K == 80:
        assert margin > F("8.12") and bound < F("2.854e-66")
    print(
        K,
        R,
        "exact moment count",
        K + 1,
        "S",
        S,
        "max",
        A,
        "margin lower",
        disp(margin),
        "tail",
        disp(bound),
    )
    pairs = [(F(2), ref)]
    if K == 32:
        pairs.extend([(F(1, 2), "2.61984656682e-67"), (F(1), "1.47241632047e-47")])
    for q, t in pairs:
        value, e = residual(ms, S, R, q, N)
        assert e < F("1e-190") and abs(value) + e < bound
        assert (abs(abs(value) - F(t)) + e) / F(t) < F("5e-12")
        print(
            " q", q, "signed residual (+g)", disp(value), "abs truncation <=", disp(e)
        )
print("PASS")
