"""Integer interval certificate for Figure 53. Run with Python 3.10+."""
import csv
from fractions import Fraction
from pathlib import Path

SCALE = 10**24


def check(ok):
    if not ok:
        raise ArithmeticError("interval check failed")


class I:
    """Endpoints are integers in units of 1/SCALE."""
    def __init__(self, value, upper=None):
        if upper is None:
            v = Fraction(value) * SCALE
            check(v.denominator == 1)
            self.l = self.h = v.numerator
        else:
            check(isinstance(value, int) and isinstance(upper, int) and value <= upper)
            self.l, self.h = value, upper

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        return I(self.l + other.l, self.h + other.h)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = (self.l * other.l, self.l * other.h, self.h * other.l, self.h * other.h)
        return I(min(products) // SCALE, -((-max(products)) // SCALE))

    def __truediv__(self, other):
        check(other.l > 0)
        return self * I(SCALE**2 // other.h, -((-SCALE**2) // other.l))

    def __lt__(self, other):
        return self.h < other.l


zero, one = I(0), I(1)


def exp(x):
    # Nonnegative endpoint. After degree 48 the tail is below twice term 49.
    if x.h < 0:
        return one / exp(-x)
    check(0 <= x.l <= x.h <= 3 * SCALE)
    term = total = one
    for n in range(1, 49):
        term = term * x / I(n)
        total = total + term
    return total + I(0, (I(2) * term * x / I(49)).h)


def cube_root(x):
    check(0 <= x.l <= x.h <= 8 * SCALE)
    def lower(y):
        a, b = 0, 2 * SCALE + 1
        while b - a > 1:
            c = (a + b) // 2
            if c**3 <= y * SCALE**2:
                a = c
            else:
                b = c
        return a
    return I(lower(x.l), lower(x.h) + 1)


def primitive(x, mock=False):
    # Coefficients of 1/[(1-v)(1+0.8v^2)^(2/3)] are alternating
    # partial sums in [0,1]. Use a geometric bound on the omitted terms.
    check(0 <= x.l and x < one)
    coeff = term = power = one
    total = zero
    for n in range(480):
        if mock and n and n % 2 == 0:
            j = n // 2
            term = -term * I('.8') * I(3*j-1) / I(3*j)
            coeff = coeff + term
        total = total + power * coeff / I(3*n+1)
        power = power * x
    return cube_root(x) * (total + I(0, (power / (one - x)).h))


def span(A, k, lo, hi):
    # Integrate (A-B exp(-ks))^(-2/3) / 3. The limits are Y/A.
    root = cube_root(A)
    return (primitive(hi) - primitive(lo)) / (k * root * root)


def log_time(lower, upper, remaining):
    a, b = I(lower), I(upper)
    check(exp(-b) < I(remaining) < exp(-a))
    return I(a.l, b.h)


S = I('.24')
s1 = log_time('.35667494393873', '.35667494393874', '.7')
s2 = log_time('2.65926003693277', '2.65926003693278', '.07')
tau1, tau2 = primitive(I('.30'), True), primitive(I('.93'), True)


def early(d0, U):
    if d0.l == 0:
        return primitive(one - exp(-S))
    a, h = U/d0, one-d0
    check(zero < a < S)
    g = one - exp(-a)
    A = g + exp(-a)/h
    end = g + exp(-a)*(one-exp(-h*(S-a)))/h
    return primitive(g) + span(A, h, g/A, end/A)


def certify(row, i, d0, L, U):
    index, p, y = row
    check(int(index) == i)
    p, y = I(p), I(y)
    check(zero < p < I('.11') and one < y < I('2'))
    k = one-p
    K = ((one-I(5)*p/I(3))/k + I(5)*exp(-S)*L/I(3))*exp(L)
    v0, v1, v2 = [one-exp(-k*t)/K for t in [S, s1, s2]]
    check(zero < v0 < v1 < v2 < one)
    early_gap = tau1 - early(d0, U) - span(y, k, v0, v1)
    late_gap = span(y, k, v1, v2) - (tau2-tau1)
    check(I('.0000001') < early_gap and I('.0000001') < late_gap)
    return p, y


def main():
    with Path(__file__).with_name('candidates.csv').open() as fp:
        rows = list(csv.reader(fp))[1:]
    check(len(rows) == 122)
    d0, d1 = I('.087'), I('.0918')
    check(d0 < certify(rows[0], -1, zero, zero, S)[0])
    results = []
    for i in range(60):
        L, U = I(i)/I(10000), I(i+1)/I(10000)
        check(d1 < certify(rows[2*i+1], i, d0, L, U)[0])
        results.append(certify(rows[2*i+2], i, d1, L, U))
    results.append(certify(rows[-1], 60, zero, I('.006'), S))
    for p, y in results:
        cap = I('.7509')
        check(one < y*y*cap*cap*cap)
        check(I('.1014') < p/(one-p))
    print('122 checked comparisons covering 61 bins. Area < 0.7509 and charge ratio > 0.1014.')


if __name__ == '__main__':
    main()
