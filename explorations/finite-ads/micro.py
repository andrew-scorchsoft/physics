"""Finite checks for MICRO.md. Run with Python 3.10+ and mpmath."""
from fractions import Fraction
from math import comb, factorial

import mpmath as mp


def labels(m):
    return [tuple(i for i in range(2**m) if i.bit_count() % 2 == j)
            for j in (0, 1)]


def moments(m, left, right):
    n = 2**(m - 1)
    assert len(left) == len(right) == n
    assert 0 in left and 0 not in right  # unrestricted negative control
    for k in range(m + 1):
        gap = sum(i**k for i in left) - sum(i**k for i in right)
        assert gap == (0 if k < m else (-1)**m * factorial(m) * 2**(m*(m-1)//2))
    assert sum(left) - sum(range(n)) == n*n//2


def phase_gap(m, r):
    return (mp.sqrt(3)/2)**(m-r) * mp.fprod(
        mp.sin(mp.pi/(3*2**k)) for k in range(1, r + 1))


def level_sum(levels, angle):
    return mp.fsum(mp.expj(i*angle) for i in levels) / len(levels)


def binomial_errors(n, p, q):
    # Prioritise the lower-probability alternative on a tie.
    assert p > q
    cutoff = int(mp.floor(n*(p + q)/2))
    def mass(i, t):
        return comb(n, i) * t**i * (1-t)**(n-i)
    return (mp.fsum(mass(i, p) for i in range(cutoff + 1)),
            mp.fsum(mass(i, q) for i in range(cutoff + 1, n + 1)))


def sweep(precision):
    with mp.workdps(precision):
        worst, tails = 0, 0
        for m in range(2, 9):
            left, right = labels(m)
            moments(m, left, right)
            for r in range(m+1):
                band = 2*mp.pi/(3*2**r)
                b = phase_gap(m, r)
                for fraction in (mp.mpf('1e-5'), mp.mpf('.6'), 1):
                    t = band*fraction
                    a, c = level_sum(left, t), level_sum(right, t)
                    gap = abs(a-c)/2
                    analytic = mp.fprod(abs(mp.sin(2**j*t/2)) for j in range(m))
                    # Smallest sampled gap is about 2e-51. Check relative error.
                    assert abs(gap/analytic-1) < mp.mpf('1e-25')
                    assert gap <= mp.sqrt(mp.mpf(5)/3)*b
                    if fraction == 1:
                        assert abs(gap/b-1) < mp.mpf('1e-20')
                    midpoint = abs((a+c)/2)
                    assert 1-midpoint**2 >= min(1, (2**m*t)**2)/80
                    # Check both the optimal mean gap and near-deterministic signs.
                    for phi in (-mp.arg(a-c), 0, -(2**m-1)*t/2):
                        for visibility in (mp.mpf('.6'), 1):
                            v = visibility*mp.expj(phi)
                            p, q = ((1+mp.re(v*x))/2 for x in (a, c))
                            h2 = ((mp.sqrt(p)-mp.sqrt(q))**2
                                  + (mp.sqrt(1-p)-mp.sqrt(1-q))**2)/2
                            ratio = h2/(visibility*b)**2
                            assert ratio <= mp.mpf(400)/3
                            worst = max(worst, ratio)
                    if fraction == 1 and r <= 1:
                        v = mp.expj(-mp.arg(a-c))
                        p, q = ((1+mp.re(v*x))/2 for x in (a, c))
                        n = int(mp.ceil(3/b**2))
                        assert max(binomial_errors(n, p, q)) < mp.mpf(1)/3
                        tails += 1
        print(f"{precision} digits: {tails} binomial checks, "
              f"largest sampled Hellinger ratio {mp.nstr(worst, 10)}")
        return worst


if __name__ == '__main__':
    for i in range(101):
        x = Fraction(i, 100)
        lhs = Fraction(3, 4)*(Fraction(3, 2)+x) - x*(Fraction(3, 2)+4*x*(1-x))
        assert lhs == (4*x+2)*(x-Fraction(3, 4))**2
    low, high = sweep(85), sweep(120)
    assert abs(low-high) < 1e-18
    print("Moment identities, level sums, two precisions and error bounds passed.")
