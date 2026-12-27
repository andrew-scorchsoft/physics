"""Certify FINITE.md with python-flint 0.9.0. No detector samples are used."""
from functools import lru_cache
from math import isqrt

from flint import acb, arb, ctx

ctx.prec = 96
pi = arb.pi()
kappa = 170737 * arb(6).sqrt() / (8 * 79403)
lo, hi = arb('1.259323971').lower(), arb('1.259323973').upper()
m_lo, m_hi = arb('5.23'), arb('5.46')


def integral(b, n=2):
    """Integral of phi(d)^n exp(-b*d). Both omitted tails use phi(q)."""
    q = arb(2)**-24
    assert b >= 0

    def f(d, analytic):
        u = (d * (1-d)).log(analytic=analytic)
        return (-n*u*u - b*d).exp()

    val = acb.integral(f, q, 1-q, rel_tol=arb('1e-9'), abs_tol=arb('1e-105'))
    tail = 2*q*(-n*q.log()**2).exp()
    out = val.real + arb(0, tail.upper())
    assert val.imag.contains(0) and out > 0
    return out


transverse = integral(arb(0), 4)


def prefactor(lam, m):
    return m*transverse*(lam**3/(4*pi)).sqrt().sqrt()/(kappa*lam**4)


def cost(x, lam, m):
    i = integral(5*lam*x/2)*integral(3*lam*x/2)
    return 9*x.log()/4 - (prefactor(lam, m)*i).log()


@lru_cache(None)
def endpoint(x, upper):
    # x is an exact dyadic. Use the same upper mass on both sides of a gap.
    return cost(arb(x), hi if upper else lo, m_hi)


def cover(left, right, target, depth=0):
    """Increasing concave H bounds every x in [left,right] at once."""
    h = endpoint(left, False)
    assert h > 0
    y = (arb(right) + h/(4*hi)).lower()
    bound = cost(y, lo, m_hi) - endpoint(right, True)
    if bound > target:
        return 1
    assert depth < 24
    mid = (left+right)/2
    return (cover(left, mid, target, depth+1)
            + cover(mid, right, target, depth+1))


def hull_bound(n=256):
    """Lower Darboux sum on half the hull in units of 1/n. Use pi > 3.14."""
    def distance(x):
        return max(0, abs(x)-n//2)

    total = 0
    for i in range(-n, 2*n):
        a = max(distance(i), distance(i+1))
        b = distance(4*n-i)
        total += 100*n*n*(5*n-a-b)  # transverse unit square
        for j in range(1, 2*n+1):
            length = 5*n - isqrt(a*a+j*j) - isqrt(b*b+j*j) - 2
            total += (400*n + 314*(2*j-1))*max(0, length)
    assert 2*total > 80*100*n**4
    return arb(2*total)/(100*n**4)


def thresholds():
    assert 9/(16*hi) > arb('0.4')
    assert 4*lo - arb(9)/4 - 2*hi > 0
    for L, edge, points in ((1, '7.43', '2.43e5'), (5, '7.92', '4.91e9'),
                            (10, '8.13', '3.49e11'), (20, '8.33', '2.46e13'),
                            (100, '8.81', '4.81e17')):
        for x in (arb('0.4'), arb(edge)):
            upper = 4*hi*x - cost(x, lo, m_hi) - (L*x).log()
            assert upper < -1
        rho = L**6*x**4
        assert 80*rho > arb(points)
        if L == 10:
            assert rho > arb('4.36e9') and rho*4**4*pi/24 > arb('1.46e11')
        print('L >=', L, 'X >', edge, 'hull mean >', points)


def example():
    # At T=100 evaluate Y and bracket the larger root of log P=0.
    t = arb(100).log()
    xl, xu = (t/(4*hi)).lower(), (t/(4*lo)).upper()
    yl = xl + cost(xl, lo, m_hi)/(4*hi)
    yu = xu + cost(xu, hi, m_lo)/(4*lo)
    assert yl > arb('4.919') and yu < arb('4.928')
    left, right = arb('8.479'), arb('8.493')
    assert 4*hi*left - cost(left, lo, m_hi) < t
    assert 4*lo*right - cost(right, hi, m_lo) > t
    print('T=100: 4.919 < Y < 4.928, 8.479 < implicit root < 8.493')


def main():
    if not __debug__:
        raise RuntimeError('Run without -O to enable certificate checks.')
    assert prefactor(hi, m_lo) > arb('0.0002310')
    assert prefactor(lo, m_hi) < arb('0.0002412')
    print('K between 0.0002310 and 0.0002412')
    assert arb(2).log()/(4*hi) > arb(1)/8
    assert arb(1)/8 + endpoint(0.125, False)/(4*hi) - 1/(4*lo) > 1
    for a, b, e, decades in ((0.125, 5, 10, 10), (5, 512, 2, 1120),
                             (512, 1750, 1, 3828)):
        assert 4*lo*b > decades*arb(10).log()
        print('Gap >', e, 'through x =', b, 'panels', cover(a, b, e))
    print('Hull volume lower sum', hull_bound().str(9))
    thresholds()
    example()


if __name__ == '__main__':
    main()
