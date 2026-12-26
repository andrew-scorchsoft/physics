"""D06. Check strict signs for the limiting family by integer intervals only.

No floating point enters the decisions. See LOWER.md for the argument turning
these strict inequalities into existence for smooth, stable scalar profiles.
"""
from fractions import Fraction
from math import comb

SCALE = 10**32


class I:
    def __init__(self, x, hi=None):
        if hi is None:
            x = Fraction(x)*SCALE
            self.lo, self.hi = x//1, -(-x//1)
        else:
            assert isinstance(x, int) and isinstance(hi, int) and x <= hi
            self.lo, self.hi = x, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, b):
        b = box(b)
        return I(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        b = box(b)
        p = [a*c for a in (self.lo, self.hi) for c in (b.lo, b.hi)]
        return I(min(p)//SCALE, -(-max(p)//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = box(b)
        assert b.lo > 0
        return self * I(SCALE**2//b.hi, -(-SCALE**2//b.lo))

    def __rtruediv__(self, a):
        return box(a)/self

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        val = I(1)
        for _ in range(n):
            val *= self
        return val

    def __repr__(self):
        return f'[{self.lo/SCALE:.12g}, {self.hi/SCALE:.12g}]'


def box(a):
    return a if isinstance(a, I) else I(a)


def cube_root(x):
    # Find floor of the scaled cube root at each end by integer bisection.
    def floor_root(v):
        n = v*SCALE**2
        a, b = 0, 4*SCALE
        assert 0 <= n < b**3
        while b-a > 1:
            mid = (a+b)//2
            if mid**3 <= n:
                a = mid
            else:
                b = mid
        return a
    return I(floor_root(x.lo), floor_root(x.hi)+1)


def exp_neg(t):
    assert 0 <= t.lo <= t.hi <= 3*SCALE
    a = I(1)
    for j in range(50, 0, -1):
        a = 1+a*t/j
    # From term 51, successive ratios are below 1/2.
    return 1/(a + I(0, (2*3**51*SCALE)//factorial51+1))


factorial51 = 1
for j in range(1, 52):
    factorial51 *= j


def series(x, kind):
    # -log(1-x), S(x), or the mock time. For the last, multiply the
    # geometric series by the binomial series of (1+4x^2/5)^(-2/3).
    assert 0 < x.lo <= x.hi < SCALE
    n = 480
    coeff = term = power = I(1)
    total = I(0)
    for j in range(n):
        if kind == 'mock' and j and j % 2 == 0:
            l = j//2
            term = -term*4*(3*l-1)/(15*l)
            coeff += term
        total += power*coeff/(j+1 if kind == 'log' else 3*j+1)
        power *= x
    # All coefficients have absolute value <= sum_j (4/5)^j = 5.
    err = (5*power/(1-x)).hi
    return (total + I(-err, err))*(x if kind == 'log' else cube_root(x))


def prefix(Y, d, m):
    # Integral of r^m/f(r) on [0,1]. Expand in Y*r^3*(1-3*d*r/4).
    a, total, power = -3*d/4, I(0), I(1)
    for n in range(32):
        poly = I(0)
        for j in range(n, -1, -1):
            poly = poly*a + I(comb(n, j))/(3*n+j+m+1)
        total += power*poly
        power *= Y
    return total + I(0, (power/(1-Y)).hi)


def bounds(Y, J, D):
    K = 1-D
    f = 1-(1-3*D/4)*Y
    y = Y+J*f/K
    margin = D-3*K*K*Y*(1-1/J)/(2*f)
    return y, margin


def times(Y, J, D, readings):
    K = 1-D
    y, _ = bounds(Y, J, D)
    sc = 3*Y*prefix(Y, D, 2)
    tc = cube_root(Y)*prefix(Y, D, 0)
    start = series(Y/y, 'S')
    out = []
    for s, target in readings:
        assert sc.hi < s.lo
        end = 1-(1-Y/y)*exp_neg(K*(s-sc))
        out.append(tc + (series(end, 'S')-start)/(K*cube_root(y)**2)-target)
    return out


def verify(d, b, j, high):
    D = I(d)
    YS = [I(b)+sign*I('1e-7') for sign in (-1, 1)]
    JS = [I(j)+sign*I('3e-7') for sign in (-1, 1)]
    readings = [(series(x, 'log'), series(x, 'mock')) for x in [I('.3'), I('.93')]]
    Y, J = I(YS[0].lo, YS[1].hi), I(JS[0].lo, JS[1].hi)
    y, margin = bounds(Y, J, D)
    area = 1/cube_root(y)**2
    print('area', area, 'stability margin', margin)
    assert margin.lo > I('.000002').hi
    if high:
        assert area.lo > I('.747664').hi
    else:
        assert I('.642822').hi < area.lo and area.hi < I('.642823').lo
    assert y.hi < 8*Y.lo
    # A third target at X=.7 separates the two widely spaced examples.
    third, = times(Y, J, D, [(series(I('.7'), 'log'), I(0))])
    lo, hi = ('1.1098', '1.1099') if not high else ('1.0978', '1.0979')
    print('third half-duration', third)
    assert I(lo).hi < third.lo and third.hi < I(hi).lo
    for i, u in enumerate(YS):
        for j, v in enumerate(JS):
            t, w = times(u, v, D, readings)
            print('corner', i, j, 'time errors', t, w)
            assert ((2*i-1)*t).lo > I('1e-9').hi
            assert ((1-2*j)*w).lo > I('1e-9').hi


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    verify('.1066', '.21795121144713', '1.48499142079679', True)
    verify('.4', '.25818822331262', '1.23189507501950', False)
