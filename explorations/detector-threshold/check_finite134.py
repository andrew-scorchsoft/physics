"""Rational checks for FINITE134. No quadrature, RNG or inverse draws."""
from fractions import Fraction as Q
from math import comb, factorial, sqrt


def moment(power, j=0):
    # Integral of s^(2j) F^2, F=s(1-s^2)^power/4, on [-1,1].
    value = Q(1, 8*(2*j+3))
    for k in range(1, 2*power+1):
        value *= Q(2*k, 2*k+2*j+3)
    expanded = sum(Q((-1)**k * comb(2*power, k), 8*(2*k+2*j+3))
                   for k in range(2*power+1))
    assert value == expanded
    return value


def cosh_bounds(square):
    """Enclose cosh(sqrt(square)) for nonnegative rational square."""
    assert 0 <= square <= 9
    lo = sum(square**k/factorial(2*k) for k in range(13))
    first = square**13/factorial(26)
    return lo, lo + first/(1-square/(27*28))


def check():
    z2, z4 = Q(25, 12), Q(125, 16)
    e, u, B = Q(41, 50), Q(9, 25), Q(66, 25)
    tmin = e - Q(68, 25)/12
    K0, K2lo, K2hi = 8/B, (1/e+e)/(B*u), (1/tmin+e)/(B*u)
    K = Q(76, 25)
    assert K2lo < K2hi < K0 < K
    A = Q(6, 5)
    for power in [37, 50]:
        m0, m2, m4 = [moment(power, j) for j in range(3)]
        y2, y4 = Q(1, 3)+m2/m0, Q(1, 5)+2*m2/m0+m4/m0
        assert m2/m0 == Q(3, 4*power+5)
        def diag(d2, other2, other4):
            assert 6*z2 > 2*other2
            return 800*m0*(z4 + 6*z2*d2 + d2**2
                           - 2*(z2+d2)*other2 + other4)
        bounds = [diag(1, z2, z4), diag(e, y2, y4)]
        assert max(bounds) < (Q(1149, 1000) if power == 37 else Q(737, 1000)) < A
        v = Q(1, 2*power+1)
        peak2 = v*(1-v)**(2*power)/16
        assert 49**2 * peak2 < (Q(861, 1000) if power == 37 else Q(3, 4))**2
        print('power, duration squared, x and y norm square ceilings:',
              power, m2/m0, *map(float, bounds))
    assert Q(3, 153)-Q(3, 205) > Q(4, 1000)

    assert cosh_bounds(A*A)[1] < 2
    def tail2(x):
        return x**22 / factorial(22) / (1 - x*x/(23*24))
    separate = K*K * 4 * tail2(A)
    joint = K*K * tail2(2*A)
    assert separate < Q(14, 10**10)**2 and joint < Q(14, 10**7)**2
    print('degree 20 contrast errors, per-copy and combined:',
          sqrt(separate), sqrt(joint))

    # An upper bound on the exact x row for p=37. Arguments of the
    # second cosh contain sqrt(q_i*q_j), so evaluate from their squares.
    c = 800*moment(37)
    a, b = c*2*(z4-z2*z2), c*4*z2
    terms = [(0, -2/B), (Q(1, 2), 4/B), (1, -2/B)]
    norm2 = 0
    for i, wi in terms:
        for j, wj in terms:
            upper = int(wi*wj > 0)
            k = (cosh_bounds((a+c*i*j)**2)[upper]
                 * cosh_bounds(b*b*i*j)[upper])
            norm2 += wi*wj*k*k
    assert 0 < norm2 < Q(114, 1000)**2
    # Euler's number enclosed using a geometric series beyond degree 9.
    exp1 = sum(Q(1, factorial(k)) for k in range(10)) + Q(11, 10*factorial(10))
    assert 1-4/exp1**2 < Q(46, 100)
    denom = Q(114, 1000)*Q(46, 100)
    h = Q(2, 1000)
    eta = h*denom/(4*(K2lo+(1+h)*K0))
    assert exp1**5 < 200
    pairs = 10/eta**2  # 2 log(200) > 10
    assert pairs > 390_000_000_000
    print('signed L2 norm bound, denominator bound, pairs per setting >',
          sqrt(norm2), float(denom), int(pairs))

    # Positivity obstruction from F_37 times 128, using interior coordinates.
    s, z = Q(-23, 200), Q(1247, 500)
    axial = Q(5, 3)*s
    assert all((Q(5, 2)+s*sign)**2 > (Q(3, 2)+axial*sign)**2
               + (z-Q(1, 2))**2 for sign in (-1, 1))
    threshold = -32*s*(1-s*s)**37*4*(z+1)**2
    assert Q(549, 5) < threshold < 110
    assert Q(2**660, 110**2) > 395*10**192
    print('X lower bound, integer schedule density floor:',
          float(threshold), float(Q(2**660, 110**2)))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    check()
