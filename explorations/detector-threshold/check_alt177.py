"""D177. Rational one-disk bound and separate rotation checks for ALT177.md."""
from fractions import Fraction as F
from math import comb, cos, factorial, fsum, isclose, pi, sin, sqrt

C = F('1.01')**2


def time_moment(j):
    """Integral of s^(2j) times the squared time contrast."""
    def beta(p):
        value = F(2, 2*j+3)
        for i in range(1, p+1):
            value *= F(2*i, 2*i+2*j+3)
        return value
    return beta(74) - 2*beta(87) + beta(100)


def slack(j, k):
    """Integrate 2 F(u) u^j (1-delta) (delta-u)^k over 0 <= u <= delta <= 1."""
    def beta(m):
        return F(factorial(j)*factorial(m), factorial(j+m+1))
    return (2*beta(k+2) - beta(k+4))/((k+1)*(k+2))


def moment(j, k):
    """Weighted integral of A^(2j) r^k without pi, including both signs of u."""
    return sum(comb(2*j, i)*comb(k, b)*5**(k-b)*2**b
               * slack(2*j-i, k)*time_moment((i+b)//2)
               for i in range(2*j+1) for b in range(k+1) if (i+b) % 2 == 0)


def fourth(c2, q2, a2, m2, m4):
    return (c2**2 + (2*c2+4*q2)*a2 + a2**2
            + (4*c2-2*q2+2*a2)*m2 + m4)


def rotation_check():
    # An independent Cartesian average over a square and a disk, at two signs.
    # Gauss on square coordinates and squared radius, trapezoid in disk angle.
    nodes = [(0, 4/9), (sqrt(.15), 5/18), (-sqrt(.15), 5/18)]
    for a, r, c in [(1.3, .07, (.3, -.8, .2)), (-.4, 3.1, (0, .6, .8)),
                    (.25, .8, (1.01, 0, 0))]:
        for phi in [0, .27, 1.2]:
            def sample(sign, x, y, unit, theta):
                v = x*cos(phi) - y*sin(phi) + sqrt(r*unit)*cos(theta)
                w = x*sin(phi) + y*cos(phi) + sqrt(r*unit)*sin(theta)
                return ((c[0]+sign*a)**2 + (c[1]+v)**2 + (c[2]+w)**2)**2
            direct = fsum(wx*wy*sample(sign, x, y, unit, i*pi/4)/32
                          for sign in [-1, 1] for x, wx in nodes for y, wy in nodes
                          for unit in [.5-.5/sqrt(3), .5+.5/sqrt(3)] for i in range(8))
            expected = fourth(sum(t*t for t in c), c[0]**2, a*a,
                              1/6+r/2, 7/180+r/3+r*r/3)
            assert isclose(direct, expected, rel_tol=1e-13)


def verify():
    assert F(74, 75)**74/75 < F('.071')**2
    assert F('4.07')**2 > F('16.5')
    assert F('.071')*(F('4.07')+F('1.01'))**2 < 2
    t, x, y = moment(0, 1), moment(1, 1), moment(2, 1)
    v, w, z = moment(0, 2), moment(1, 2), moment(0, 3)
    limit = F('.000666')
    for q2 in (0, C):
        total = (C**2*t + (2*C+4*q2)*x + y
                 + (4*C-2*q2)*(t/6+v/2) + 2*(x/6+w/2)
                 + 7*t/180 + v/3 + z/3)
        assert F(22, 7)*total < limit
        print('Squared projection', float(q2), 'integral bound', pi*float(total))
    for size, excess in [(10**6, F('.00914')), (10**9, F('.267'))]:
        d = size * F('.001')**2 * 2*limit / (4*F('.998'))
        # e^(-d) is at least its Taylor polynomial through degree 5.
        lower = sum((-d)**i/factorial(i) for i in range(6))
        assert 1-lower < 4*excess**2
        print(size, 'pairs, equal-prior success below', float(F(1, 2)+excess))


if __name__ == '__main__':
    rotation_check()
    verify()
