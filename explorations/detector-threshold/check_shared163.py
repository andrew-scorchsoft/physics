"""Rational bounds for SHARED163 and SIGN163. Run with Python 3."""
from fractions import Fraction as F
from math import factorial


def check():
    e, root, radius = F(1, 10**16), F(1, 10**8), F(1, 10**180)
    assert root**2 == e
    assert 81 * F(74, 75)**74 / 75 < F(64, 100)**2
    # exp(3) < 25 and exp(4) > 36, so both slope exponents lie in (3,4).
    assert F(11, 4)**3 < 25 and F(8, 3)**4 > 36
    dz = F(3, 5)
    lo, hi = F(49638, 10000), F(49639, 10000)
    assert lo**2 < (5 - e)**2 - dz**2 < hi**2
    for b in (F(1, 6), F(1, 5)):
        scale = 1 + b*b
        assert F(49, 10)**2 * scale < (lo + b*dz)**2
        assert (hi + b*dz)**2 < F(4999, 1000)**2 * scale
        assert 0 < b*lo - dz < b*hi - dz < F(2, 5)
        assert (1 + b)**2 * F(25, 4) < 9*scale
    assert (5-e/5)**2 - (5-4*e/5)**2 - e/100 > 5*e
    assert 25 - (5-6*e/5)**2 < 16*e
    assert 4*(16*e)**2 / 24 < F(1, 10**29)
    assert F(80000, 79403)**2 + F(-893010, 79403) < 0
    assert 2*(F(1, 5)-e)*(dz-e)/5 > F(4, 100)
    assert F(63, 64)**37 * (1-F(99, 100)**13) > F(6, 100)
    mean = F(4, 100)*F(5, 100)*F(29, 100)*F(1, 100)*F(6, 100)
    assert mean - 20*root - 400*e > F(1, 10**7)
    # Independent exact integral over the full comparison density.
    def moment(p):
        # Integral from -1 to 1 of s^2 (1-s^2)^p by integration by parts.
        m = F(2, 3)
        for k in range(1, p+1):
            m *= F(2*k, 2*k+3)
        return F(3, 10)*m*(1-F(4, 25)*F(3, 2*p+5))
    full = F(4, 100)*(moment(37)-moment(50))
    assert full > mean
    volume = (e/10)**6 * root / 25
    assert volume == F(4, 10**112)
    assert 4*(1+2*radius)**4 < 5
    assert 4*((1+2*radius)**4-(1-2*radius)**4) < 100*radius
    assert F(5, 202)*F(202, 201)**2 < F(1, 30)
    tail = F((10000+201**2)*5**201, factorial(201))*F(30, 29)
    assert 50000*100*radius + tail < F(1, 10**172)
    gap = (volume * e**2 * F(5, 10**8) - F(4*576, 10**172))/10000
    assert gap > F(1, 10**155)
    print("Comparison mean lower bounds (interval, full)", float(mean), float(full))
    print("Bounded statistic gap per unit amplitude exceeds 1e-155")


if __name__ == "__main__":
    check()
