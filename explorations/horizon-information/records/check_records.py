"""Reproduce the D154 blind pressure and D155 finite-budget calculations."""
from fractions import Fraction as F

import mpmath as mp
import sympy as sp


def exact_identities():
    t, u, h = sp.symbols('t u h', positive=True)
    p = sp.Function('p')
    # Leibniz rule for a(t) = int_t^(t+h) (t+h-v) p(v) dv.
    v = sp.Symbol('v')
    a = sp.Integral((t+h-v)*p(v), (v, t, t+h))
    assert sp.simplify(sp.diff(a, t) - sp.Integral(p(v), (v, t, t+h)) + h*p(t)) == 0
    for x, offset in [(u, 0), (u+h, h)]:
        long_half = (2*h-x)/h**2
        short_half = (h-(x-offset))/h**2
        assert sp.simplify(long_half-short_half-(1/h if offset == 0 else 0)) == 0
    b = sp.Function('b')(u)
    axes = [sp.exp(b), sp.exp(-b)]
    ricci = -sum(sp.diff(y, u, 2)/y for y in axes)
    assert sp.simplify(ricci + 2*sp.diff(b, u)**2) == 0
    # Exact rank of nine flat null projections modulo the metric.
    e = [sp.eye(3).col(i) for i in range(3)]
    directions = e + [-a for a in e] + [
        (e[i]+e[j])/sp.sqrt(2) for i in range(3) for j in range(i)]
    rows = [[2*x, 2*y, 2*z, x*x, y*y, z*z, 2*x*y, 2*x*z, 2*y*z]
            for x, y, z in directions]
    assert sp.Matrix(rows).rank() == 9
    print('Flow derivative, two lengths, optical curvature and nine directions checked')

def pressure():
    # Dimensionless u=t/L. Find the root twice, then integrate the actual records.
    mp.mp.dps = 50
    z = mp.findroot(lambda x: mp.exp(x)-1-x, 2+7.5j)
    y = mp.findroot(lambda x: x*mp.cot(x)-1-mp.log(x/mp.sin(x)),
                    (2*mp.pi + mp.mpf('.01'), 5*mp.pi/2),
                    solver='bisect', maxsteps=210)
    assert abs(z - (mp.log(y/mp.sin(y)) + 1j*y)) < mp.mpf('1e-42')
    def ramp(t, h):
        return 2*mp.quad(lambda u: (1-u)*mp.exp(z*(t+h*u)), [0, 1])
    worst = max(abs(ramp(mp.mpf(j)/8, 1)) for j in range(-8, 9))
    assert worst < mp.mpf('1e-40')
    assert abs(ramp(0, 2) - mp.mpf('0.5')) < mp.mpf('1e-42')
    print('z', mp.nstr(z, 13), 'max sampled unit-ramp residual', mp.nstr(worst, 4))
    print('Double length at zero', mp.nstr(ramp(0, 2).real, 12))


def budget():
    m, bits = 100, 10
    n = 2*m*m
    allowance = F('0.00956') - F('0.002') - F(1, 2**(bits+1))
    assert allowance > 0 and allowance**2 > F(1, 2*m*m)
    assert (n*(2**bits-1)).bit_length() == 25
    print(n, 'readings, 25-bit accumulator, error below 0.00956')


if __name__ == '__main__':
    exact_identities()
    pressure()
    budget()
