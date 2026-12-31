"""Independent normalisation and collar checks for GRADE-REF.md."""
from math import exp, gamma, inf
from scipy.integrate import quad
import sympy as s


def weight(v):
    q = v*(1-v)
    return exp(4-1/q) if q > 0 else 0


norm = quad(weight, 0, 1, epsabs=1e-13)[0]


def f(v):
    q = v*(1-v)
    if q <= 1/750:
        return 0.0  # below working precision in this integral
    return weight(v)*((1-2*v)**2*(1-2*q)-2*q*q)/(840*norm*q**6)


def direct(n):
    # Integrate the unnormalised saturated r,H law directly, no Beta change.
    def integral(r):
        if r == 0:
            return 0
        inner = quad(lambda h: h*h*exp(-r*h)*f(r/(r+h)), 0, inf,
                     epsabs=1e-11, epsrel=1e-10)[0]
        return r**(8+2*n)*exp(-r*r)*inner
    return quad(integral, 0, 12, epsabs=1e-10, epsrel=1e-10)[0]/gamma(n+2)


def exact(n):
    v = s.Symbol('v')
    poly = s.diff(v**n, v, 2)
    assert not poly.has(v)
    return s.factorial(n+5)*poly/(1680*s.factorial(n+1))


def collar():
    # Start with H,Z as coordinates. The H exponent after using r=Z/H
    # is -D-1. One power comes from the differential dr.
    b,d,n,c,tau = s.symbols('b d n c tau')
    q = 2*tau + (b+d)/2 + 12 + 2*n + 2*c
    D = -1+(b-d)/2
    assert s.expand(2+d/2-(1+b/2)-1+D+1)==0
    assert s.expand(q+D-3-2*n-(b+8+2*tau+2*c))==0
    # No Yukawa example: four h-independent mu^2 lambda^2 disks.
    assert (q.subs({tau:-4,b:0,d:0,n:0,c:0}), D.subs({b:0,d:0}))==(4,-1)


if __name__ == '__main__':
    collar()
    for n in range(3):
        val = direct(n)
        assert exact(n) == int(n == 2)
        assert abs(val - float(exact(n))) < 5e-9
        print(n, exact(n), val)
