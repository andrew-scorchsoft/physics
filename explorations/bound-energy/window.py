"""D249 conditional finite-time example. No observations fitted."""
from math import pi, exp, sqrt
from scipy.integrate import quad
from scipy.special import j1, y1, jvp, yvp


def bound(C, s, alpha, m, cycles, speed):
    a = 1-3*C
    b = C*m*m
    # q is displacement / R and v is surface speed / c.
    T = 2*cycles/s
    Kflat = lambda x: 3/(8*pi*x*x)*(1-1/x+(1+1/x)*exp(-2*x))
    w = 4*pi*alpha*C
    kappa2 = (w/1.5)*(13.5/pi)*b**3*(3*(3*s*s+(1-3*s*s)*(3*b+b*b)/6))**2/(a*m*m)
    eps = min(1., kappa2*T*T)
    print('C, s, alpha, mR, b, radius/R', C, s, alpha, m, b, 1/b)
    print('surface log range', w*Kflat(m), w*Kflat(m*sqrt(a)))
    print('kappa^2 ceiling, time, fraction, rest fraction', kappa2, T, eps, eps*.75*speed**2)
    print('ratio to free mechanical energy for first line from leading point formula',
          alpha*216/pi**2*C*b**3*cycles**2)
    print('quarter power-transfer time floor in cycles (sin²=1/4)',
          pi/6/sqrt(kappa2)*s/2)
    assert 3*alpha*C/s**2*((1-3*s**2)**2/pi**2+3*s**4) < 1


def threshold():
    for r in [1., 30., 1e4]:
        z = sqrt(8*.1*r)
        # derivative of sqrt(r) H^(1)_1(sqrt(8 b r))
        h = complex(j1(z), y1(z))
        hp = complex(jvp(1, z), yvp(1, z))
        flux = (h.conjugate()*(h+z*hp)/2).imag
        assert abs(flux-1/pi) < 1e-12
    print('threshold Wronskian Im(u* uprime)', flux)


if __name__ == '__main__':
    threshold()
    bound(1e-5, .05, 1e-6, pi*.05, 8, 1e-5)
    C = 1e-5
    v = 1-2*C
    J = lambda a: quad(lambda k: 1/(v+k*k)**2, sqrt(2*C*a), sqrt(2*C))[0]
    for r in (10, 100, 1000):
        print('turning radius', r, 'fraction of high-band limit', J(1-1/r)/J(0))
