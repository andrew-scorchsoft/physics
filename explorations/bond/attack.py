"""D274 post-test checks by elliptic integration and displaced poles. OpenAI Codex."""

from math import pi, sin, sqrt

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ellipe, ellipkm1


H = 1.4


def loop(s, r=1., second=False):
    """Transverse square-lattice integral, then the remaining axial momentum."""
    def integrand(x):
        a = s + 4*r*sin(x/2)**2
        if second:
            return 2*ellipe(16/(a+4)**2)/(pi**2*a*(a+8))
        return 2*ellipkm1(a*(a+8)/(a+4)**2)/(pi**2*(a+4))

    points = None
    if second:
        # Resolve the peak of width sqrt(s) near x=0.
        points = [sqrt(s)*10**j for j in range(4) if sqrt(s)*10**j < pi]
    return quad(integrand, 0., pi, epsabs=1e-15, epsrel=1e-13,
                points=points, limit=250)[0]


def quartic_loop(s, v):
    """Mean of 1/(s+T-vT^2) for small v by partial fractions."""
    if not v:
        return loop(s)
    t = sqrt(1+4*v*s)
    b = (1+t)/(2*v)
    assert b < 0 or b > 12
    return (loop(2*s/(1+t)) + (loop(b-12) if b > 0 else -loop(-b)))/t


def detuning(q, U):
    i = loop(q*q)
    return H**2*i/(1-U*i) - q*q


def derivative(q, U, mode, step, power):
    """Differentiate the rescaled binding using four nonzero displacements."""
    nu = detuning(q, U)
    correction = H**2/(1-U*loop(0.))**2 if mode == 'sub' else 0.

    def binding(v):
        if mode == 'physical':
            contact = U*(1+v)
            level = nu + (nu-.30)*v
            shift = 0.
        else:
            contact = U
            level = nu + correction*v
            shift = v

        def pole(x):
            i = quartic_loop(x*x, shift)
            return (x*x + level)*(1-contact*i) - H**2*i

        return brentq(pole, 0., 2*q, xtol=1e-16)**2

    return (binding(-2*step) - 8*binding(-step) + 8*binding(step)
            - binding(2*step))/(12*step*q**power)


def moving(q, U, K):
    """Charge above 25 at fixed axial crystal momentum."""
    nu = detuning(q, U)
    r = sqrt(1-.96*sin(K/2)**2)
    level = nu-(1-r)**2

    def pole(x):
        i = loop(x*x, r)
        return (x*x+level)*(1-U*i) - H**2*i

    x = brentq(pole, .8*q, 1.2*q, xtol=1e-16)
    i, i2 = loop(x*x, r), loop(x*x, r, second=True)
    z = 1/(1 + H**2*i2/(1-U*i)**2)
    return 2*(1-r)-x*x + z*(.30-nu + U*((x*x+level)/H)**2)


def check():
    i0 = loop(0.)
    print('I(0)', i0)
    assert abs(i0-.252731009858663) < 1e-12
    for U in (0., 2.2):
        den = 1-U*i0
        beta = .30 + H**2*i0*((U*i0/den)**2-1)
        delta = 8*pi*beta*den**2/H**2
        sub = -4*U/den if U else -16*pi*i0
        print('U', U, 'limits d/q, quartic/q, subtracted/q^p', delta, 8*pi, sub)
        for q in (.01, .003, .001, .0003):
            for factor in (1., .5):
                step = factor*q*1e-3
                d = derivative(q, U, 'physical', step, 1)
                quartic = derivative(q, U, 'quartic', step, 1)
                matched = derivative(q, U, 'sub', 20*step, 2 if U else 3)
                print(q, 'step', step, d, quartic, matched)
                if q == .0003:
                    for value, limit in ((d, delta), (quartic, 8*pi), (matched, sub)):
                        assert abs(value/limit-1) < .01

        q = 1e-5
        limit = 1 + 8*pi*i0*delta/12
        for K in (.0005, .00025):
            result = (moving(q, U, K)-moving(q, U, 0.))/(.24*K*K)
            print('moving K', K, 'quotient', result, 'threshold limit', limit)
            assert abs(result-limit) < .001

    w = sqrt(1-.30/(H**2*i0))
    U = w/(i0*(1+w))
    limit = 2*(1-2*w)
    print('tangent U', U, 'd/B limit', limit)
    for q in (.001, .0001, .00001):
        for step in (1e-4, 5e-5):
            result = derivative(q, U, 'physical', step, 2)
            print(q, 'step', step, 'd/B', result)
            if q == .00001:
                assert abs(result-limit) < .0002


if __name__ == '__main__':
    check()
