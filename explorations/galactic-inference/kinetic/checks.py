"""D170. Independent transfer, moment, absolute-time and pressure tests."""
from math import cosh, exp, factorial, gamma, log1p, pi, sqrt
from scipy.integrate import quad
import numpy as np
from scipy.special import roots_legendre

A, C, K = .06, .30, .001


def ray_test(power, shape, eps):
    # No numerical derivative. Subtract g(x) before integrating by parts.
    def g(t):
        if not A*A < t < C*C:
            return 0.
        s = (2*t - A*A - C*C)/(C*C-A*A)
        d = 1-s*s
        return d**power * exp(-shape*s*s/d)/C if d > 0 else 0.

    def inv(x):
        v = sqrt(max(0., C*C-x))
        if v == 0:
            return 0.
        # -I(g')/pi = [g(x)/v + integral (g(x)-g(x+u^2))/u^2 du]/pi
        gx = g(x)
        t = sqrt(max(0., A*A-x))
        val = quad(lambda u: (gx-g(x+u*u))/(u*u), 0., v,
                   points=[t], epsabs=2e-9, epsrel=2e-10)[0]
        return x*(gx/v+val)/pi

    R = .04
    z = quad(lambda b: -R**2*b*g(b*b)/(pi*(b*b-R*R)**1.5), A, C,
             epsabs=1e-14, epsrel=3e-13)[0]
    assert abs(z-inv(R*R)) < 1.e-11
    print('tail', power, shape, 'delta A', eps*K*K*z)
    area = quad(lambda b: b*g(b*b), A, C, epsabs=1e-14)[0]
    for b in (.01, .04, .05, .105, .2, .25):
        # Chord coordinate l = sqrt(R²-b²).
        def integrate(start):
            return quad(lambda u: 2*inv(u*u+b*b)*b/(b*b+u*u),
                        start, sqrt(C*C-b*b), epsabs=1e-9)[0]
        bend = integrate(0.)
        time = quad(lambda u: 2*inv(u*u+b*b), 0., sqrt(C*C-b*b), epsabs=1e-9)[0]
        assert abs(bend-b*g(b*b)) < 1.e-8
        assert abs(time-b*b*g(b*b)-quad(lambda y: y*g(y*y), b, C)[0]) < 1.e-8
        if b < .05:
            assert abs(time-area) < 1.e-8
        if b == .04:
            bad = integrate(sqrt(.05**2-b*b))
            assert abs(bad) > .001
            print('inner delay / amplitude', time, 'omit the inner piece', bad)


def manufactured():
    # Test the right inverse for V=(1-x)^p against a direct velocity integral
    # at three radii in energy coordinates. No fitted angular coefficients.
    v, w = roots_legendre(96)
    for j in range(3):
        p, n = 11, j+3
        nc, k, r = .94, .03, .7
        for x in (.001,.3,.7):
            N = sqrt(nc**2+k*x)
            umax = sqrt(1-x)/N
            u = (v+1)*umax/2
            z = x+N*N*u*u
            # beta integral of the signed nth derivative against 1/sqrt(x-z)
            h = factorial(p)/factorial(p-n)*(1-z)**(p-n+.5)
            h *= gamma(p-n+1)/gamma(p-n+1.5)/gamma(j+2.5)
            f = (np.sqrt(nc**2+k*z)*h)[:,None]*(r*r*u[:,None]**2*(1-v*v))**j
            base = pi*umax*(w*u**4/np.sqrt(1+k*u*u))[:,None]*w*f
            pr = np.sum(base*v*v)
            pt = np.sum(base*(1-v*v))/2
            c = pi*gamma(1.5)*factorial(j)/gamma(j+2.5)
            target = c*r**(2*j)*(1-x)**p/N**(2*j+4)
            assert abs(pr/target-1) < 2e-12 and abs(pt/pr-(j+1)) < 2e-12
            if j == 2:
                assert np.sum(base*(35*v**4-30*v*v+3)) > 0
    print('nine manufactured velocity integrals passed')


def budget():
    for speed in (50,100,200,300):
        q = (speed/299792.458)**2
        # Escape speed assumed 3v, central particle speed ceiling 4v.
        upper = ((1+2*q)*(9*q)**2/(4*(1-9*q))-q*q)/(2*q*(1+q)**2)
        trace = 16*q/(1+2*q+16*q)
        print(speed, 'q', q, 'lapse ppm', upper*1e6, 'particle ppm', trace*1e6)
        assert 9.62 < upper/q < 9.63 and 15.99 < trace/q < 16.01
    for q in (.0001,.03,.1,.5):
        # Exterior vacuum must saturate the sharper pressure inequality.
        assert abs((1+q)/sqrt(1+2*q)-cosh(.5*log1p(2*q))) < 2e-15


if __name__ == '__main__':
    manufactured()
    budget()
    ray_test(0, 2., 1e-9)
    ray_test(8, .1, 1e-6)
