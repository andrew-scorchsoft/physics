"""Auxiliary identities for CLOCK, GEOMETRY, DETECTOR and LOOPHOLES."""
import cmath
from math import atan, atanh, exp, log, pi, sqrt
from scipy.integrate import quad

C = 4*pi/3


def check_clock():
    # Integrate spatial ball differences over the infinite past.
    # With q=1/u, the effective radii become (1-u_x*q)_+.
    for ux, uy in [(0.75, 2.), (1., 1.1), (7., 2.)]:
        def shell(q):
            if q == 0:
                return 3*(uy-ux)
            return (max(0., 1-ux*q)**3 - max(0., 1-uy*q)**3)/q
        answer = quad(shell, 0, 1/min(ux, uy), points=[1/max(ux, uy)])[0]
        assert abs(answer-log(uy/ux)) < 1e-11
        print('signed volume', C*answer)


def check_optics():
    for power in (2/3, .875, 1., 1.25):
        a = lambda r: (1+r)**(-power)
        B = quad(lambda v: 6*v*(1-v)*a(3*v)**4, 0, 1)[0]
        ratio = a(3)/sqrt(B)
        if power == 1:
            assert abs(ratio-1) < 1e-12
        else:
            assert (1-power)*(ratio-1) > 0
        print('power, amplitude ratio', power, ratio)
        if power > .75:
            S = quad(lambda r: r**2*a(r)**4, 0, float('inf'))[0]
            assert abs(S-2/((4*power-1)*(4*power-2)*(4*power-3))) < 1e-9


def integrate_complex(f):
    return sum(j*quad(lambda t: (f(t)/j).real, 0, pi/2,
                      epsabs=1e-13, epsrel=1e-13)[0] for j in (1., 1j))

def check_bath():
    from math import sin
    for v, m, L, k in [(.7, 1., 5., 3.), (.96, 2., 8., 20.), (.2, 3., 4., .001)]:
        A = (v*k)**2
        B, upper = A+m*m, k*k+L*L
        atom = m/sqrt(upper-A)
        x = lambda t: B+(upper-B)*sin(t)**2
        density = lambda t: 2/pi*(x(t)-B)/(x(t)-A)
        mass = atom+integrate_complex(density)
        assert abs(mass-1) < 1e-13
        for z in (1+2j, 7+1j):
            direct = cmath.sqrt(B-z*z)/(A-z*z)/cmath.sqrt(upper-z*z)
            integral = atom/(A-z*z)+integrate_complex(lambda t: density(t)/(x(t)-z*z))
            assert abs(integral/direct-1) < 2e-12
        # For infinite strength, integrated mass up to frequency Y.
        Y = 1.e6
        r = sqrt(Y*Y-B)
        cutoff = m+2/pi*(r-m*atan(r/m))
        assert abs(cutoff/Y-2/pi) < 1e-9
        print('oscillator mass and limiting density', mass.real, cutoff/Y)


def check_detector():
    means = [(1-exp(-a))/2 for a in (1, 3/sqrt(8), sqrt(5))]
    margin = min(.321-means[0], means[1]-.321, .470-means[2], .5-.470)
    assert margin > .004
    print('click means, minimum gap, conservative error ceiling',
          means, margin, (1/(4*100**3)+1e-8)/.004**2)


if __name__ == '__main__':
    check_clock()
    check_optics()
    check_bath()
    check_detector()

def recheck_g33():
    # Avoid the subtraction Z-sqrt(Z^2-1) in G33's old cross-check.
    # x=log Z, g=g_min*(1-t^2). Keep Z*g_min as one factor.
    for rho in (.1, 1., 10., 100.):
        def integrand(x):
            j = exp(-x)
            zg = 1/(1+sqrt(1-j*j))
            g = j*zg
            vol = C*(x+log((1+j)/2)-(1-j)/(1+j))
            radial = quad(lambda t: 2*t*t*sqrt(1-g*g*(1-t*t)),
                          0., 1., epsabs=1e-12, epsrel=1e-12)[0]
            return 4*pi*rho*exp(-rho*vol)*zg*radial
        a = quad(integrand, 0., float('inf'), epsabs=1e-9, epsrel=1e-10)[0]
        b = sum(quad(integrand, x, y, epsabs=1e-10, epsrel=1e-10)[0]
                for x, y in zip([0, .01, .1, 1, 8], [.01, .1, 1, 8, 120]))
        # Analytic antiderivative, expanded in inverse Z for large Z.
        def other(x):
            y = exp(-x)
            if y > .5:
                zj = (1-(1-y*y)*atanh(y)/y)/(2*y*y)
            else:
                zj = sum(y**(2*n)/((2*n+1)*(2*n+3)) for n in range(30))
            return 4*pi*rho*exp(-rho*C*(x+log((1+y)/2)-(1-y)/(1+y)))*zj
        c = quad(other, 0., 120., points=[.01, .1, 1, 8],
                 epsabs=1e-10, epsrel=1e-10)[0]
        assert abs(a-b) < 2e-8 and abs(a-c) < 2e-8
        print('rho, mean past links', rho, a)


if __name__ == '__main__':
    check_clock()
    check_optics()
    check_bath()
    check_detector()
    recheck_g33()
