"""Second implementation of FREEZE.md. Shoot inwards in log Bohr radius.
Run 'python radial.py --frozen' for the precision comparison. No external data.
"""
import sys
import math
from math import pi, sin, exp, sqrt, log
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

N = 8
cases = [(0.03, 3e-6, 0.), (0.05, 1e-5, .5), (.08, 2e-5, -.5), (.05, 1e-5, 1.)]


def controls():
    # Signed exterior squared momentum, in mass units.
    assert [int(np.sign(x*x-1)) for x in (.99, 1., 1.01)] == [-1, 0, 1]
    for z, ans in [(1., 1.), (1+1/N, 0.), (100.03125, None)]:
        val = 1 if z == 1 else (2*sin(pi*N*z)/(pi*N*(1-z*z)))**2
        if ans is None:
            assert val < 1e-9
            continue
        amp = abs(complex(*[quad(lambda u: sin(u)*f(z*u), 0, 2*pi*N,
                                epsabs=1e-12)[0] for f in (math.cos, sin)]))/(pi*N)
        assert abs(val-ans) < 1e-10 and abs(amp-ans) < 1e-10
    # Free spectral test: -d² with Dirichlet endpoints has no negative modes.
    assert min((pi*k/100)**2 for k in range(1,101)) > 0
    assert oscillator_energy(0, 1, 1, 1) == 0
    print('controls passed')


def oscillator_energy(g2, trace, integ, omega):
    return g2*trace**2 * integ**2/(1.5*omega**2)


def solve(s, C, d, tol, top):
    om = pi*s
    x = (1+d/N)*om
    b = C*x*x

    def shoot(A):
        # kappa²=1+b² A. Inside h=1+b y, with central value one.
        k2 = 1+b*b*A

        def core(r, Y):
            y, yp, vol, norm = Y
            h = 1+b*y
            return [yp, (-3+r*r+b*k2)*h-2*yp/r, pi*r*sin(pi*r)*y, r*r*h*h]

        def integrate(fun, a, end, y0):
            result = solve_ivp(fun, (a, end), y0, method='DOP853', rtol=tol,
                               atol=tol*0.01)
            assert result.success
            return result.y[:, -1]

        r0 = 1e-9
        y, yp, vol, norm = integrate(core, r0, 1, [(b*k2-3)*r0*r0/6,
                                      (b*k2-3)*r0/3, 0., 0.])
        # Outside z=b*r. h=e^-z f, f=1+b l, p=z² f'/b².
        # Outer Dirichlet normalisation and leading decaying logarithmic slope.
        def exterior(t, Y):
            z = exp(t)
            ell, p, _ = Y
            f = 1+b*ell
            return [b*p/z, 2*z*p+A*z**3*f, -z**3*exp(-2*z)*f*f]

        ell, p, outer = integrate(exterior, log(top), log(b), [0., -A*top**2/2, 0.])
        f = 1+b*ell
        match = yp/(1+b*y) + 1-p/f
        scale = exp(-b)*f/(1+b*y)
        norm2 = 4*pi*(outer+b**3*scale**2*norm)
        center = scale*b**1.5/sqrt(norm2)
        F = 3*center*(3*s*s+b*(y-(1-3*s*s)*vol))
        return match, sqrt(k2), F

    root = brentq(lambda A: shoot(A)[0], -4., 1., xtol=5*tol)
    match, kap, F = shoot(root)
    assert abs(match) < 10*tol
    tiny = (C*x*kap)**2
    # Frequency in cycles, relative to the nearest integer.
    shift = -(N+d)*tiny/(1+sqrt(1-tiny))
    phase = d+shift
    amp = abs(2*sin(pi*(d-round(d)+shift))/(pi*phase*(2+phase/N)))
    Y = oscillator_energy(4*pi*C, F, amp*pi*N/om, om)
    base = 216/pi**2 * C*b**3*N**2
    ratio = Y/(base*amp**2)
    W = quad(lambda r: pi*r*sin(pi*r)*(r**2/2-r**4/20), 0, 1)[0]
    forecast = 2*(1.2*s*s+(1-3*s*s)*(.45-W)/3)
    D = s*s*(1-ratio)/b
    return np.array([kap, Y, ratio, D, forecast, Y/base])


if __name__ == '__main__':
    controls()
    if '--frozen' in sys.argv:
        np.set_printoptions(precision=15)
        print('kappa, Y, Y/Ypt, D, forecast, Y/base')
        for args in cases:
            low = solve(*args, 2e-11, 32)
            high = solve(*args, 3e-13, 45)
            print(args, low, high, 'relative changes', abs(low/high-1))
            k, Y, ratio, D, target, lift = high
            assert abs(low[0]-k) < 1e-8
            if args[-1] != 1.:
                assert .999 < ratio < 1. and .999999 < k <= 1+2e-11
                assert abs(D/target-1) < .01 and abs(low[3]/D-1) < .005
                assert abs(low[1]/Y-1) < 1e-7
            else:
                assert 0 < lift < 1e-18 and abs(low[5]/lift-1) < .005
