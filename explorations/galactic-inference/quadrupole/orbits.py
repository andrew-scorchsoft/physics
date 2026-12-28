"""D180. Test full-period apsidal splitting on the D170 seed and an oscillator."""
from math import atan2, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'kinetic'))
from forward import K, star


def quotient(c, x):
    """Ascending coefficients of (W(a)-W(x))/(a-x), including confluent nodes."""
    out = c[1:].copy()
    for i in range(len(out)-2, -1, -1):
        out[i] += x*out[i+1]
    return out


def angle(p, q, c, profile, order):
    """Return (angle - pi)/j by Chebyshev quadrature, p,q squared turning radii."""
    a = (q+p)/2 + (q-p)/2*np.cos(pi*(np.arange(order)+.5)/order)
    first = quotient(c, p)
    d0 = np.polynomial.polynomial.polyval(q, first)
    second = np.polynomial.polynomial.polyval(a, quotient(first, q))
    chi = np.polynomial.polynomial.polyval(p, c) + q*d0
    k = 0 if profile is None else K
    v = 0 if profile is None else profile(np.sqrt(a))[1]/a**1.5
    d = d0+a*second
    z = np.sqrt((1-2*k*a*v)*d)
    return pi*sqrt(1-k*chi)*np.mean((2*k*v*d-second)/(z*sqrt(d0)*(z+sqrt(d0))))


def evolve(p, q, profile, moments):
    """Direct proper-time orbit, starting at apocentre. No angle quadrature."""
    if profile is None:
        j = sqrt(p*q)
    else:
        yp, yq = profile(np.sqrt([p, q]))[0]
        # Equality of E at the two turns.
        delta = np.expm1(2*K*(yp-yq))
        j = sqrt(p*q*delta/(K*(q-p-p*delta)))

    def rhs(t, state):
        x, y, u, w = state
        a = x*x+y*y
        if profile is None:
            force = 1.
        else:
            Y, U = profile(sqrt(a))
            rho, pressure = moments(Y)
            v = U/a**1.5
            radial2 = (x*u+y*w)**2/(a*(1-2*K*a*v))
            tangential2 = j*j/a
            force = (v+4*pi*K*pressure)*(1+K*(radial2+tangential2))
            force += K*((4*pi*rho-v)*radial2+2*v*tangential2)
        return u, w, -force*x, -force*y

    def apo(t, state):
        return np.dot(state[:2], state[2:])

    def peri(t, state):
        return np.dot(state[:2], state[2:])

    peri.direction = 1
    apo.direction = -1
    apo.terminal = 2  # includes the initial turn
    sol = solve_ivp(rhs, (0., 5.), (sqrt(q), 0., 0., j/sqrt(q)),
                    method='DOP853', events=(apo, peri), rtol=5e-14, atol=1e-17)
    assert sol.status == 1 and sol.t[-1] > .1
    assert len(sol.y_events[1]) == 1
    xp, yp = sol.y_events[1][0, :2]
    assert abs((xp*xp+yp*yp)/p-1) < 1e-7
    x, y = sol.y[:2, -1]
    assert x < 0 and abs((x*x+y*y)/q-1) < 1e-10
    return atan2(-y, -x)/j


def run(n, degree):
    profile, moments, *_ = star(n)
    # Fit only in the central region. Use raw ODE output for direct evolution.
    def W(a):
        return -np.expm1(2*K*(profile(np.sqrt(a))[0]-1))/K

    c = np.polynomial.Chebyshev.interpolate(W, degree, domain=(0., .01))
    c = c.convert(kind=np.polynomial.Polynomial).coef
    rho, pressure = moments(1.)
    h = 1e-5
    dy, py = (np.array(moments(1+h))-moments(1-h))/(2*h)
    v = 4*pi*rho/3
    slope = v+4*pi*K*pressure
    curvature = slope*(2*K*v-K*slope-2*pi*(dy/5+K*py))
    limit = pi*(K*v-curvature/(4*slope))/sqrt(slope)
    print(f'order={n} degree={degree} central={limit:.10f}')
    print('r_apo   r_peri/r_apo     integral        orbit      difference')
    assert limit > 0
    rows = [limit]
    for r in (.1, .01, .001):
        for ratio in (0., .001, .5, .99, 1.):
            p, q = (r*ratio)**2, r*r
            result = angle(p, q, c, profile, n//4)
            rows.append(result)
            assert result > 0
            if r == .001:
                assert abs(result-limit) < 2e-5
            line = f'{r:5g}       {ratio:5g}      {result:12.8f}'
            if 0 < ratio < 1:
                check = evolve(p, q, profile, moments)
                assert abs(check-result) < 1e-6
                line += f'  {check:12.8f}   {check-result:+.2e}'
            print(line)
    return np.array(rows)


if __name__ == '__main__':
    harmonic = np.array([0., 1., 0.])
    integral = angle(.0025, .01, harmonic, None, 32)
    orbit = evolve(.0025, .01, None, None)
    print('oscillator', integral, orbit)
    assert integral == 0 and abs(orbit) < 1e-10
    coarse = run(128, 9)
    fine = run(256, 12)
    change = max(abs(fine-coarse))
    print('maximum change under refinement', change)
    assert change < 1e-7
