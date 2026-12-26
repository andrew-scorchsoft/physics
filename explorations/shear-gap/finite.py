"""A smooth finite shell for D06. All checks use floating point arithmetic.

Run with Python 3, NumPy and SciPy. r=b/b_c, M=1, Y=b_c^3.
"""
import numpy as np
from scipy.integrate import solve_ivp, cumulative_simpson
from scipy.optimize import root, brentq
from scipy.special import expit
from scipy.interpolate import CubicSpline

TIMES = np.array([.7249472602909434, 1.52224775991095])
S = -np.log([.70, .07])
H = .003
EPS = 2e-5*np.sqrt(H)
LEFT, RIGHT = 1-H, 1+H


def coeff(r, slope, jump):
    v = (r-LEFT)/(2*H)
    # Smooth step and its radial derivative. Beyond these cutoffs the
    # exponential tail and its derivative are below double precision.
    w = np.clip(v, .0005, .9995)
    t = 1/(1-w)-1/w
    p = expit(t)
    dp = expit(-t)*p*(1/w**2+1/(1-w)**2)/(2*H)
    Dr = (slope-3*EPS*r**2)*(1-p)+20*EPS*(2.5-r)*p
    u = EPS*r**4 + np.log(jump)*r*dp
    q = np.exp(EPS*r**4/4 + np.log(jump)*p)
    return q, Dr, u


def evaluate(params, tol=1e-11, grids=()):
    slope, Y, jump = params
    opt = dict(rtol=tol, atol=tol*.01, method='DOP853')

    def rhs(r, y, shell=True):
        f, D, s, time, V = y
        q, Dr, u = coeff(r, slope, jump)
        A = 3*((1-D)*(1+u)+r*Dr)
        Vr = -(V-A)**2*Y*r*r/(2*q*f*u) if shell else 0.
        return [-3*Y*r*r*(1-D)/q, Dr, 3*Y*r*r/(q*f), Y**(1/3)/(q*f), Vr]

    def finish(r, y):
        f, D = y
        q, Dr, u = coeff(r, slope, jump)
        return [-3*Y*r*r*(1-D)/q, Dr]

    def duration(s, y):
        r, f, D, time = y
        q, Dr, u = coeff(r, slope, jump)
        dr = q*f/(3*Y*r*r)
        return [dr, -(1-D)*f, Dr*dr, 1/(3*Y**(2/3)*r*r)]

    # Outside the shell A' is nonpositive, so both outer intervals
    # have nonnegative forms separately. Reset g=0 at the left edge.
    z = solve_ivp(lambda r,y: rhs(r,y,False), [0, LEFT], [1.,0.,0.,0.,0.], **opt)
    assert z.success
    y = z.y[:, -1].copy()
    q, Dr, u = coeff(LEFT, slope, jump)
    y[-1] = 3*((1-y[1])*(1+u)+LEFT*Dr)
    z = solve_ivp(rhs, [LEFT, RIGHT], y, dense_output=True, max_step=H/20, **opt)
    assert z.success
    f, D, s, time, V = z.y[:, -1]
    q, Dr, u = coeff(RIGHT, slope, jump)
    g = V-3*((1-D)*(1+u)+RIGHT*Dr)
    assert s < S[0] and f > 0 and slope > 3*EPS*RIGHT**2
    for n in grids:
        assert abs(form_test(z.sol, params, n) - g) < 1e-8
    z = solve_ivp(finish, [RIGHT, 2.5], [f,D], dense_output=True, **opt)
    assert z.success
    rh = brentq(lambda r: z.sol(r)[0], RIGHT, 2.5)
    area = Y**(-2/3)/rh**2
    e = z.sol(rh)[1]
    z = solve_ivp(duration, [s, S[1]], [RIGHT,f,D,time], t_eval=S, **opt)
    assert z.success
    return z.y[3]-TIMES, g, area, rh, e/(1-e)


def form_test(sol, params, n):
    # Linear finite elements on the shell with free endpoints.
    # Use midpoint kappa and integrate -A' times basis products by parts.
    slope, Y, jump = params
    r, dx = np.linspace(LEFT, RIGHT, n+1, retstep=True)
    c = (r[:-1]+r[1:])/2
    f, D = sol(c)[:2]
    q, Dr, u = coeff(c, slope, jump)
    A = 3*((1-D)*(1+u)+c*Dr)
    k = 2*q*f*u/(Y*c*c*dx)
    ends = r[[0,-1]]
    q, Dr, u = coeff(ends, slope, jump)
    Ae = 3*((1-sol(ends)[1])*(1+u)+ends*Dr)
    d = np.r_[Ae[0]-A[0], -np.diff(A), A[-1]-Ae[1]]
    # Schur complements, rearranged to avoid cancellation for large k.
    p = d[0]
    for a, b in zip(d[1:], k):
        assert b+p > 0
        p = a + p/(1+p/b)
    print('shell elements', n, 'last pivot', p)
    assert p > 0
    return p


def fit():
    def fun(x):
        times, g, *_ = evaluate(x)
        return np.r_[times, g/3-2e-5]
    z = root(fun, [.10664, .21803, 1.48495], tol=1e-10)
    assert z.success
    return z.x


def grid_test(params, n):
    # Independent fixed-grid quadrature in r. Resolve the narrow shell
    # separately. Use only radii short of the horizon to recover the times.
    slope, Y, jump = params
    r = np.r_[np.linspace(0, LEFT, n+1)[:-1],
              np.linspace(LEFT, RIGHT, n+1)[:-1],
              np.linspace(RIGHT, 2., n+1)]
    q, Dr, _ = coeff(r, slope, jump)
    D = cumulative_simpson(Dr, x=r, initial=0.)
    f = 1-cumulative_simpson(3*Y*r*r*(1-D)/q, x=r, initial=0.)
    rh = brentq(CubicSpline(r, f), RIGHT, 2.)
    area = Y**(-2/3)/rh**2
    keep = f > .01
    x = r[keep]
    weight = 1/(q[keep]*f[keep])
    s = cumulative_simpson(3*Y*x*x*weight, x=x, initial=0.)
    time = cumulative_simpson(Y**(1/3)*weight, x=x, initial=0.)
    assert s[-1] > S[-1] and np.all(Dr > 0)
    error = CubicSpline(s, time)(S)-TIMES
    print('grid per interval', n, 'timing errors', error, 'area', area)
    assert max(abs(error)) < 1e-8
    return area


if __name__ == '__main__':
    x = np.array([.10664628239643004, .21802715263117234, 1.484944397975115])
    # Use x = fit() instead to repeat the two-time fit at g_exit = 0.00006.
    print('slope, Y, jump', x.tolist())
    error, g, area, rh, charge = evaluate(x, 1e-12, (2000, 8000, 32000))
    print('timing errors', error, 'g_exit', g)
    print('area', area, 'r_h', rh, 'charge ratio', charge)
    assert max(abs(error)) < 1e-9 and g > 5.9e-5 and area > .74764
    assert 1 < rh < 2 and 0 < charge < .12
    for n in (2000, 8000, 32000):
        assert abs(area-grid_test(x, n)) < 1e-9
