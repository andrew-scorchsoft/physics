"""Checks for the peak defocusing appendix of reversal.md. No external data."""
from math import acosh, cosh, log, log1p, sqrt, tanh

import numpy as np
import sympy as sp
from scipy.optimize import brentq, minimize


def half(t, rho):
    """Dimensionless lengths at fixed contrast. Raise below the shortest time."""
    t0 = acosh(rho)
    if t < t0:
        raise ValueError("contrast exceeds cosh(t)")

    def pieces(a):
        c = tanh(a)
        d = min(t-a, 1/c) if c else t
        return c, t-a-d, d

    def log_error(a):
        c, g, d = pieces(a)
        return log(cosh(a)) + c*g + log1p(c*d) - log(rho)

    a = t if t == t0 else brentq(log_error, 0, t0, xtol=1e-15)
    c, g, d = pieces(a)
    assert abs(log_error(a)) < 1e-10
    return a, c, g, d, a+c*c*g


def algebra():
    u, c, d, s = sp.symbols("u c d s", positive=True)
    w = 1 + (c-u)*(1/d-u)/(1-u**2)
    assert sp.simplify(2*u*w - (1-u**2)*w.diff(u) - c - 1/d) == 0
    w = (1+c*s)*(1-s/d)
    assert sp.simplify(2*c*w/(1+c*s) - w.diff(s) - c - 1/d) == 0
    for rho in (1.2, 2., 2.3, 5., 10.):
        times = acosh(rho) + np.linspace(0, 6, 101)**2
        costs = [half(t, rho)[-1] for t in times]
        slopes = np.diff(costs)/np.diff(times)
        assert costs[0] == times[0] and max(slopes) < 0 and min(np.diff(slopes)) > 0
        free = rho-1 if rho <= 2 else (1 + log(rho/2))**2
        assert abs(1e4*half(1e4, rho)[-1] - free) < 1e-6


def published_example():
    # Dmitruk & Samylovskiy, doi:10.7151/dmdico.1148, section 8.
    # Their drag is v²/2, so lengths and fuel are sqrt(2) times ours.
    scale = sqrt(2)
    budget = 0.9/scale
    threshold = scale*(budget + 1/tanh(budget))
    assert abs(threshold-3.414422) < 1e-6
    t = 6/scale
    ratio = brentq(lambda r: half(t, r)[-1]-budget, 1.1, 10)
    a, _, g, _, _ = half(t, ratio)
    assert abs(scale*a-0.600071) < 1e-6 and abs(scale*(a+g)-2.469399) < 1e-6


def optimise(t, budget, cells=40):
    """Independent endpoint search over bounded piecewise constant controls."""
    h = t/cells

    def objective(q):
        # Exact transfer matrices for r''=q*r. Propagate derivatives backwards.
        v = h*np.sqrt(q)
        C = np.cosh(v)
        S = h*np.divide(np.sinh(v), v, out=np.ones_like(v), where=v>0)
        dS = np.divide(h*C-S, 2*q, out=np.full_like(q, h**3/6), where=q>1e-7)
        states = [(1., 0.)]
        for i in range(cells):
            r, p = states[-1]
            states.append((C[i]*r+S[i]*p, q[i]*S[i]*r+C[i]*p))
        dr, dp = 1., 0.
        gradient = np.empty_like(q)
        for i in reversed(range(cells)):
            r, p = states[i]
            gradient[i] = (dr*(h*S[i]*r/2+dS[i]*p)
                           + dp*((S[i]+h*C[i])*r+h*S[i]*p)/2)
            dr, dp = C[i]*dr+q[i]*S[i]*dp, S[i]*dr+C[i]*dp
        return -states[-1][0], -gradient

    result = minimize(objective, np.full(cells, budget/t), jac=True, method="SLSQP",
                      constraints={"type": "eq", "fun": lambda q: h*q.sum()-budget,
                                   "jac": lambda q: np.full_like(q, h)},
                      bounds=[(0., 1.)]*cells, options={"ftol": 1e-11, "maxiter": 250})
    assert result.success and abs(h*result.x.sum()-budget) < 1e-8, result.message
    return -result.fun


def smooth(t, rho, n=3):
    """Reflect and Gaussian-smooth n whole dips. Differentiate after smoothing."""
    size = 2**14  # samples per half
    span = 2*n*t
    k = np.arange(2*n*size)
    x = t*np.abs((k % (2*size))/size-1)
    freq = 2*np.pi*np.fft.rfftfreq(len(k), d=t/size)
    bound = 8*n*n*t*half(t, rho)[-1]
    errors = []
    for width in (0.02, 0.008, 0.002):
        a, c, g, _, _ = half(t, rho*(1+2*width))
        r = (np.cosh(np.minimum(x, a))*np.exp(c*np.clip(x-a, 0, g))
             * (1+c*np.maximum(x-a-g, 0)))
        modes = np.fft.rfft(r)*np.exp(-0.5*(freq*width)**2)
        radius = np.fft.irfft(modes)
        q = np.fft.irfft(-freq**2*modes)/radius
        assert max(q) <= 1+1e-6 and min(radius) > 0
        assert min(radius[::2*size])/max(radius[size::2*size]) >= rho
        cost = 2*span**2*np.maximum(q, 0).mean()
        errors.append(cost/bound-1)
    assert 0 < errors[2] < errors[1] < errors[0] and errors[2] < 0.02
    return errors[2]


if __name__ == "__main__":
    algebra()
    published_example()
    assert abs(64*half(2., 2.)[-1]-35.45147626) < 1e-8
    for duration, target in ((2., 2.), (2.2, 4.), (4., 5.)):
        start, _, middle, end, cost = half(duration, target)
        achieved = optimise(duration, cost)
        assert 0.998*target < achieved <= target+1e-8
        print(f"t={duration}, ratio={target}, durations {start:.4f}, {middle:.4f}, "
              f"{end:.4f}, grid optimum {achieved:.6f}, "
              f"three-dip relative excess {smooth(duration, target):.6g}")
