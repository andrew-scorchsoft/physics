"""Check the finite-radius defocusing bound in reversal.md. No external data."""
from math import cos, exp, log, pi, sin

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import minimize


def bound(ratio):
    return ratio - 1 if ratio <= 2 else (1 + log(ratio / 2)) ** 2


def algebra():
    x, c = sp.symbols("x c", positive=True)
    a = 1 - 1 / c
    # Unit half, with the second branch split at a.
    for lo, hi, p, w, beta, q in (
        (0, 1, c / (1 + c*x), (1 + c*x)*(1 - x), 1 + c, 0),
        (0, a, c + 0*x, 1 + 0*x, 2*c, c**2),
        (a, 1, c / (1 + c*(x - a)), 1 - c**2*(x - a)**2, 2*c, 0),
    ):
        assert sp.simplify(2*w*p - w.diff(x) - beta) == 0
        assert sp.simplify(p.diff(x) + p**2 - q) == 0
        assert sp.simplify(w.subs(x, lo) - 1) == 0
        assert sp.simplify(w.subs(x, hi) - (1 if hi == a else 0)) == 0
        assert sp.simplify(p.subs(x, lo) - c) == 0
    assert sp.simplify(c + c**2*a - c**2) == 0
    assert sp.simplify(c*a + sp.log(1 + c*(1 - a)) - (c - 1 + sp.log(2))) == 0


def remainder(ratio):
    # A smooth trial with both signs of q and a nonzero endpoint overshoot.
    d = log(ratio) + 0.08
    c = ratio - 1 if ratio <= 2 else 1 + log(ratio / 2)
    a = max(0, 1 - 1 / c)
    beta = ratio if ratio <= 2 else 2*c

    def terms(x):
        u = max(0, x - a)
        p = c / (1 + c*u)
        w = (1 + c*x)*(1 - x) if ratio <= 2 else 1 - (c*u)**2
        z = d*pi*sin(pi*x)/2
        q = d*pi**2*cos(pi*x)/2 + z*z
        return max(0, q), max(0, q) - w*q, w*(z - p)**2

    cost, slack, error = [quad(lambda x: terms(x)[i], 0, 1, points=[a],
                               epsabs=1e-10, epsrel=1e-10)[0] for i in range(3)]
    assert min(slack, error) >= 0
    assert abs(cost - bound(ratio) - slack - 0.08*beta - error) < 1e-8


def smooth(ratio):
    """Periodic convolution on two dips. Differentiate the smoothed radius."""
    size = 2**15
    t = 4*np.arange(size)/size
    x = abs((t % 2) - 1)
    c = ratio - 1 if ratio <= 2 else 1 + log(ratio / 2)
    a = max(0, 1 - 1/c)
    r = np.exp(c*np.minimum(a, x))*(1 + c*np.maximum(0, x - a))
    omega = 2*pi*np.fft.rfftfreq(size, d=4/size)
    excesses = []
    for width in (0.02, 0.005, 0.001):
        spectrum = np.fft.rfft(r) * np.exp(-0.5*(omega*width)**2)
        radius = np.fft.irfft(spectrum)
        second = np.fft.irfft(-omega**2*spectrum)
        samples = radius[::size//4]
        measured = min(samples[::2]) / max(samples[1::2])
        cost = 4**2 * np.maximum(2*second/radius, 0).mean()
        excesses.append(cost / (32*bound(measured)) - 1)
        assert 1 < measured < ratio and excesses[-1] > 0
    assert 0 < excesses[2] < excesses[1] < excesses[0]
    assert excesses[2] < 0.006
    return excesses[2]


def optimise(ratio, cells=32):
    """Search independently over nonnegative impulses on a unit half.

    At a fixed integral of q, maximise the achieved radius. A kick of mass m
    increments r' by m*r. Between grid points r is linear. Differentiate this
    recurrence backwards for the optimiser. No weight or trial shape is used.
    """
    h = 1/cells
    budget = bound(ratio)

    def objective(masses):
        radii = [1.]
        slope = 0.
        for m in masses:
            slope += m*radii[-1]
            radii.append(radii[-1] + h*slope)
        grad = np.empty_like(masses)
        dr, ds = 1., 0.
        for i in reversed(range(cells)):
            ds += h*dr
            grad[i] = ds*radii[i]
            dr += masses[i]*ds
        return -radii[-1], -grad

    res = minimize(objective, np.full(cells, budget*h), jac=True, method="SLSQP",
                   bounds=[(0, budget)]*cells,
                   constraints={"type": "eq", "fun": lambda m: m.sum()-budget,
                                "jac": lambda m: np.ones_like(m)},
                   options={"ftol": 1e-11, "maxiter": 300})
    assert res.success and abs(sum(res.x)-budget) < 1e-8, res.message
    achieved = -res.fun
    assert ratio*(1 - 0.002) < achieved <= ratio + 1e-8
    return achieved


if __name__ == "__main__":
    algebra()
    for value in (1.1, 1.5, 2., 2.1, 4., 2*exp(2)):
        remainder(value)
        print(f"target {value:.6f}, impulse search {optimise(value):.6f}, "
              f"relative excess after smoothing {smooth(value):.6g}")
