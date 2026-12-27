"""Locate a D6 Fourier convergence wall on the positive ray of EFK (3.15).

Run python check_wall.py with NumPy. Continue the original theta-product
equations (B.1) in u/omega and bisect the change of sign in a, where
Delta_1 + u_4 - u_3 = a + b omega. This is a floating-point diagnostic.
"""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'explorations/bethe-cardy'))
from check_orbit import newton, parameters, roots


def locate(steps, depth):
    alpha = roots('D', 6)
    target = np.eye(6)[3] - np.eye(6)[2]
    row, = np.flatnonzero(np.all(alpha == target, axis=1))

    def evaluate(eps, start):
        omega, delta = parameters(eps, 1)
        u, _, jac, error = newton('D', 6, eps, 1, alpha, start, depth)
        assert error < 1e-11 and np.linalg.cond(jac) < 100
        x = (alpha @ u)[:, None] + delta
        a = x.real - omega.real * x.imag / omega.imag
        # All other signed-root arguments remain in the starting chamber.
        assert a.min() > -1 and np.delete(a.ravel(), 3*row).max() < 0
        return u/omega, a[row, 0], x[row, 0]/omega

    p = None
    for eps in np.linspace(1., 1.82, steps+1):
        trial, a, ratio = evaluate(eps, p)
        if a >= 0:
            break
        lo, p = eps, trial
    assert 1.7 < lo < eps and a > 0
    hi = eps
    while hi-lo > 1e-12:
        mid = (lo+hi)/2
        trial, a, ratio = evaluate(mid, p)
        if a < 0:
            lo, p = mid, trial
        else:
            hi = mid

    crossing = (lo+hi)/2
    p, a, ratio = evaluate(crossing, p)
    # At a=0 the chiral argument is b omega. A nonintegral b excludes
    # a zero or pole of the original elliptic gamma at this crossing.
    assert abs(a) < 1e-11 and abs(ratio.real-round(ratio.real)) > .1
    for eps in np.linspace(crossing, 1.82, steps//8+1)[1:]:
        p, end, _ = evaluate(eps, p)
        assert end > 0
    return np.array([crossing, ratio.real, end])


if __name__ == '__main__':
    print('steps depth  epsilon at wall   b at wall        a at 1.82')
    runs = []
    for steps, depth in ((32, 12), (64, 12), (64, 20)):
        values = locate(steps, depth)
        runs.append(values)
        print(f'{steps:5d} {depth:5d}', *(f'{v:.12f}' for v in values))
    assert np.ptp(runs, axis=0).max() < 2e-11
