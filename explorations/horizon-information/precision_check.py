"""D64. Distance-grid LP and smooth near-extremisers for the drift envelope."""
import numpy as np
from scipy.optimize import linprog
from scipy.integrate import cumulative_trapezoid
from scipy.special import expit


def check(y, Y, e, d):
    a, W = 1-e, (1-d)*(1-Y)
    bound = a*(Y**2-y**2)/(1-W**2-a*y**2)
    # Piecewise affine D, inverse slopes dx/dD nondecreasing and >= 1.
    grid = np.r_[np.linspace(0, y, 26), np.linspace(y, Y, 30)[1:]]
    n = len(grid)-1
    rows = np.vstack([-np.diff(np.eye(n), axis=0), a*np.diff(grid**2)])
    rhs = np.r_[np.zeros(n-1), 1-W*W]
    objective = np.zeros(n)
    objective[25] = -1
    solution = linprog(objective, rows, rhs, bounds=(1, None), method="highs")
    assert solution.success
    assert abs(-1/solution.fun-bound) < 2e-9
    for delta in (0.1, 0.01, 0.001):
        s = bound + delta*(1-bound)
        eta = min(y, Y-y)*delta**2*(1-bound)*0.1
        # Integrate numerically in x. Append the exact linear tail.
        z = np.linspace(0, 1, 201)[1:-1]
        step = np.r_[0, expit(1/(1-z)-1/z), 1]
        x = np.r_[0, np.linspace(y-eta, y, 201)]
        deriv = np.r_[1, 1-(1-s)*step]
        D = cumulative_trapezoid(deriv, x, initial=0)
        x = np.r_[x, y+(y-D[-1])/s, y+(Y-D[-1])/s]
        D = np.r_[D, y, Y]
        F = 1-2*a*cumulative_trapezoid(D, x, initial=0)
        w = (1-d)*(1-D)
        v = (F-w*w)/(2*w)
        assert np.min(v[1:]) > 0
        assert abs((D[-1]-D[-2])/(x[-1]-x[-2])-s) < 2e-13
        assert np.max(abs((v+w)**2-v**2-F)) < 1e-10
    print("cuts, drift error, frequency error, infimum", y, Y, e, d, bound)


if __name__ == "__main__":
    for Y in (0.75, 0.95, 0.999):
        for errors in ((0., 0.), (0.04, 0.1), (0.6, 0.0)):
            check(0.5, Y, *errors)
