"""Linear inverse experiment on a Schwarzschild exterior of unit initial radius.

Prescribe the horizon trace g(v) = sin(pi v/(2d)). The one-sided slope at zero
is understood in L2. Also test an endpoint-corrected horizon profile in the closure of compact
incoming fields. This tests the linear limits, not the nonlinear lift.
"""
from math import pi
import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.optimize import brentq


ROOT = brentq(lambda k: np.sin(k)-k*np.cos(k), 4, 4.7)


def profiles(n, d, mode):
    # x=1/r.  Evolve Y=x psi to keep the solution bounded at large r.
    # Y_v = x g' + x^2(1-x) Y_x/2 + (x/2) int_x^1 (Y(t)-Y(x)) dt.
    # A nonuniform mesh resolves x near zero. Upwind differencing in x
    # and trapezoidal integration preserve positivity and the constant mode.
    x = np.linspace(0., 1., n+1)**2
    dx = np.diff(x)
    weights = .5*(np.r_[0., dx]+np.r_[dx, 0.])
    matrix = np.triu(.5*x[:, None]*weights[None, :], k=1)
    j = np.arange(n)
    matrix[j, j+1] += .5*x[:-1]**2*(1-x[:-1])/dx
    i = np.arange(n+1)
    matrix[i, i] = -matrix.sum(axis=1)
    assert np.max(abs(matrix.sum(axis=1))) < 2e-12
    # Integrate over s=v/d in [0,1]. Stiff dynamics are linear.
    generator = matrix*d
    if mode == 'sine':
        g = lambda s: np.sin((pi/2)*s)
        dg = lambda s: (pi/2)*np.cos((pi/2)*s)
    else:
        g = lambda s: np.cos(ROOT*(1-s))-np.cos(ROOT)
        dg = lambda s: ROOT*np.sin(ROOT*(1-s))
    solution = solve_ivp(
        lambda s, y: generator@y + dg(s)*x,
        (0., 1.), np.zeros(n+1), method='BDF', jac=generator,
        rtol=1.e-9, atol=1.e-11, t_eval=np.linspace(0., 1., 1001))
    assert solution.success
    g = g(solution.t)
    assert np.max(abs(solution.y[-1]-g)) < 3.e-8
    if mode == "sine":
        assert np.min(solution.y) > -1e-8
        assert np.max(solution.y-g) < 3e-8
    derivative = dg(solution.t)/d
    radiation = derivative + (weights@solution.y)/2
    return solution.t, derivative, radiation


def ratio(n, d):
    t, derivative, radiation = profiles(n, d, "sine")
    _, dg, forcing = profiles(n, d, "constrained")
    coefficient = simpson(forcing, x=t)/simpson(radiation, x=t)
    corrected = forcing-coefficient*radiation
    assert abs(simpson(corrected, x=t)) < 1e-12
    compact = (simpson((dg-coefficient*derivative)**2, x=t)
               /simpson(corrected**2, x=t))
    absorbed = simpson(derivative**2, x=t)
    incident = simpson(radiation**2, x=t)
    assert abs(absorbed*d*d - pi*pi/8) < 1.e-9
    return np.array([absorbed/incident, compact])


if __name__ == "__main__":
    print("Window   n=128 and n=256 scaled fractions [open, zero endpoint]")
    for d in (10, 100, 1000, 10000):
        small, large = (d*d*ratio(n, d) for n in (128, 256))
        bound = (d/(1+d/pi))**2
        print(d, small, large, "lower bound", bound)
        assert np.minimum(small, large).min() > bound-1.e-6
    target = np.array([pi**2, 4*ROOT**2])
    print("Predicted constants", target, "ratio", target[1]/target[0])
    assert np.max(abs(large/target-1)) < .01
    assert np.max(abs(large/small-1)) < .001
