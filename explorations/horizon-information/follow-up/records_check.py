"""Synthetic checks for the G26 follow-up. Run with Python, NumPy and SciPy.

H_Lambda = 1, a = 1/y and initial dust epoch y0=8. These tests use no data.
At the endpoint s=J we evaluate a limiting comparison, not a physical mass.
"""

from math import sqrt, inf
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import expit, hyp2f1

N = 1/sqrt(3)
Y0 = 8.0


def radius(y):
    return hyp2f1(0.5, 1/3, 4/3, -y**3)


def scale(y):
    return 1 / (y**2 * sqrt(1 + y**3))


def state(y):
    r = radius(y)
    p = y * (sqrt(1 + y**3)*r - 1)
    j = quad(lambda z: (1 - 3*radius(z)**2)*scale(z), y, Y0,
             epsabs=1e-15, epsrel=1e-13)[0]
    u = 3*j*j*y**5/8
    B = (2*N/3 - (r-r**3) + j*p) / 2
    return r, p, j, u, B


def interval_test():
    # A strict dust record at four cuts, same affine spacing and radii in both
    # experiments. Integrate a smoothed tangent envelope interval by interval.
    ys = [Y0, 5., 4., 3.]
    radii = [radius(y) for y in ys]
    lengths = [quad(scale, y, z)[0] for z, y in zip(ys, ys[1:])]
    d = np.diff(radii)/lengths
    slopes = [1.25*d[0], *(0.5*(d[:-1]+d[1:])), 0.]
    assert all(slopes[i] > v > slopes[i+1] for i, v in enumerate(d))

    def piece(x, z, length):
        return length * (1 - x*x - x*z - z*z)

    def one_run(fraction):
        exact, rounded = 0., 0.
        for i, length in enumerate(lengths):
            x, z = radii[i:i+2]
            left, right = slopes[i:i+2]
            t = (z-x-right*length)/(left-right)
            crest = x+left*t
            exact += piece(x, crest, t) + piece(crest, z, length-t)
            w = fraction*min(t, length-t)
            # Smooth symmetric decrease of the derivative across the corner.
            def curve(tau, v):
                switch = expit(1/(1-tau) - 1/(1+tau)) if abs(tau) < 1 else float(tau > 0)
                return [w*(left+(right-left)*switch), w*(1-3*v[0]**2)]

            a, b = crest-left*w, crest+right*w
            sol = solve_ivp(curve, (-1., 1.), [a, 0.], rtol=2e-12,
                            atol=2e-15, max_step=0.0125, method='DOP853')
            assert sol.success
            assert abs(sol.y[0, -1]-b) < 1e-12 and abs(b+right*(length-t-w)-z) < 1e-13
            rounded += piece(x, a, t-w) + sol.y[1, -1] + piece(b, z, length-t-w)
        return rounded-exact

    errors = [one_run(f) for f in (0.5, 0.25, 0.125)]
    assert 0 < errors[2] < errors[1]/3 < errors[0]/9
    r, p, j, _, _ = state(ys[-1])
    continuous_lower = (j*p)**2/(4*(N*N-r*r))
    assert abs(continuous_lower-0.02130297) < 1e-8
    assert slopes[-1] == 0.
    print('D85 smoothed J excess:', *(f'{e:.6g}' for e in errors))
    print(f'Unrestricted final cost 0, continuous dust cost > {continuous_lower:.8f}')


def ramp_parts(u, B, A, F=inf):
    # For the backwards check parameterise the last ramp by the mass remaining.
    assert u < F and u*u/(2*A) < B
    peak = min(F, sqrt(A*B+u*u/2))
    up = (peak-u)/A
    hold = max(0., (B-(2*peak*peak-u*u)/(2*A))/peak)
    down = peak/A
    return [(up, u, A), (hold, peak, 0.), (down, peak, -A)]


def residual(y, A, F=inf, forward=False):
    r, p, j, u, B = state(y)
    parts = ramp_parts(u, B, A, F)
    if forward:
        # Second method: integrate radius and momentum from the measured cut
        # without inserting the mass antiderivative into the ray equation.
        z = [r, j*p]
        for width, height, slope in parts:
            if not width:
                continue

            def motion(t, v):
                return [v[1]/(2*v[0]),
                        (1-3*v[0]**2)*v[1]/(2*v[0])-2*(height+slope*t)]
            sol = solve_ivp(motion, (0., width), z, method='RK45',
                            atol=1e-14, rtol=2e-12)
            assert sol.success
            z = sol.y[:, -1]
        return N-z[0]

    # Backwards from the double root. Set W=N-R to avoid subtracting close
    # radii inside the right hand side and integrate W in reversed time.
    w = 0.
    rem = 0.
    for width, height, slope in reversed(parts):
        if not width:
            continue
        end = height+slope*width

        def back(t, v):
            mass_left = rem + end*t - slope*t*t/2
            # g(N)-g(N-W) = W^2/N - W^3, Lambda=3.
            return [(mass_left - 0.5*v[0]**2*(1/N-v[0]))/(N-v[0])]
        sol = solve_ivp(back, (0., width), [w], method='DOP853',
                        atol=1e-16, rtol=2e-13)
        assert sol.success
        w = sol.y[0, -1]
        rem += (end+height)*width/2
    assert abs(rem-B) < 1e-14
    return N-r-w


def ramp_test():
    crossing = brentq(lambda y: radius(y)-N, 2., 3., xtol=1e-14)
    _, _, _, u_star, B0 = state(crossing)
    C = B0**1.5/N
    D = B0*u_star/(2*N) + B0**3/(2*N**3)
    print('D86 triangular pulse: A, limiting cut gap, second coefficient, shooting error')
    for A in (1e2, 1e4, 1e6):
        ys = [brentq(lambda y: residual(y, A, forward=f), crossing, 3., xtol=1e-14)
              for f in (False, True)]
        gaps = [N-radius(y) for y in ys]
        err = abs(gaps[0]-gaps[1])
        second = A*(gaps[0]-C/sqrt(A))
        print(f'{A:.0e}  {gaps[0]:.11g}  {second:.10g}  {err:.3g}')
        assert err < 1e-12 and second > 0
    print(f'Predicted coefficients {C:.10g}, {D:.10g}')
    assert abs(second/D-1) < 2e-4

    print('Trapezoid: a, X, scaled peak, limit, shooting error')
    for a in (1.2, 2., 10.):
        target = 1/(1+sqrt(1-1/a))
        for x in (1e-4, 1e-5, 1e-6):
            y = brentq(lambda z: radius(z)-N+x, crossing, 3., xtol=1e-14)
            A = a*B0**3/(N*N*x*x)
            roots = [brentq(lambda f: residual(y, A, f*B0**2/(N*x), mode),
                            0.35, 1.0, xtol=2e-12) for mode in (False, True)]
            err = abs(roots[0]-roots[1])
            print(f'{a:5.2f}  {x:.0e}  {roots[0]:.8f}  {target:.8f}  {err:.2g}')
            assert err < 2e-8
        assert abs(roots[0]-target) < 2e-5


if __name__ == '__main__':
    interval_test()
    ramp_test()
