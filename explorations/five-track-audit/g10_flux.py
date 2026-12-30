"""Independent variational shooting in radius with regular displacement and flux."""

from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from numpy import exp, sqrt

s = 1 / 3


def flux(h, jumps):
    d = sum(w for t, w in jumps)
    e = 1 + h / s + d
    r = 1e-6
    y = [e * r**3 / 3, h - (e + h) * (e / 3 + h) * r**2 / 2, 0, r**3, 3 * s * (e + h)]
    Tmin = 1.0
    for cut, w in sorted(jumps, reverse=True) + [(0, 0)]:

        def ode(r, y):
            m, p, nu, z, J = y
            v = m / r
            q = sqrt(1 - 2 * v)
            e = 1 + p / s + d
            H = e + p
            g = (v + r * r * p) / q**2
            G = g * g + (4 * v + 2 * r * r * p) / q**2
            b = H * exp(3 * nu) / (q * r**3)
            return [r * r * e, -H * g / r, g / r, J / (s * b * r), -b * G * z / r]

        def level(r, y):
            return y[1] - cut

        level.terminal = True
        level.direction = -1
        sol = solve_ivp(
            ode,
            (r, 2),
            y,
            rtol=tol,
            atol=tol * 1e-4,
            events=level,
            method="RK45",
            max_step=0.005,
        )
        assert sol.status == 1
        Tmin = min(Tmin, min(sol.y[3] * exp(sol.y[2]) / sol.t**3))
        r = sol.t[-1]
        y = sol.y[:, -1]
        d -= w
    return y[0] / r, y[4], Tmin


def marginal(h, jumps):
    p = brentq(
        lambda a: flux(a, jumps)[1],
        max([1.23] + [t + 1e-7 for t, w in jumps]),
        1.32,
        xtol=1e-14,
    )
    return p, *flux(p, jumps)


for tol in (2e-11, 2e-13):
    h, C, _, T = marginal(1.27, [])
    print("tol h C Tmin", tol, h, C, T)
    print("surface flux h +/-1e-4", flux(h - 1e-4, [])[1], flux(h + 1e-4, [])[1])
    for ray in [[(0.5, 1)], [(0.999, 1)], [(0.1, 0.25), (0.5, 1), (0.9, 0.7)]]:
        for j in [1e-3, 1e-4]:
            pp, c, J, t = marginal(h, [(u * h, j * w) for u, w in ray])
            print(ray, "j secant minT flux", j, (c - C) / j, t, J)

            if ray == [(0.999, 1)] and j == 1e-4:
                assert abs((c - C) / j + 3.50538e-7) < 1e-9
