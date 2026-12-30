"""Stand-alone pressure-coordinate shooting and adjoint, no imports from original."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy import __version__

s = 1 / 3
tol = 2e-12
a = 1e-9


def solve(f, l, r, initial):
    result = solve_ivp(
        f,
        (l, r),
        initial,
        method="DOP853",
        rtol=tol,
        atol=tol * 0.003,
        dense_output=True,
        max_step=0.04,
    )
    assert result.success
    return result.sol


def f(x, z, h, j):
    u, v, y = z[:3]
    p = h * (1 - x)
    e = 1 + p / s + j
    w = e + p
    E = 1 / (1 - 2 * v)
    g = (v + u * p) * E
    b = h / (w * g)
    return b * np.array(
        [
            2 * u,
            u * e - v,
            -w * (g * g + (4 * v + 2 * u * p) * E)
            + (3 - 2 * g - u * w * E) * y
            - y * y / (s * w),
        ]
    )


def init(h, j):
    e = 1 + h / s + j
    w = e + h
    u = 2 * h * a / (w * (e / 3 + h))
    return np.array([u, u * e / 3, 3 * s * w])


def sample(h, jumps=(), rapid=False):
    j = sum(d for t, d in jumps)
    z = init(h, j)
    l = a
    for t, d in sorted(jumps, reverse=True) + [(0, 0)]:
        r = 1 - t / h
        assert l < r
        z = solve(lambda x, z: f(x, z, h, j), l, r, z)(r)
        if rapid and t:
            u, v, y = z
            g = (v + u * t) / (1 - 2 * v)
            wi = 1 + t + t / s + j
            z[2] /= 1 + y * (1 / (wi - d) - 1 / wi) / g
        l = r
        j -= d
    return z


def critical(h0, ds=(), rapid=False):
    p = brentq(
        lambda h: sample(h, ds, rapid)[2],
        max(0.94 * h0, max((t * 1.000001 for t, d in ds), default=0)),
        1.08 * h0,
        xtol=1e-14,
    )
    return p, sample(p, ds, rapid)[1]


def audit(h):
    # propagate sensitivity to central pressure along the critical background
    d = 1e-18j
    z0 = init(h + d, 0)
    b = solve(lambda x, z: f(x, z, h + d, 0), a, 1, z0)
    u, v, y = b(1).real
    dh = b(1).imag / d.imag
    # Adaptive integration of complex variables may neglect imaginary errors; verify using real differences.
    dh2 = (sample(h + 1e-5 * h) - sample(h - 1e-5 * h)) / (2e-5 * h)
    ratio = dh[1] / dh[2]

    def adj(x, p):
        z = b(x).real
        J = np.array([f(x, z + row, h, 0).imag / d.imag for row in np.eye(3) * d])
        return -J @ p

    lam = solve(adj, 1, a, [0, 1, -ratio])

    def ker(frac):
        x = 1 - frac
        z = b(x)
        u, v, y = z.real
        # uniform intercept rescaling up to a jump and projection onto adjoint at that jump
        D = np.array([-u, 0, y]) - h * z.imag / d.imag
        k = lam(x) @ D
        slope = lam(x) @ (f(x, z.real, h, d).imag / d.imag)
        return k, slope

    ff = np.unique(
        np.r_[
            np.linspace(0.0001, 0.9999, 301),
            np.geomspace(1e-7, 0.01, 51),
            1 - np.geomspace(1e-7, 0.01, 51),
        ]
    )
    kk, gg = np.array([ker(t) for t in ff]).T
    idx = np.argmin(kk)
    print("s,h,C,R,dhC,dhY,dh check", s, h, v, u**0.5, dh[1], dh[2], max(abs(dh - dh2)))
    print(
        "grid,min,fmin,Khalf,sign changes in g,root fraction,nonneg",
        len(kk),
        kk[idx],
        ff[idx],
        ker(0.5)[0],
        np.sum(gg[1:] * gg[:-1] < 0),
        brentq(lambda t: ker(t)[1], 0.01, 0.75),
        np.sum(kk >= 0),
    )
    print(
        "K by increasing pressure",
        *[
            float(ker(t)[0])
            for t in [0.001, 0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 0.999]
        ],
    )
    print("K/core(x^1.5)", *[float(ker(1 - x)[0] / x**1.5) for x in [1e-3, 1e-5, 1e-7]])
    print("K/surface(f)", *[float(ker(x)[0] / x) for x in [1e-3, 1e-5, 1e-7]])
    if tol == 2e-12:
        assert len(kk) == 401 and np.sum(gg[1:] * gg[:-1] < 0) == 1
        print(
            "half rapid,slow J=.0001",
            *[(critical(h, [(0.5 * h, 1e-4)], r)[1] - v) / 1e-4 for r in [True, False]],
        )
        print(
            "tiny core slow f=.999 J=.0001",
            (critical(h, [(0.999 * h, 1e-4)])[1] - v) / 1e-4,
        )
    if s == 1 / 3:
        for t in [0.5, 0.99, 0.999]:
            print(
                "forward f",
                t,
                *[(critical(h, [(t * h, j)])[1] - v) / j for j in [1e-3, 1e-4, 1e-5]],
            )
        if tol <= 2e-12:
            assert abs(v - 0.270733651305) < 1e-10
            assert abs(ker(0.5)[0] + 0.007113687378) < 1e-10
            secant = (critical(h, [(0.999 * h, 1e-4)])[1] - v) / 1e-4
            assert abs(secant + 3.50538e-7) < 1e-9
        rays = [(0.1, 0.25), (0.5, 1), (0.9, 0.7)]
        print(
            "multijump expected",
            sum(w * ker(t)[0] for t, w in rays),
            "symmetric checks",
            *[
                (
                    critical(h, [(t * h, j * w) for t, w in rays])[1]
                    - critical(h, [(t * h, -j * w) for t, w in rays])[1]
                )
                / (2 * j)
                for j in [1e-3, 1e-4, 1e-5]
            ],
        )

        # reconstruct T via linear equation using unperturbed background
        def logT(x, q):
            u, v, y = b(x).real
            p = (1 - x) * h
            w = 1 + p + p / s
            g = (v + u * p) / (1 - 2 * v)
            return [h / (w * g) * (g - 3 + y / (s * w))]

        m = solve(logT, a, 1, [0])
        print("Tmin from 2001 nodes", np.exp(m(np.linspace(a, 1, 2001)).min()))


if __name__ == "__main__":
    print("scipy", __version__)
    for tol, a in [(2e-10, 1e-8), (2e-12, 1e-10), (2e-13, 1e-11)]:
        print("tol,a", tol, a)
        for s, p0 in [(0.01, 0.12), (0.1, 0.72), (1 / 3, 1.27), (0.6, 1.62), (1, 2.03)]:
            h, c = critical(p0)
            audit(h)
