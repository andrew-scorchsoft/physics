"""Finite-time contrast for Gravity 12's two input splines, before smoothing.

Numerical checks only. Run with assertions enabled, NumPy, SymPy and SciPy.
Uses the repository's exact input data and a separate frequency calculation.
The third harmonic was chosen after a short exploratory scan of this pair.
"""
from math import pi
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.integrate import cumulative_trapezoid, simpson, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import roots_legendre
from sympy import lambdify


ROOT = Path(__file__).resolve().parents[2]
PROBES = run_path(str(ROOT/"papers/gravity/gravity-12/probes.py"))
VERIFY = run_path(str(ROOT/"explorations/stable-shear/verify.py"))


def potential(model, z):
    """Obtain V=b''/b from b'=F/(1-a b²) marching from the boundary."""
    _, a, cells = model
    b = cells[0][2].gens[0]
    knots = [float(c[1]) for c in cells[:-1]]
    pieces = [lambdify(b, (C.as_expr(), F.as_expr()/(1-a*b**2)), "math")
              for _, _, C, F in cells]

    def coeff(x):
        return pieces[np.searchsorted(knots, x)](x)

    sol = solve_ivp(lambda t, y: [coeff(y[0])[1]], (0, z[-1]), [0.], t_eval=z,
                    method="DOP853", rtol=5e-14, atol=2e-15, max_step=.025)
    assert sol.success
    x = sol.y[0]
    C, v = np.array([coeff(xi) for xi in x]).T
    return v*(2*float(a)*v/(1-float(a)*x*x)-x*C)


def response(V, dx):
    """Retarded kernel r(2u) sampled on u = 0, dx, ... .

    See Avdonin, Mikhaylov & Rybkin, doi:10.1007/s00220-007-0315-2, Sec. 2.
    For u=(t+z)/2 and v=(t-z)/2 the tail behind the incident delta satisfies
    w_uv = -V(u-v) w, w(u,u)=0, w(u,0)=-integral_0^u V / 2.
    At the boundary r(2u)=w_z=w_u, found by integration along v.
    """
    front = -.5*cumulative_trapezoid(V, dx=dx, initial=0.)
    q = 1 - .5*dx**2*V
    p = np.cumprod(q)
    w = np.zeros_like(V)
    r = -.5*V
    for i in range(1, len(V)):
        if i > 1:
            # Diamond rule, potential times the mean on the two side corners.
            # w[i,j] = q[i-j]*(w[i,j-1]+w[i-1,j])-w[i-1,j-1].
            # Divide by the cumulative product to sum one row in a single pass.
            prod = p[i-1]/p[i-2::-1]
            tmp = q[i-1:0:-1]*w[1:i]-w[:i-1]
            w[1:i] = prod*(front[i]+np.cumsum(tmp/prod))
        w[0] = front[i]
        r[i] -= dx*(.5*V[i]*w[0]+np.sum(V[i-1:0:-1]*w[1:i]))
    return r


def vacuum(d, a):
    """||j'||²/||j||² for j proportional to cos(x) - a cos(3x), x=pi*t/(2d)."""
    return pi**2*(1+9*a*a)/(4*d*d*(1+a*a))


def causal(models, dx):
    z = np.arange(round(12/dx)+1)*dx
    pair = np.array([response(potential(m, z), dx) for m in models])
    assert np.max(abs(np.diff(pair[:, z <= .9], axis=0))) < 1e-10
    r = CubicSpline(z, pair, axis=1)
    x = np.linspace(0., 1., 4097)

    def work(d, a):
        # Minus derivative of normalised rate autocorrelation at lag 2dx,
        # differentiated with respect to x, where d is the half-duration.
        weight = (pi*(1-x)*(np.sin(pi*x)+3*a*a*np.sin(3*pi*x))
                  -1.5*a*(np.cos(pi*x)-np.cos(3*pi*x)))/(1+a*a)
        assert abs(simpson(weight, x=x)-1) < 1e-10
        return vacuum(d, a)+simpson(weight*r(d*x), x=x, axis=1)
    return work


def spectrum(model, order):
    """Shoot inward-wave data from the horizon using G12's radial integrator."""
    x, w = roots_legendre(order)
    g = PROBES["geometry"](*model)
    edges = [0, .05, .25, .75, 1.5, 2.5, 4, 6, 8, 10, 12, 14, 16]
    out = []
    for lo, hi in zip(edges, edges[1:]):
        freq = lo + (1+x)*.5*(hi-lo)

        def rhs(y, b, V, reg):
            D, W = y.reshape((2, -1))
            return np.concatenate((W, V*D-2j*freq*W))

        initial = np.zeros(2*order, dtype=complex)
        initial[:order] = 1.
        J = PROBES["integrate"](g, initial, rhs)[:order]
        # Canonical flux gives R = omega²/|J(0)|². Subtract its known UV terms.
        out.append((freq, w*.5*(hi-lo), freq**2/np.abs(J)**2-freq**2+float(model[1])))
    return np.hstack(out)


def spectral(models, order):
    f, w, first = spectrum(models[0], order)
    _, _, second = spectrum(models[1], order)
    remainder = np.stack((first, second))

    def work(d, a, cutoff=16):
        u = d*f

        def transform(n):
            return np.sinc(u/pi-n/2)+np.sinc(u/pi+n/2)

        weight = d*w*(transform(1)-a*transform(3))**2/(pi*(1+a*a))
        return vacuum(d, a)-float(models[0][1])+remainder@(weight*(f < cutoff))
    return work


def contrast(work, d, a):
    first, second = work(d, a)
    return second-first


def crossing(work, a):
    return brentq(lambda d: contrast(work, d, a)-.020, 10, 12)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to run the checks")
    _, rows = VERIFY["profiles"]()
    models = [(h, VERIFY["a"], cells) for h, cells in zip(VERIFY["hs"], rows)]
    shapes = (0., .15)
    coarse, medium, fine = [causal(models, dx) for dx in (.01, .005, .0025)]
    low_order, high_order = [spectral(models, n) for n in (20, 32)]

    def extrapolated(d, a):
        return (4*fine(d, a)-medium(d, a))/3

    print("d        a     E(I)         E(II)        gap          16 pi G4 times raw gap")
    for d, a in [(6., 0.), (10., 0.), (10.8, 0.), (10.8, .15), (12., 0.)]:
        e = extrapolated(d, a)
        freq = high_order(d, a)
        assert np.max(abs(e-freq)) < 1e-7
        assert np.max(abs(freq-low_order(d, a))) < 1e-7
        assert np.max(abs(freq-high_order(d, a, 8))) < 1e-6
        gap = e[1]-e[0]
        norm = pi**2*(1+a*a)/(16*d*(1+a/3)**2)
        print(f"{d:4.1f}    {a:.2f}  {e[0]:.9f}  {e[1]:.9f}  {gap:.9f}  {norm*gap:.9f}")
    assert contrast(extrapolated, 10.8, 0.) < .020 < contrast(extrapolated, 10.8, .15)
    print("a      d at gap 0.020, time grids .01/.005/.0025, extrapolated, frequency")
    for a in shapes:
        roots = [crossing(work, a) for work in (coarse, medium, fine, extrapolated, high_order)]
        print(f"{a:.2f}", *(f"{x:.8f}" for x in roots))
        assert abs(roots[-1]-roots[-2]) < 1e-5
        assert 3.8 < (roots[0]-roots[1])/(roots[1]-roots[2]) < 4.2
