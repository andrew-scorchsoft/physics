"""Reproduce the checks in events.md with Python, SymPy, mpmath and SciPy."""

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import expit


def symbolic_checks():
    """Use independent symbols for a general affine radial profile and its jets."""
    r, s, p, q, lam = sp.symbols("R S p q Lambda", nonzero=True)
    h = 1 - lam * r**2

    def deriv(expr):
        return sp.diff(expr, r)*p + sp.diff(expr, s)*h + sp.diff(expr, p)*q

    vp = 2*r/s
    m = (r - lam*r**3/3 - s*p)/2
    f = 1 - 2*m/r - lam*r**2/3
    fr = 2*m/r**2 - 2*lam*r/3  # partial derivative at fixed v
    mv = deriv(m)/vp
    momentum = r*f
    for residual in (
        p - vp*f/2,
        deriv(vp) + fr*vp**2/2,
        mv + s**2*q/(4*r),
        mv*vp**2/r**2 + q/r,
        deriv(momentum**2)/p - 2*h*momentum + 8*r*mv,
        -2/(vp*r) + s/r**2,
    ):
        assert sp.simplify(residual) == 0, residual
    a, hubble, hdot = sp.symbols("a H Hdot", positive=True)
    slope = (hubble*r - 1)/a
    cosmic_derivative = (sp.diff(slope, a)*a*hubble + sp.diff(slope, hubble)*hdot
                         + sp.diff(slope, r)*(hubble*r - 1))
    assert sp.simplify(cosmic_derivative/a - r*hdot/a**2) == 0
    print("Symbolic checks passed for the null, affine, stress and flux equations.")


def crossing():
    # Route 1. Direct density integral with arbitrary precision.
    mp.mp.dps = 45
    mean = lambda y: mp.quad(lambda u: 1/mp.sqrt(1+u**3), [0, y])/y
    y = mp.findroot(lambda u: mean(u) - 1/mp.sqrt(3), (2, 4))
    # Route 2. Integrate a(t)/a(t+s) directly with H_Lambda = 1 and
    # a(t) = sinh(3t/2)^(2/3). Factoring exponentials prevents overflow.
    def radius_time(t):
        def ratio(s):
            return np.exp(-s)*(np.expm1(-3*t)/np.expm1(-3*(t+s)))**(2/3)
        return quad(ratio, 0, np.inf, epsabs=2e-14, epsrel=2e-14)[0]

    t = brentq(lambda t: radius_time(t) - 1/np.sqrt(3), 0.01, 2.0, xtol=1e-14)
    y_time = np.sinh(1.5*t)**(-2/3)
    assert abs(y_time - float(y)) < 4e-13
    assert abs(float(y) - 2.790149691437208) < 1e-14
    print(f"Threshold y = {mp.nstr(y, 18)}, cosmic-time route = {y_time:.15g}")
    print(f"rho_dust/rho_vac = {float(y**3):.12g}, Omega_vac = {float(1/(1+y**3)):.12g}")


# Independent numerical construction, in units H_Lambda = 1, with a = 1/y.
LAMBDA = 3.0
RN = 1/np.sqrt(LAMBDA)
Y0 = 8.0


def dust_radius(y):
    return quad(lambda u: 1/np.sqrt(1+u**3), 0, y, epsabs=1e-14, epsrel=1e-13)[0]/y


def check_record(yb):
    """Attach a smooth future to the dust history and trace the outer ray back."""
    rb = dust_radius(yb)
    assert rb < RN
    p = yb*(np.sqrt(1+yb**3)*rb - 1)
    b = quad(lambda y: 1/(y*y*np.sqrt(1+y**3)), yb, Y0)[0]
    gap = RN-rb
    width = gap/p  # any smooth taper reduces growth below the available gap
    c = 1e-4

    def taper(x):
        if x <= 0:
            return 1.0, 0.0
        if x >= 1:
            return 0.0, 0.0
        weight = expit(1/x - 1/(1-x))
        return weight, -weight*(1-weight)*(1/x**2 + 1/(1-x)**2)

    def ode(u, state):
        y, cosmic_r, r, s, _ = state
        hubble = np.sqrt(1+y**3)
        slope = y*(hubble*cosmic_r - 1)
        return [-y**2*hubble, slope, slope*taper((u-b)/width)[0],
                1-LAMBDA*r*r, 2*r/s]

    grid = np.r_[b*np.linspace(0, 1, 3001)**1.5, np.linspace(b, b+width, 2001)[1:]]
    r0 = dust_radius(Y0)
    solution = solve_ivp(ode, (0, grid[-1]), [Y0, r0, r0, c, 0], t_eval=grid,
                         method="DOP853", rtol=2e-13, atol=2e-15, max_step=width/12)
    assert solution.success
    y, cosmic_r, r, s, v = solution.y
    weights, derivs = np.array([taper((u-b)/width) for u in grid]).T
    cosmic_p = y*(np.sqrt(1+y**3)*cosmic_r - 1)
    rp = cosmic_p*weights
    rpp = -1.5*y**5*cosmic_r*weights + cosmic_p*derivs/width
    mass = (r - LAMBDA*r**3/3 - s*rp)/2
    mv = -s*s*rpp/(4*r)
    endpoint = 3000
    assert abs(r[endpoint]-rb) < 2e-12 and abs(rp[endpoint]-p) < 2e-10
    assert np.all(np.diff(v) > 0) and mass.min() > 0 and mv.min() >= 0
    assert np.all(np.diff(mass) >= -1e-12)
    assert r[-1] < RN and 9*LAMBDA*mass[-1]**2 < 1
    # Independently check the flux using physical dust density and dm/dv.
    m_interp = CubicSpline(v, mass)
    seen = slice(5, endpoint-5)
    dust_kk = (3/(8*np.pi))*y[seen]**5
    vaidyakk = m_interp(v[seen], 1)*(2*r[seen]/s[seen])**2/(4*np.pi*r[seen]**2)
    np.testing.assert_allclose(vaidyakk, dust_kk, rtol=2e-7)
    # Solve for the final black-hole root independently of the affine profile.
    final_root = brentq(lambda z: 1-2*mass[-1]/z-LAMBDA*z*z/3, mass[-1], RN,
                        xtol=1e-15)
    assert abs(final_root - r[-1]) < 1e-10

    def ray(advanced, state):
        radius, _, alpha = state
        m = m_interp(advanced)
        return [0.5*(1-2*m/radius-LAMBDA*radius**2/3), alpha,
                alpha*(m/radius**2-LAMBDA*radius/3)]

    # alpha = d(affine parameter)/dv. Check both the ray and its affine scale.
    back = solve_ivp(ray, (v[-1], v[0]), [final_root, grid[-1], s[-1]/(2*final_root)],
                     t_eval=v[::-1], method="DOP853", rtol=1e-12, atol=1e-14,
                     max_step=(v[-1]-v[0])/500)
    assert back.success
    err = np.max(np.abs(back.y[:2, ::-1] - np.array([r, grid])))
    assert err < 2e-9
    j = s[endpoint]-c
    lower = (j*p)**2/(4*(RN**2-rb**2))
    peak = mv[endpoint:].max()
    assert peak > lower
    print(f"y_b = {yb:.4f}   R_b/R_N = {rb/RN:.8f}   max ray error = {err:.2g}"
          f"   lower = {lower:.7g}   sampled peak = {peak:.7g}")


if __name__ == "__main__":
    symbolic_checks()
    crossing()
    for endpoint_density in (4.0, 3.0, 2.80, 2.791):
        check_record(endpoint_density)
