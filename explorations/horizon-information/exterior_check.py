"""Checks for How much must a black hole absorb from a pulse of fixed duration?

The characteristic evolution below uses a massless scalar and an initially
Schwarzschild exterior of radius one. It tests the separate absorption
estimate. The other checks exercise identities and comparisons of the
interior proof. Numerical agreements are not rigorous error certificates.
"""
import numpy as np
import sympy as sp
from scipy.integrate import cumulative_simpson, cumulative_trapezoid, quad, solve_ivp, simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq


def schwarzschild(n, duration, amplitude=0.04, slow=False):
    # x=1/r from infinity to the original marginal sphere. Evolve U=tau/x.
    # Increase resolution near infinity for the long, low-frequency run.
    # The shift B changes sign inside the grid as the outer tube moves.
    y = np.linspace(0., 1., n+1)
    x = y*(0.03+0.97*y) if slow else y
    jac = 0.03 + 1.94*y if slow else np.ones_like(y)
    dx = 1./n

    def profile(v):
        # The shorter runs use zero-integral derivatives. The long pulse
        # can be compensated after T without affecting the earlier test.
        t = np.pi*v/duration
        return amplitude*np.sin(t)**6*(1 if slow else np.cos(t))

    def acc(y):
        integrate = cumulative_simpson if slow else cumulative_trapezoid
        return integrate(y*jac, dx=dx, initial=0.)

    def constraint(v, state):
        field, incident = state[:-1], state[-1]
        d = np.exp(-acc(x*field**2 / 2))
        mu = (incident + acc((x-1)*d*field**2/4))/d
        f = x*(1 + 2*mu) - 1
        b = d*f/2
        theta = profile(v) - acc(b*field)
        return d, f, b, theta

    def rhs(v, state):
        field = state[:-1]
        d, f, b, theta = constraint(v, state)
        br = -x*d*(1 + f)/2
        flow = b*x**2
        # Fourth-order finite differences in the interior with a mild
        # symmetric fourth-derivative filter. Both edges are outflow or tangent.
        ux = np.gradient(field, dx, edge_order=2)
        ux[2:-2] = (field[:-4] - 8*field[1:-3] +
                    8*field[3:-1] - field[4:])/(12*dx)
        ut = (br-x*b)*field - theta - flow*ux/jac
        filter_coeff = 0.04*np.abs((flow/jac)[2:-2]) if slow else 0.002
        ut[2:-2] -= filter_coeff*np.diff(field, n=4)/dx
        return np.r_[ut, profile(v)**2/2]

    sol = solve_ivp(rhs, (0., duration), np.zeros(n+2), method='DOP853',
                    t_eval=np.linspace(0., duration, 401), max_step=min(duration/70, (30 if slow else 12)*dx),
                    rtol=2e-10, atol=1e-13)
    assert sol.success
    absorbed, flux = [], []
    for v, state in zip(sol.t, sol.y.T):
        d, f, _, theta = constraint(v, state)
        interp = CubicSpline(x, np.array([d, f, theta]), axis=1)
        assert f[-1] >= -1e-12
        root = brentq(lambda z: interp(z)[1], 0., 1., xtol=1e-15) if f[-1] > 1e-14 else 1.
        absorbed.append((1/root - 1)/2)
        dtube, _, thtube = interp(root)
        flux.append(thtube**2/(2*dtube))
    fraction = absorbed[-1]/sol.y[-1, -1]
    residual = abs(simpson(flux, x=sol.t)-absorbed[-1])/sol.y[-1, -1]
    exponential = np.exp(-sol.t/4)
    trial = np.maximum(1., 2*sol.t)
    polynomial = ((1 - np.sqrt(sol.t/(2*trial))) / np.cosh(np.log(trial)))**2
    assert np.min(absorbed - sol.y[-1]*np.maximum(exponential, polynomial)) > -1e-11
    return fraction, residual



def symbolic():
    # Derive the EF null, angular and scalar equations from the metric.
    v, r = sp.symbols("v r", positive=True)
    d, b, phi = [sp.Function(s)(v, r) for s in ("D", "B", "phi")]
    coords = (v, r)
    g = sp.Matrix([[2*b*d, d], [d, 0]])
    inverse = g.inv()
    gamma = lambda a,i,j: sum(inverse[a,k]*(g[k,j].diff(coords[i]) +
                g[i,k].diff(coords[j]) - g[i,j].diff(coords[k]))/2 for k in range(2))
    l = [1,-b]
    along = lambda a: a.diff(v)-b*a.diff(r)
    grad = inverse*sp.Matrix([phi.diff(v), phi.diff(r)])
    laplacian = sum((d*r**2*grad[i]).diff(coords[i]) for i in range(2))/(d*r**2)
    nabla = [along(sp.sympify(l[a])) + sum(gamma(a,i,j)*l[i]*l[j]
             for i in range(2) for j in range(2)) for a in range(2)]
    tau = r*phi.diff(r)
    assert sp.simplify(gamma(1,1,1)-d.diff(r)/d) == 0
    for a in range(2):
        assert sp.simplify(nabla[a]-(along(d)/d-b.diff(r))*l[a]) == 0
    assert sp.simplify(along(tau)-b.diff(r)*tau+along(phi)-d*r*laplacian/2) == 0
    assert sp.simplify((r*along(phi)).diff(r)-b*phi.diff(r)-d*r*laplacian/2) == 0
    # Differentiate the mass after substituting angular and null equations.
    q, q0 = sp.symbols("q q0")
    m0 = sp.Function('m0')(r)
    mu = b*r/d + r/2 - m0
    br = (d*(q-1)/2-b)/r
    substitutions = {
        m0.diff(r): q0/2,
        b.diff(r): br,
        b.diff(v): b*along(d)/d+r*along(phi)**2/2,
        d.diff(r): d*tau**2/(2*r)
    }
    assert sp.simplify(mu.diff(r).subs(substitutions)-(q-q0)/2+b*tau**2/(2*d)) == 0
    assert sp.simplify(mu.diff(v).subs(substitutions).subs(substitutions)
                       -(r**2*along(phi)**2-b**2*tau**2)/(2*d)) == 0


def collar():
    b, rp = 0.5, 0.52
    # Smoothly varying radial derivatives. These profiles test constraints on
    # an ingoing segment. They are not claimed to arise from exterior data.
    for j in [4, 7, 10, 14]:
        lam = np.sqrt(2)*np.exp(-j*np.pi/2)
        for slope in [-40., -0.5, 0., 0.5, 40.]:
            # phi=slope*log(r/rp), D=(r/rp)**(slope**2/2), entry D=1
            def integrand(r):
                z = slope*np.log(r/rp)
                d = (r/rp)**(slope*slope/2)
                h = np.exp(-z)*(3 - np.cos(2*z)+np.sin(2*z))/2
                assert d*h <= 1+1e-13
                return d*((r-b)*(3*r-b) + lam**2*h)/2

            for r in np.linspace(b, rp, 12):
                rb = rp*((rp-b)**2+lam**2)/2 - quad(integrand, r, rp, epsabs=1e-17)[0]
                assert rb >= r*((r-b)**2+lam**2)/2 - 1e-15
        # Rescaled travel time with a constant shifted gap, C=1.
        for mass in (0., lam**2, lam):
            ell = np.sqrt(lam**2 + 2*mass/b)
            # Set r=b+ell*tan(y) to avoid an increasingly narrow peak.
            def density(y):
                r = b + ell*np.tan(y)
                return 1/(np.sin(y)**2 + np.cos(y)**2*(lam**2+2*mass/r)/ell**2)
            scaled = 2*quad(density, 0, np.arctan((rp-b)/ell), epsabs=1e-13)[0]
            if j == 14:
                assert abs(scaled-np.pi) < 0.005
            if mass == 0:
                assert abs(scaled-2*np.arctan((rp-b)/lam)) < 1e-13


if __name__ == "__main__":
    symbolic()
    collar()
    print("Characteristic identities and scalar-weighted delay checks passed.")
    print("duration   exp        polynomial   fraction    resolution change   flux residual")
    for t in [1, 4, 12]:
        coarse, err0 = schwarzschild(128, t)
        fine, err = schwarzschild(256, t)
        assert abs(fine-coarse) < 1e-6
        assert err < min(3e-6, 0.40*err0)
        poly = 0.25/np.cosh(np.log(2*t))**2
        print(f"{t:>8}  {np.exp(-t/4):.3e}  {poly:.3e}    {fine:.7f}       {abs(fine-coarse):.2e}          {err:.2e}")

    t = 60
    coarse, err0 = schwarzschild(256, t, amplitude=0.01, slow=True)
    fine, err = schwarzschild(512, t, amplitude=0.01, slow=True)
    poly = 0.25/np.cosh(np.log(2*t))**2
    assert abs(fine-coarse) < 3e-5
    assert err < min(4e-6, 0.25*err0)
    assert poly > 200*np.exp(-t/4)
    print(f"{t:>8}  {np.exp(-t/4):.3e}  {poly:.3e}    {fine:.7f}       {abs(fine-coarse):.2e}          {err:.2e}")
