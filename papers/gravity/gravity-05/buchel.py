"""Homogeneous growth rates in Buchel's conformal-order backgrounds.

Run python buchel.py with NumPy and SciPy to regenerate buchel.csv.
Reference: A. Buchel, Phys. Rev. D 103, 026008, arXiv:2011.11509v2,
equations (2), (16)-(20), (31), (100), (104)-(109), table on page 9
and figures 8 and 11. Units L=r_h=1. No tabulated profiles are loaded.

The quartic coupling b_B<0 is distinct from the radial coordinate x.
Use a=-1/b_B, f=chi/sqrt(a), p=f_x, U=-6+a(2 f^2-f^4). The a=0
calculation is the limiting rescaled problem. Substituting chi=0 at
fixed quartic coupling would give a different fluctuation potential.
In areal gauge ds^2=x^(-2)[-g dt^2/q^2+dx^2/g+dX^2+dY^2] one has

  (log q)_x = a x p^2/4,   g_x = (3g+U/2)/x+g (log q)_x,
  g p_x = 4 f (1-f^2)/x^2-(g+U/2)p/x.

Set q(0)=1 by a time rescaling after shooting. At fixed zero spatial
momentum the constrained mode psi=delta chi/x obeys

  -(v psi_x)_x + W psi = -Omega^2 psi/v,   v=g/q=dx/dz,
  W = 2v/x^2-v_x/x+(4-12 f^2)/(q x^2) - a x^2 (v p^2/x)_x / 2.

This uses the potential Hessian and the metric response without dividing
by p. At a=0, v=1-x^3 and v W is Buchel's Eq. (107). A positive value
of sigma=Omega/gamma, gamma=4 pi T, means instability in the e^(-i omega t)
convention. The CSV also reports Omega/(2 pi T)=2 sigma.

We locate negative eigenvalues twice. A centred Dirichlet discretisation
in optical distance z first estimates the rates. Its estimates only bracket
roots for a separate two-ended shooting calculation in x with a regular
UV solution and an ingoing horizon solution. The tests are numerical
convergence checks, not interval enclosures. They do not exclude a further
level arbitrarily close to the continuum threshold.

The dilation trial is evaluated separately. Its squared norm measure,
up to a constant, is p^2 dx/q. Splitting where p changes sign gives the
nodal lower bounds. With j interior tangent zeros, Sturm oscillation for
the shifted problem bounds the (j+1)th fastest rate by 1/2 in sigma units.

For a=0 we additionally check the finite intervals ending at zeros of
the background f itself. On each interval the test function f/x solves
the zero-energy equation with 12 f^2 replaced by 4 f^2 in Eq. (107).
Its negative Rayleigh quotient in the physical operator has magnitude
8 integral f^4/x^4 dx divided by integral f^2/(x^2 v) dx. The Dirichlet
Poincare bound gives the weaker sigma >= sqrt(2) pi/(3 optical length).
At finite a the same test yields the lower bound on sigma^2

  [8 integral f^4/(q x^4) - a integral v f p^3/x] /
  [gamma^2 integral f^2/(x^2 v)].

Indeed, subtract the background scalar equation in the form with test f.
The Hessian term minus the potential force leaves the quartic contribution.
Integrating the metric term by parts leaves a integral v f p^3/x in the
quadratic form. This correction need not have an assumed sign.
The CSV lists these finite intervals in radial order on every row. Their
sorted bounds apply by min-max, with no assignment of eigenfunctions to
specific intervals.
"""
from pathlib import Path
import csv

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq


# Coupling parameter, background index and brackets for the scaled horizon value.
CASES = [(0., 0, (3., 4.)), (0., 1, (6., 7.)), (0., 2, (11., 11.5)),
         (.25, 0, (3., 4.)), (.01, 0, (3., 4.)), (.01, 1, (6.5, 7.5)),
         (.01, 2, (12., 13.5))]
# UV cutoff, 1-x at the horizon, relative tolerance, box length and cells.
RESOLUTIONS = [(.024, 1e-7, 1e-10, 8., 8000), (.012, 2e-8, 2e-11, 10., 24000)]


def solve_case(a, branch, bracket, resolution):
    uv, ir, tol, length, n = resolution

    def background(x, state):
        f, p, g, ell = state
        U = -6+a*(2*f*f-f**4)
        dl = a*x*p*p/4
        return (p, (4*f*(1-f*f)/x**2-(g+U/2)*p/x)/g,
                (3*g+U/2)/x+g*dl, dl)

    def integrate(h):
        # q(1)=1 provisionally. Regularity fixes p(1)=2 U_chi/(sqrt(a) U).
        U = -6+a*(2*h*h-h**4)
        p = 8*h*(1-h*h)/U
        state = (h-ir*p, p, -U*ir/2, -a*ir*p*p/4)
        sol = solve_ivp(background, (1-ir, uv), state, dense_output=True,
                        rtol=tol, atol=tol*.001, method='DOP853', max_step=.04)
        assert sol.success, sol.message
        return sol

    def source(h):
        # g=1-M x^3+..., f=A x^4(1+2M x^3/3+...); eliminate A.
        f, p, g, _ = integrate(h).y[:, -1]
        return uv*p-f*(4+2*(1-g))

    h = brentq(source, *bracket, xtol=5e-15)
    sol = integrate(h)
    f_uv, p_uv, g_uv, ell0 = sol.y[:, -1]
    gamma = (3-a*(h*h-h**4/2))*np.exp(ell0)
    mass = (1-g_uv)/uv**3
    amplitude = f_uv/uv**4/(1+2*(1-g_uv)/3)

    def fields(x):
        f, p, g, ell = sol.sol(x)
        q = np.exp(ell-ell0)
        v = g/q
        vx = (3*g-3+a*(f*f-f**4/2))/(x*q)
        px = background(x, (f, p, g, ell))[1]
        W = (2*v/x**2-vx/x+(4-12*f*f)/(q*x*x)
             -a/2*(x*vx*p*p-v*p*p+2*x*v*p*px))
        return v, W, p*p/q

    # Check the independent neutral first integral -(log lapse)_z/x^2.
    x = np.linspace(.1, .9999, 300)
    f, p, g, ell = sol.sol(x)
    q = np.exp(ell-ell0)
    vx = (3*g-3+a*(f*f-f**4/2))/(x*q)
    C = (a*x*p*p*g/(4*q)-vx)/x**2
    drift = np.max(np.abs(C/gamma-1))
    assert drift < 1e-6
    if a == 0.:
        v, W, _ = fields(x)
        ref = (1-x**3)*(x**3+6-12*f*f)/x**2
        assert np.max(abs(v*W-ref)/(1+abs(ref))) < 1e-6
        assert abs(h-[3.114, 6.789, 11.233][branch]) < .001

    # Find zeros on the solved interval, not on the UV extrapolation.
    grid = np.unique(np.r_[np.linspace(uv, 1-ir, 2001),
                          1-np.geomspace(ir, .1, 501)])
    def zeros(index):
        y = sol.sol(grid)[index]
        return [brentq(lambda t: sol.sol(t)[index], grid[i], grid[i+1])
                for i in np.where(y[1:]*y[:-1] < 0)[0]]

    cuts = [uv]+zeros(1)+[1-ir]
    nodes = zeros(0)
    assert len(nodes) == len(cuts)-2 == branch
    extra = {}
    bounds = []
    for j in (1, 2):
        root = nodes[j-1] if j <= branch else ''
        length_j = elementary = direct = ''
        if a == 0. and j <= branch:
            left = 0. if j == 1 else nodes[j-2]
            length_j = quad(lambda x: 1/(1-x**3), left, root, epsabs=1e-12)[0]

            def field(x):
                return sol.sol(x)[0] if x >= uv else amplitude*x**4*(1+2*x**3/3)

            numer = quad(lambda x: (field(x)/x)**4, left, root, epsrel=2e-10)[0]
            denom = quad(lambda x: (field(x)/x)**2/(1-x**3), left, root, epsrel=2e-10)[0]
            elementary = np.sqrt(2)*np.pi/(3*length_j)
            direct = np.sqrt(8*numer/denom)/3
            assert direct >= elementary > .5
            bounds.append(direct)
        elif j <= branch:
            left = 0. if j == 1 else nodes[j-2]

            def terms(x):
                if x < uv:
                    f = amplitude*x**4*(1+2*mass*x**3/3)
                    p = amplitude*x**3*(4+14*mass*x**3/3)
                    q = 1.
                    v = 1.-mass*x**3
                else:
                    f, p, g, ell = sol.sol(x)
                    q = np.exp(ell-ell0)
                    v = g/q
                return 1/v, 8*f**4/(q*x**4)-a*v*f*p**3/x, f*f/(x*x*v)

            length_j, numer, denom = [quad(lambda x: terms(x)[i], left, root,
                                             epsrel=2e-10)[0] for i in range(3)]
            direct = np.sqrt(numer/denom)/gamma
            assert direct > .5
            bounds.append(direct)
        extra.update({f'background_zero_{j}': root, f'optical_length_{j}': length_j,
                      f'poincare_sigma_{j}': elementary, f'background_sigma_{j}': direct})

    def integral(i, power):
        ans = quad(lambda t: fields(t)[2]*t**power, cuts[i], cuts[i+1],
                   epsabs=2e-11, epsrel=2e-9, limit=150)[0]
        if i == 0:
            ans += 16*amplitude**2*uv**(power+7)/(power+7)
        if i == branch:
            ans += ir*fields(1-ir)[2]
        return ans

    norms = np.array([integral(i, 0) for i in range(branch+1)])
    moments = np.array([integral(i, 4) for i in range(branch+1)])
    trial = .5*np.sqrt(sum(moments)/sum(norms))
    split = np.sort(.5*np.sqrt(moments/norms))[::-1]

    # Direct finite differences of -d_z^2+vW. Near the UV use the fast
    # expansion. Beyond the horizon cutoff extend the exponentially small tail.
    def speed(z, state):
        _, _, g, ell = sol.sol(state[0])
        return [g*np.exp(ell0-ell)]

    def end(z, state):
        return 1-ir-state[0]

    end.terminal = True
    z0 = uv+mass*uv**4/4
    coord = solve_ivp(speed, (z0, length), [uv], events=end, dense_output=True,
                      method='DOP853', max_step=.01, rtol=tol, atol=tol*.01)
    assert coord.success and coord.status == 1
    zh = coord.t[-1]
    dz = length/n
    z = np.arange(1, n)*dz
    x = coord.sol(np.clip(z, z0, zh))[0]
    v, W, _ = fields(x)
    potential = v*W*np.exp(-gamma*np.maximum(z-zh, 0))
    small = z < z0
    t = z[small]-mass*z[small]**4/4
    potential[small] = (1-mass*t**3)*(6+mass*t**3)/t**2
    eigen = eigh_tridiagonal(2/dz**2+potential, -np.ones(n-2)/dz**2,
                             eigvals_only=True, select='i', select_range=(0, 3))
    estimates = np.sqrt(-eigen[eigen < 0])/gamma
    assert len(estimates) == branch+1

    # Integrate the two regular solutions to an interior matching point.
    # psi ~ x^3 at the AdS end and psi ~ (1-x)^sigma at the horizon.
    def residual(sigma):
        omega = sigma*gamma

        def rhs(x, wave):
            v, W, _ = fields(x)
            return wave[1]/v, (W+omega**2/v)*wave[0]

        def shoot(x, flux):
            wave = solve_ivp(rhs, (x, .8), (1., flux), method='DOP853',
                             rtol=tol*5, atol=tol*.1)
            assert wave.success
            end = wave.y[:, -1]
            return end/np.linalg.norm(end)

        A, B = shoot(uv, 3/uv)
        C, D = shoot(1-ir, -omega)
        return A*D-B*C

    roots = [brentq(residual, .99*r, 1.01*r, xtol=1e-12) for r in estimates]
    assert roots[0] >= trial and roots[-1] < .5 and np.all(roots >= split)
    assert all(rate >= bound for rate, bound in zip(roots, sorted(bounds, reverse=True)))
    if branch > 0:
        assert min(roots[:-1]) > .5
    if a == 0. and branch == 0:
        assert abs(roots[0]-.461) < .001
    if a == .25:
        assert abs(roots[0]-.348) < .002
    print('a, branch, grid, gamma, trial, rates', a, branch, n, gamma, trial, roots)
    return [dict(b_B=-1/a if a else '-infinity', branch=branch, mode=i,
                 cells=n, length=length, uv=uv, ir=ir, scaled_horizon=h,
                 scaled_uv=amplitude, gamma=gamma, max_C_drift=drift,
                 trial_sigma=trial, nodal_lower_sigma=split[i],
                 sigma_fd=estimates[i], sigma_shooting=r, omega_over_2piT=2*r,
                 abs_fd_error=abs(estimates[i]-r), abs_matching_error=abs(residual(r)), **extra)
            for i, r in enumerate(roots)]


if __name__ == '__main__':
    rows = []
    for case in CASES:
        coarse, fine = [solve_case(*case, res) for res in RESOLUTIONS]
        for lo, hi in zip(coarse, fine):
            assert abs(lo['sigma_shooting']-hi['sigma_shooting']) < 2e-6
            assert hi['abs_fd_error'] < 5e-6
            assert hi['abs_matching_error'] < 1e-7
        rows.extend(coarse+fine)
    with Path(__file__).with_suffix('.csv').open('w', newline='') as dst:
        table = csv.DictWriter(dst, fieldnames=list(rows[0]), lineterminator='\n')
        table.writeheader()
        table.writerows(rows)
