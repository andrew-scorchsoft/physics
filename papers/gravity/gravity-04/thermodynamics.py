"""Local grand canonical test of the two axes in pair.py.

Run python thermodynamics.py with NumPy, SciPy and SymPy to regenerate the CSV.
All charge derivatives keep the horizon at b=1, the action fixed and the
alternative scalar source zero. A prime denotes d/db and a dot denotes d/dQ.
The spectator stays identically zero. The algebraic bound is independent of
both numerical checks.

Use ds^2=b^(-2)[-g/q^2 dt^2+db^2/g+dx^2+dy^2], v=g/q, K=1/Z,
X=U+Q^2 b^4 K/2, n=v/b^3, E=b phi', S=(phi')^2 and C=gamma+Q A_t.
The static equations are

    (log q)'=E^2/(4b),   2n'=X/(qb^4),   (nE)'=X_phi/(qb^4),
    A_t'=-Q K/q,         A_t(1)=0,        q(0)=1.

Set chi=dot phi=E eta and ell=dot log q. The constraints give
ell'=E chi'/2 and dot n=n(E chi/2-ell)-A_t/2, the latter by integration
from the fixed horizon. Substitution into the scalar equation gives

    D=vS,   P=E^2 C/2-2bC'+2C,   L y=-(D y')'-P' y,
    L eta=F=-(A_t E/2)' E-Q E K_phi/q=-P'/(2Q)+H,
    H=gamma (E^2)'/(4Q),   eta'(0)=0,   eta regular at b=1.

Integrate dot mu=dot integral_0^1 Q K/q db by parts to obtain
dot mu=mu/Q-integral F eta. Since gamma=-v'(1),

    dot gamma=C'(1)/(2Q)+gamma [E^2 eta/2-ell]_(b=1)
             =C'(1)/(2Q)+Q integral H eta.

Now integral F=mu+C'(1)/Q and F=L[1/(2Q)]+H. Symmetry gives
dot gamma+Q dot mu=mu/2. Completing the square gives the static form

    <y,Ly>=integral D(y'+by)^2+M y^2,   M=(bD)'-b^2 D-P'.

The rational certificate proves M>4H>=0 on the compact interval, giving
coercivity in L^2(db). This is a static statement, not a frequency gap.
The regular shooting problem has no homogeneous zero mode, so its
source derivative with respect to the horizon scalar cannot vanish.
For these locally analytic nonextremal data this allows nearby solutions
at fixed source. Writing eta=1/(2Q)+L^(-1)H gives

    dot mu=mu/Q-[P(0)-P(1)+gamma S(1)]/(4Q^2)-<H,L^(-1)H>,
    0 <= <H,L^(-1)H> <= integral H/4 = gamma S(1)/(16Q).

For epsilon=0 the stronger M>5H holds. Testing against a constant gives
the opposite inequality <H,L^(-1)H> >= (integral H)^2/[P(0)-P(1)].
The resulting exact intervals for dot mu are disjoint.

Finally use the scaled densities sigma=A s/(4 pi),
rho_bar=A rho, where A is the common gravitational normalisation. The
intensities (4 pi T,mu) scale as sqrt(sigma) times the unit-horizon
functions of rho_bar/sigma. At sigma=1 the Hessian of A times the energy
density is [[gamma/2-Q dot gamma, dot gamma],[dot gamma,dot mu]].
Its determinant is (gamma+Q mu) dot mu/2-mu^2/4. Positive definiteness
gives positive local grand canonical susceptibilities on each branch.
The difference of the energy Hessians is the difference of dot mu times
the outer product of (-Q,1) with itself. Thus the epsilon=1/10 branch has
a larger pressure curvature transverse to the common scaling ray, since
taking the matrix inverse reverses the order. This compares the two
branches locally. It does not compare all possible phases or address
finite momentum.
"""
import csv
from math import comb, exp
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_bvp, solve_ivp
from scipy.optimize import brentq


b = sp.Symbol("b")
R = sp.Rational
a, Q, mu = R(3, 100), 2, R(3, 2)
gamma = R(20021, 7928)
d = 1 - a*b**2/2
base_C = gamma + 3 - 4*b + b**3
base_f = 1 - sp.integrate(b**2*d*base_C, b)
assert base_f.subs(b, 1) == 0
v = base_f/d


def db(expr):
    return expr.diff(b)


def bernstein_minimum(expr):
    """Exact rational Bernstein coefficients on [0,1] at polynomial degree."""
    poly = sp.Poly(sp.cancel(expr), b, domain=sp.QQ)
    n = poly.degree()
    return n, min(sum(poly.nth(i)*R(comb(j, i), comb(n, i))
                      for i in range(j+1)) for j in range(n+1))


def response(C, S, P, H):
    """Solve for eta-1/(2Q) and compute both intensities independently."""
    D, W, h, s, sp1 = [sp.lambdify(b, expr, "numpy", cse=True)
                       for expr in (v*S, -db(P), H, S, db(S))]

    def ode(x, y):
        return np.array([y[1]/D(x), W(x)*y[0]-h(x)])

    # The second variable is the flux D eta'. Its horizon value vanishes.
    cut = 1e-9

    def ends(left, right):
        return np.array([left[1], right[1]+cut*(W(1.)*right[0]-h(1.))])

    grid = np.linspace(0., 1.-cut, 251)
    sol = solve_bvp(ode, ends, grid, np.zeros((2, grid.size)),
                    tol=1e-9, max_nodes=4000)
    assert sol.success, sol.message

    def eta(x):
        return 1/(2*Q)+sol.sol(x)[0]

    def ell_prime(x):
        return (x*(s(x)+x*sp1(x)/2)*eta(x)+x**2*s(x)*sol.sol(x)[1]/D(x))/2

    integral = quad(lambda x: (W(x)/(2*Q)+h(x))*eta(x),
                    0., 1., epsabs=1e-12, epsrel=1e-11)[0]
    dot_mu = float(mu/Q)-integral
    ell_h = quad(ell_prime, 0., 1., epsabs=1e-12, epsrel=1e-11)[0]
    dot_gamma = (float(db(C).subs(b, 1))/(2*Q)
                 + float(gamma)*(s(1.)*eta(1.)/2-ell_h))
    return eta(0.), eta(1.), dot_mu, dot_gamma


def shooting_problem(eps, S, C):
    """Nonlinear horizon shooting using the unperturbed action at new charges.

    The field coordinate r satisfies phi=phi_background(r), so phi_r^2=S(r).
    Only the functions U(r), K(r) and S(r) are retained. The new metric is
    integrated independently. Analytically continue the same expressions
    a small distance past r=1 when needed. The coordinate b is still the
    area radius variable and the horizon stays at b=1.
    """
    q = sp.exp(eps*b**6/6)/d
    K = -q*db(C)/Q**2
    U = 2*q*(b*db(v)-3*v)-Q**2*b**4*K/2
    model = sp.lambdify(b, (S, db(S), K, db(K), U, db(U)), "math", cse=True)

    def shoot(rh, charge):
        def terms(x, r):
            s, sr, k, kr, u, ur = model(r)
            p = charge**2*x**4/2
            return s, sr, k, u+p*k, ur+p*kr

        def ode(x, state):
            r, rp, g, ell, _ = state
            s, sr, k, X, Xr = terms(x, r)
            lp = x*s*rp**2/4
            gp = ((3+x*lp)*g+X/2)/x
            rpp = (Xr/(x*x*s)-(g+X/2)*rp/x)/g-sr*rp**2/(2*s)
            return rp, rpp, gp, lp, -charge*k*exp(-ell)

        # Regular horizon expansion with q(1)=1 before time normalisation.
        sh, _, kh, Xh, Xrh = terms(1., rh)
        rph = 2*Xrh/(sh*Xh)
        dx = 1e-8
        start = (rh-dx*rph, rph, -Xh*dx/2, -dx*sh*rph*rph/4, dx*charge*kh)
        width = .03
        uv = np.linspace(width, width/10, 25)
        sol = solve_ivp(ode, (1-dx, uv[-1]), start, t_eval=uv,
                        rtol=1e-12, atol=1e-14, method="DOP853", max_step=.025)
        assert sol.success, sol.message
        r, rp, _, ell, At = sol.y
        # r=alpha*b+source*b^2+... and phi=2 sqrt(a) r+O(r^3).
        data = np.array([ell, At, (rp-r/uv)/uv]).T
        ell0, At0, source = np.polynomial.polynomial.polyfit(uv/width, data, 7)[0]
        return source, At0*exp(ell0), -Xh*exp(ell0)/2

    return shoot


def check(eps):
    C = base_C+eps*v*b**3
    S = 4*a/d+4*eps*b**4
    D = v*S
    P = b**2*S*C/2-2*b*db(C)+2*C
    H = gamma*db(b**2*S)/(4*Q)
    M = db(b*D)-b**2*D-db(P)
    factor = 5 if eps == 0 else 4
    degree, margin = bernstein_minimum(d**3*(M-factor*H))
    assert margin > 0 and bernstein_minimum(d**3*H)[1] >= 0
    sh = S.subs(b, 1)
    subtraction = (P.subs(b, 0)-P.subs(b, 1)+gamma*sh)/(4*Q**2)
    int_H = gamma*sh/(4*Q)
    upper = mu/Q-subtraction-int_H**2/(P.subs(b, 0)-P.subs(b, 1))
    lower = mu/Q-subtraction-int_H/factor
    det_lower = (gamma+Q*mu)*lower/2-mu**2/4
    assert lower > R(449, 1000) and det_lower > 0
    eta0, etah, dm, dg = response(C, S, P, H)
    scale_error = abs(dg+Q*dm-float(mu)/2)
    Hess = np.array([[float(gamma)/2-Q*dg, dg], [dg, dm]])
    det = np.linalg.det(Hess)
    assert scale_error < 2e-9 and float(lower) < dm < float(upper)
    assert det > float(det_lower) and np.linalg.eigvalsh(Hess)[0] > 0

    shoot = shooting_problem(eps, S, C)
    source, base_mu, base_gamma = shoot(1., Q)
    assert max(abs(source), abs(base_mu-float(mu)), abs(base_gamma-float(gamma))) < 1e-8
    for step in (.001, .0005):
        runs = []
        for shift in (step, -step):
            # The BVP estimate only centres the search interval for the root.
            centre = 1+shift*etah
            rh = brentq(lambda x: shoot(x, Q+shift)[0],
                        centre-1e-5, centre+1e-5, xtol=2e-15)
            runs.append(np.array([rh, *shoot(rh, Q+shift)]))
        dr, _, dm_fd, dg_fd = (runs[0]-runs[1])/(2*step)
        source_error = max(abs(run[1]) for run in runs)
        assert source_error < 1e-8
        assert max(abs(dr-etah), abs(dm_fd-dm), abs(dg_fd-dg)) < 2e-6
        print('epsilon, step, dmu, dgamma, det, nonlinear dmu and dgamma',
              eps, step, dm, dg, det, dm_fd, dg_fd)
        yield dict(epsilon=eps, H_factor=factor, degree=degree, minimum_coefficient=margin,
                   dmu_lower=lower, dmu_upper=upper, det_lower=det_lower,
                   eta_uv=eta0, eta_h=etah, dmu_dQ=dm, dgamma_dQ=dg,
                   scaling_error=scale_error, determinant=det,
                   minimum_eigenvalue=np.linalg.eigvalsh(Hess)[0],
                   dQ=step, max_abs_source=source_error, dr_h_dQ_fd=dr,
                   dmu_dQ_fd=dm_fd, dgamma_dQ_fd=dg_fd,
                   abs_mu_error=abs(dm_fd-dm), abs_gamma_error=abs(dg_fd-dg))


if __name__ == "__main__":
    rows = [row for eps in [0, R(1, 10)] for row in check(eps)]
    assert rows[0]["dmu_lower"] > rows[-1]["dmu_upper"]
    with Path(__file__).with_suffix(".csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
