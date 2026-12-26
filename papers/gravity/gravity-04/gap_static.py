"""Two independent first variations for the smooth gap argument.

Run python gap_static.py with NumPy, SciPy and SymPy. At fixed Q=2,
b_h=1 let log(q/q_*)=t j for one of two compact bumps j. We compare the
analytic Jacobian of the current offset and the charge susceptibility
with central differences in t. The finite calculations integrate p_b
directly and differentiate the Maxwell integral using the full static
charge perturbation eta on each deformed background. They do not use
the analytic Jacobian weights. A separate UV series checks the leading
coefficient of the susceptibility weight. This tests the compact bump
directions at the reference solution, not a finite horizon displacement.
"""
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import solve_bvp
import sympy as sp


Q, MU, GAMMA = 2., 1.5, 20021/7928
C0, A = GAMMA+3., .03
CENTRES, WIDTH = (.45, .70), .20
X = Polynomial([0., 1.])
BASE = C0-4*X+X**3
DEN = 1-A*X**2/2
LAPSE = 1-(X**2*DEN*BASE).integ()


def uv_series():
    """Coefficient matching for y=L^(-1)J_Q at the boundary, y'(0)=0."""
    b, c, s, g, y0, y3, y4 = sp.symbols('b c s g y0 y3 y4')
    d = 1-s*b**2/8
    C = c-4*b+b**3
    v = (1-sp.integrate(b**2*d*C, b))/d
    S = s/d
    P = b**2*S*C/2-2*b*C.diff(b)+2*C
    y = y0+y3*b**3+y4*b**4
    grad = y.diff(b)
    eq = -(v*S*grad).diff(b)-P.diff(b)*y-g*(b**2*S).diff(b)/8
    coeffs = eq.series(b, 0, 3).removeO()
    weights = (8*v*grad**2/b+4*v*y*grad.diff(b)/b
               +(4*b*C+(S+8/b**2)*v)*y*grad+g*b*grad)
    values = sp.solve([coeffs.coeff(b, i) for i in (1, 2)], (y3, y4))
    slope = weights.series(b, 0, 2).removeO().coeff(b, 1).subs(values)
    assert sp.simplify(slope-sp.Rational(20, 3)*(6+12/s)*y0**2) == 0


def bump(x, centre):
    """C-infinity unit peak and its first three b derivatives."""
    t = (x-centre)/WIDTH
    r = 1/np.maximum(1-t*t, .001)
    value = np.exp(1-r)  # Outside the bump the exponent underflows to zero.
    g1 = -2*t*r**2
    g2 = -2*r**2-8*t**2*r**3
    g3 = -24*t*r**3-48*t**3*r**4
    return (value, value*g1/WIDTH, value*(g2+g1*g1)/WIDTH**2,
            value*(g3+3*g1*g2+g1**3)/WIDTH**3)


def fields(x, centre, t):
    j, j1, j2, j3 = bump(x, centre)
    safe = np.where(x > 0., x, 1.)  # j vanishes near zero.
    d = DEN(x)
    f0 = LAPSE(x)
    v = f0/d
    vp = A*x*v/d-x**2*BASE(x)
    vpp = A*(v/d+x*vp/d+A*x*x*v/d**2)-2*x*BASE(x)-x*x*BASE.deriv()(x)
    r = v/safe**2
    rp = vp/safe**2-2*r/safe
    rpp = vpp/safe**2-4*vp/safe**3+6*r/safe**2
    C = BASE(x)+t*r*j1
    Cp = BASE.deriv()(x)+t*(r*j2+rp*j1)
    Cpp = BASE.deriv(2)(x)+t*(r*j3+2*rp*j2+rpp*j1)
    S = 4*A/d+4*t*j1/safe
    Sp = 4*A*A*x/d**2+4*t*(j2/safe-j1/safe**2)
    E2p = 2*x*S+x*x*Sp
    W = 2*x*Cpp-(E2p*C+x*x*S*Cp)/2  # -P_b
    H = GAMMA*E2p/(4*Q)
    D, Dp = v*S, vp*S+v*Sp
    assert np.all(Cp < 0.) and np.all(S > 0.)
    assert np.all(D+x*Dp-x*x*D+W > 0.)  # Sampled check on the deformations.
    return v, f0*np.exp(-t*j), C, Cp, Cpp, S, E2p, D, Dp, W, H


def response(centre, t):
    """Physical static mode eta with zero source and regular horizon."""
    def rhs(x, state):
        D, _, W, H = fields(x, centre, t)[-4:]
        return np.array([state[1]/D, W*(state[0]-1/(2*Q))-H])

    dx = 1e-8
    W1, H1 = fields(1., centre, t)[-2:]

    def boundary(left, right):
        return np.array([left[1], right[1]+dx*(W1*(right[0]-1/(2*Q))-H1)])

    grid = np.linspace(0., 1.-dx, 351)
    state = np.zeros((2, len(grid)))
    state[0] = .25
    sol = solve_bvp(rhs, boundary, grid, state, tol=2e-9, max_nodes=15000)
    assert sol.success, sol.message
    return sol


def quadrature(grid):
    nodes, weights = np.polynomial.legendre.leggauss(10)
    dx = np.diff(grid)[:, None]/2
    return (grid[:-1, None]+dx*(1+nodes)).ravel(), (dx*weights).ravel()


def predicted(sol, centre):
    x, wt = quadrature(np.linspace(centre-WIDTH, centre+WIDTH, 151))
    j, jp, _, _ = bump(x, centre)
    v, f, C, _, _, S, _, D, Dp, W, H = fields(x, centre, 0.)
    eta, flux = sol.sol(x)
    y, yp = eta-1/(2*Q), flux/D
    ypp = (W*y-H-Dp*yp)/D
    weight = (8*v*yp**2/x+4*v*y*ypp/x
              +(4*x*C+(S+8/x**2)*v)*y*yp+2*GAMMA*x*yp/Q)
    return np.array([wt@(-C0*x*x*j/(v*f)), wt@(weight*jp)])


def measured(centre, t):
    sol = response(centre, t)
    x, wt = quadrature(np.r_[sol.x, 1.])
    _, _, C, Cp, Cpp, S, E2p, D, _, _, _ = fields(x, centre, t)
    eta, flux = sol.sol(x)
    # Maxwell derivative. Integrate by parts the term containing dot log(q).
    ell_p = E2p*eta/4+x*x*S*flux/(2*D)
    dm = MU/Q-wt@(x*(Cpp+x*S*Cp/4)*eta+(C-GAMMA)*ell_p)/Q
    x, wt = quadrature(np.linspace(centre-WIDTH, centre+WIDTH, 151))
    _, f, C, Cp = fields(x, centre, t)[:4]
    p_jump = wt@(-C0*Cp/(C*C*f))
    return np.array([p_jump, dm])


def main():
    uv_series()
    sol = response(CENTRES[0], 0.)
    y0 = sol.y[0, 0]-1/(2*Q)
    uv_slope = (20/3)*(6+12/(4*A))*y0**2
    jac = np.column_stack([predicted(sol, c) for c in CENTRES])
    det = np.linalg.det(jac)
    assert y0 > 0. and uv_slope > .28 and det < -.02
    print('W_b(0), Jacobian, determinant', uv_slope, jac, det)
    rows = []
    for h in (1e-6, 5e-7):
        fd = np.column_stack([(measured(c, h)-measured(c, -h))/(2*h)
                              for c in CENTRES])
        print('step, finite differences, determinant', h, fd, np.linalg.det(fd))
        assert np.linalg.det(fd) < -.02
        np.testing.assert_allclose(fd[0], jac[0], atol=1e-8, rtol=0.)
        np.testing.assert_allclose(fd[1], jac[1], atol=3e-6, rtol=0.)
        for i, c in enumerate(CENTRES):
            rows.append([c, WIDTH, h, uv_slope, *jac[:, i], *fd[:, i],
                         det, np.linalg.det(fd)])
    with Path(__file__).with_suffix('.csv').open('w', newline='') as dst:
        table = csv.writer(dst, lineterminator='\n')
        table.writerow('centre half_width step W_b_0 offset_d mu_Q_d offset_fd '
                       'mu_Q_fd determinant determinant_fd'.split())
        table.writerows(rows)


if __name__ == '__main__':
    main()
