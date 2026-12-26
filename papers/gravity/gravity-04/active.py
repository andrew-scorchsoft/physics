"""Independent homogeneous scalar checks for the two charged planar saddles.

Run with Python 3, SymPy, SciPy and NumPy. The exact checks are on b in [0,1].
The Neumann zero-energy integration is a cross-check, not the stability proof.
The spectator bound uses a cross interaction +lambda*phi_1^2*phi_2^2 in U.
No claims for the coupled nonzero-momentum modes or global free-energy minimum.
"""

import csv
from math import comb
from pathlib import Path

import sympy as sp
from scipy.integrate import quad, solve_ivp

R = sp.Rational
b, g = sp.symbols("b g", real=True)
a = R(3, 100)
charge_sq = 4
cross_lambda = 50
den = 1 - a * b**2 / 2
base_C = g + 3 - 4 * b + b**3
gamma = sp.solve(sp.integrate(b**2 * base_C * den, (b, 0, 1)) - 1, g)[0]
assert gamma == R(20021, 7928)
base_C = base_C.subs(g, gamma)
base_f = sp.factor(1 - sp.integrate(b**2 * base_C * den, b))
v = base_f / den  # db/dz in optical distance z, common to the two saddles


def db(expr):
    return expr.diff(b)


def bernstein_minimum(expr):
    """Exact lower bound from the nonnegative Bernstein basis on [0,1]."""
    poly = sp.Poly(sp.cancel(expr), b, domain=sp.QQ)
    n = poly.degree()
    coefficients = [
        sum(poly.nth(i) * R(comb(j, i), comb(n, i)) for i in range(j + 1))
        for j in range(n + 1)
    ]
    return n, min(coefficients)


def check(eps, other_eps):
    C = base_C + eps * v * b**3
    S = 4 * a / den + 4 * eps * b**4  # (dphi/db)^2
    ell = b * S / 4  # d(log q)/db
    assert sp.cancel(db(v) - ell * v + b**2 * C) == 0
    assert db(S).subs(b, 0) == 0
    assert bernstein_minimum(-db(C) * den**2)[1] > 0

    # K = 1/Z. Divide both U and K by q so every exact check is rational.
    Kq = -db(C) / charge_sq
    Uq = 2 * (b * db(v) - 3 * v) - charge_sq * b**4 * Kq / 2

    def dq(x):
        return db(x) + ell * x  # (q*x)_b/q

    def hessian(x):
        return (dq(dq(x)) - db(S) * dq(x) / (2 * S)) / S

    # H=U+Q^2*b^4*K/2. Hold the explicit b^4 fixed under scalar variations.
    Hpp_over_q = hessian(Uq) + charge_sq * b**4 * hessian(Kq) / 2
    # psi=delta phi/b. V=v W for -psi_zz+V psi=omega^2 psi at fixed charge.
    W = sp.factor(
        2 * v / b**2 - db(v) / b + Hpp_over_q / b**2
        - b**2 * db(v * S / b) / 2
    )

    # Transform psi=sqrt(S)*eta. Reproduce the independent expression -P_b.
    D = v * S
    P = b**2 * S * C / 2 - 2 * b * db(C) + 2 * C
    effective = S * W - db(v * db(S)) / 2 + v * db(S)**2 / (4 * S)
    assert sp.cancel(effective + db(P)) == 0
    # Complete the square with D*(eta_b+b*eta)^2. Boundary terms vanish.
    act_degree, act_min = bernstein_minimum(
        den**3 * (effective + db(b * D) - b**2 * D)
    )
    assert act_min > 0

    # Spectator: Z_other''(0) from its UV expansion with respect to phi.
    zpp = ((3 + 3 * other_eps) / R(4) - a / 2) / (2 * a)
    M = 2 * (v - den) / b**2 - db(v) / b + b**2 * db(C) * zpp / 2
    spec_degree, spec_min = bernstein_minimum(den**2 * M)
    assert spec_min > -10
    # q=exp(eps*b^6/6)/den <= 1/[(1-eps/6)*den(1)] < 21/20.
    # phi^2 >= 4*a*b^2. Hence W_perp>=M+8*a*lambda/(21/20).
    assert 1 / ((1 - eps / 6) * den.subs(b, 1)) < R(21, 20)
    spec_bound = -10 / den.subs(b, 1)**2 + 8 * a * cross_lambda * R(20, 21)
    assert spec_bound > 0

    # Integrate the original zero-energy wave equation from the AdS end.
    speed = sp.lambdify(b, v, "math", cse=True)
    potential = sp.lambdify(b, W, "math", cse=True)

    def ode(u, state):
        psi, flux = state
        return (flux / speed(u), potential(u) * psi)

    def turning_point(u, state):
        return state[1]

    sol = solve_ivp(
        ode, (0, 1 - 1e-8), (1, 0), method="DOP853",
        rtol=1e-10, atol=1e-12, max_step=0.005, events=turning_point,
    )
    assert sol.success, sol.message
    psi_min = min(sol.y[0].min(), sol.y_events[0][:, 0].min())
    assert psi_min > 0 and sol.y[1, -1] > 0
    return dict(
        epsilon=eps, gamma=gamma, quartic=cross_lambda,
        active_degree=act_degree, active_min_coeff=act_min,
        spectator_degree=spec_degree, spectator_min_coeff=spec_min,
        spectator_uniform_lower=spec_bound, transformed_residual=0,
        integral_V_dz=f"{quad(potential, 0, 1, epsabs=1e-10)[0]:.10g}",
        min_neumann_psi=f"{psi_min:.10g}",
        flux_at_b_1_minus_1e_8=f"{sol.y[1, -1]:.10g}",
    )


if __name__ == "__main__":
    rows = [check(e, R(1, 10) - e) for e in (R(0), R(1, 10))]
    output = Path(__file__).with_suffix(".csv")
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(output.read_text(encoding="utf-8"), end="")

