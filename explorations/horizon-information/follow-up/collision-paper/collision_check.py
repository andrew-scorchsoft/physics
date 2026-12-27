"""Local identities for D83 (separated.md). Run with Python and SymPy.

The last test is a frozen-coefficient plateau model only. No PDE evolution,
existence estimates, choice of incoming data or optimality are tested here.
"""
from functools import lru_cache

import sympy as sp


def check(name, lhs, rhs):
    error = sp.factor(lhs - rhs)
    if error != 0:
        raise AssertionError(f"{name}: remaining term {error}")


def geometry():
    """Compute Ricci and the scalar wave operator from the 4D metric."""
    v, r, a, p = coords = sp.symbols("v r a p")
    D, B, phi = [sp.Function(n)(v, r) for n in ("D", "B", "phi")]
    g = sp.Matrix([[2*D*B, D, 0, 0], [D, 0, 0, 0],
                   [0, 0, r**2, 0], [0, 0, 0, r**2*sp.sin(a)**2]])
    inv = g.inv()
    indices = range(4)

    @lru_cache(None)
    def gamma(i, j, k):
        return sum(inv[i, l] * (g[l, j].diff(coords[k]) + g[l, k].diff(coords[j])
                               - g[j, k].diff(coords[l])) / 2 for l in indices)

    def ric(i, j):
        return sum(gamma(k, i, j).diff(coords[k]) - gamma(k, i, k).diff(coords[j])
                   + sum(gamma(k, i, j)*gamma(l, k, l) - gamma(l, i, k)*gamma(k, j, l)
                         for l in indices) for k in indices)

    def L(expr):
        return expr.diff(v) - B*expr.diff(r)

    rr = ric(1, 1)
    LL = ric(0, 0) - 2*B*ric(0, 1) + B**2*rr
    check("rr Ricci", rr, 2*D.diff(r)/(r*D))
    check("angular Ricci", sp.trigsimp(ric(2, 2)), 1 + 2*(r*B).diff(r)/D)
    check("LL Ricci", LL, 2*D*(L(B/D) + B.diff(r)*B/D)/r)
    box = sum(inv[i, j]*(phi.diff(coords[i], coords[j]) -
              sum(gamma(k, i, j)*phi.diff(coords[k]) for k in indices))
              for i in indices for j in indices)
    tau, theta = r*phi.diff(r), r*L(phi)
    check("tau transport", L(tau), B.diff(r)*tau - theta/r + D*r*box/2)
    check("theta radial", theta.diff(r), B*tau/r + D*r*box/2)
    # The linear equation used to prepare the early source.
    f = sp.Function("f")(r)
    psi = r*phi
    linear_box = box.subs({B: -f/2, D: 1}).doit()
    check("linear wave for r phi", (2*psi.diff(v) + f*psi.diff(r)).diff(r),
          f.diff(r)*psi/r + r*linear_box)
    print("OK  metric, three Ricci components and scalar wave identities")


def constraints():
    """Local chain rules. F denotes F_chi, m denotes the excess mass mu."""
    r, D, m, f, q0, dq, F = sp.symbols("r D mu f q_bg dq F_chi")
    tau, th, tr, mv, rho = sp.symbols("tau theta tau_r mu_v rho")
    H = m/r - f/2
    B = D*H
    radial = {r: 1, D: D*tau**2/(2*r), m: (dq - H*tau**2)/2,
              f: (1-q0-f)/r, tau: tr, th: B*tau/r + D*r*F/2}

    def deriv(expr, rates):
        return sum(expr.diff(x)*rate for x, rate in rates.items())

    def R(expr):
        return deriv(expr, radial)

    Br = R(B)
    check("angular constraint", R(r*B), D*(q0+dq-1)/2)
    # Solve the LL equation for the fixed-r mass flux.
    J = (th**2 - B**2*tau**2)/(2*D)
    check("mass flux", mv/r - B*R(H) + Br*H - th**2/(2*r*D), (mv-J)/r)
    check("outgoing mass", J - B*R(m), th**2/(2*D) - B*dq/2)
    tv = B*tr + Br*tau - th/r + D*r*F/2
    phiv = (th+B*tau)/r
    # Leave mu_v free when differentiating the constraint. No division by B.
    mrv = deriv(R(m), {m: mv, tau: tv, dq: r**2*F*phiv})
    check("mass residual", mrv - R(J), -tau**2*(mv-J)/(2*r))

    x, U, c = 1/r, r*tau, -B

    def X(expr):
        return -r**2*R(expr)

    check("D_x", X(D), -x*D*U**2/2)
    check("(D mu)_x", X(D*m), -D*f*U**2/4 - D*dq/(2*x**2))
    check("theta_x", X(th), c*U - D*r**3*F/2)
    check("c_x", X(c), D*X(f)/2 - D*m + D*dq/(2*x))
    check("U transport", r*tv - c*x**2*X(U), (x**2*X(c) + x*c)*U - th + D*r**2*F/2)
    check("recover L phi", -r*tv + X(c*x**2*U), X(x*th))

    # Pull back (v,r) to (u,v) with r_u=-rho and r_v=-B.
    jac = sp.Matrix([[0, 1], [-rho, -B]])
    g = jac.T*sp.Matrix([[2*D*B, D], [D, 0]])*jac
    check("g_vv", g[1, 1], 0)
    check("g_uv", g[0, 1], -D*rho)
    zeta = -rho*tau
    grad = sp.Matrix([zeta/r, th/r])
    check("timelike contraction", -(grad.T*g.inv()*grad)[0], 2*zeta*th/(D*rho*r**2))
    rhov = -rho*R(B)  # -partial_u r_v
    check("zeta_v", -rhov*tau - rho*(tv-B*tr), rho*th/r - D*rho*r*F/2)
    check("theta_u", -rho*R(th), B*zeta/r - D*rho*r*F/2)
    check("log D_u", -rho*R(D)/D, -zeta**2/(2*r*rho))
    check("mu_u", -rho*R(m), -rho*dq/2 + B*zeta**2/(2*D*rho))
    print("OK  mass, residual with potential, compact transport and double-null identities")


def scales():
    s, T, d, delta, e = sp.symbols("s T d delta epsilon", positive=True)
    z = 1/(1/d+s/2)
    k = z**2/2
    check("background speed", z.diff(s), -k)
    check("log k", k.diff(s)/k, -z)
    check("kernel norm", sp.integrate(k, (s, 0, sp.oo)), d)
    check("tail integral", sp.integrate(k**2, (s, T, sp.oo)), z.subs(s, T)**3/6)
    check("arrival gap", e/z.subs(s, delta/e), e/d + delta/2)
    print("OK  first-wedge kernel, tail integral and background radius")

    # Reduced plateau: freeze D=1, B_r=0 and use b in denominators.
    # Start the plateau a distance C*epsilon above b. This toy example
    # assumes the incoming and reflected amplitudes and the initial rho.
    b, C, A, h, t = sp.symbols("b C A h t", positive=True)
    theta = A*sp.sqrt(e)
    H = h*e**2 + theta**2*t/(2*b)
    gap = C*e - sp.integrate(H, (t, 0, t))
    t_cross = 2*C/(h*e + sp.sqrt((h*e)**2 + C*A**2/b))
    check("reduced crossing", gap.subs(t, t_cross), 0)
    check("limiting time", sp.limit(t_cross, e, 0, dir="+"), 2*sp.sqrt(b*C)/A)
    rho, zeta = e**2, e + e**2*theta*t_cross/b
    invariant = 2*zeta*theta/(rho*b**2)
    check("reduced scaling", sp.limit(sp.sqrt(e)*invariant, e, 0, dir="+"), 2*A/b**2)
    print("OK  frozen plateau model only, no numerical evolution of the coupled system")


if __name__ == "__main__":
    geometry()
    constraints()
    scales()
