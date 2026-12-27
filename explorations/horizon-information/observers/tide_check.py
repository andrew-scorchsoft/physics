"""Check the angular tide in D96 from the G30 metric and field equations."""

import sympy as sp

v, r, angle, h, b = sp.symbols("v r angle h b", positive=True)
theta, tau, q = sp.symbols("theta tau q", real=True)
D = sp.Function("D")(v, r)
F = sp.Function("F")(v, r)  # G30's metric function 2m/r - 1
B = D * F / 2
x = (v, r, angle)  # Restrict to a great circle
g = sp.Matrix([[D**2 * F, D, 0], [D, 0, 0], [0, 0, r**2]])
gi = g.inv()
U = sp.Matrix([h, -B * h - 1 / (2 * D * h), 0])
assert sp.simplify(U.dot(g * U) + 1) == 0


def gamma(i, j, k):
    return sum(gi[i, a] * (g[a, j].diff(x[k]) + g[a, k].diff(x[j])
                           - g[j, k].diff(x[a])) / 2 for a in range(3))


def angular_curvature(j, k):
    """R^angle_{j angle k} with stretching acceleration -R^angle_{U angle U}."""
    return (gamma(2, j, k).diff(angle) - gamma(2, j, 2).diff(x[k])
            + sum(gamma(2, 2, a) * gamma(a, j, k)
                  - gamma(2, k, a) * gamma(a, j, 2) for a in range(3)))


pairs = [(j, k) for j in range(2) for k in range(2)]
rdd = -sum(gamma(1, j, k) * U[j] * U[k] for j, k in pairs)
K = -sum(angular_curvature(j, k) * U[j] * U[k] for j, k in pairs)
assert sp.simplify(K - rdd / r) == 0

# G30 eq. (field), with F_v = 2 mu_v / r. D_v is unrestricted.
rules = sp.solve([D.diff(r) / D - tau**2 / (2 * r),
                  (r * B).diff(r) - D * (q - 1) / 2,
                  r * F.diff(v) - (theta**2 - B**2 * tau**2) / D],
                 [D.diff(r), F.diff(r), F.diff(v)], dict=True)[0]
K = sp.factor(K.subs(rules))
G = ((tau / (2 * D * h))**2 + (h * theta)**2) / (2 * r**2)
assert sp.simplify(K - ((q - 1 - F) / (2 * r**2) - G)) == 0
q0 = 1 + (r - b) * (3 * r - b)
assert sp.simplify(K.subs({q: q0, F: (r - b)**2, theta: 0, tau: 0})
                   - (r - b) / r) == 0
print("Angular curvature, radial acceleration, field reduction and static sign agree.")
