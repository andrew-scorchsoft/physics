"""Exact checks for scalar.md. Run with Python 3 and SymPy."""
import sympy as s


def ricci(g, x):
    """Coordinate Ricci tensor, retaining all four directions."""
    indices = range(4)
    inv = g.inv()
    gamma = {}
    for i in indices:
        for j in indices:
            for k in indices:
                gamma[i, j, k] = s.simplify(sum(
                    inv[i, l] * (g[l, j].diff(x[k]) + g[l, k].diff(x[j])
                                 - g[j, k].diff(x[l])) / 2 for l in indices))

    def component(i, j):
        result = sum(gamma[k, i, j].diff(x[k]) - gamma[k, i, k].diff(x[j])
                     + sum(gamma[k, k, l] * gamma[l, i, j]
                           - gamma[k, j, l] * gamma[l, i, k]
                           for l in indices) for k in indices)
        return s.trigsimp(s.simplify(result), method="fu")
    return s.Matrix(4, 4, component)


def frame():
    # Absorb sqrt(Z/2) in F and 1/sqrt(2) in the scalar gradient.
    a, b, m, n, U = s.symbols("a b m n U", real=True)
    w, u, v = (s.Matrix(s.symbols(t + "1:3", real=True)) for t in "wuv")
    g = s.diag(s.Matrix([[0, -1], [-1, 0]]), 1, 1)
    J = s.Matrix([[0, 1], [-1, 0]])
    F = (m*J).row_join(u.T.col_join(v.T))
    F = F.col_join((-u).row_join(-v).row_join(n*J))
    p = s.Matrix([a, b, *w])
    em = F * g.inv() * F.T
    R = p*p.T + U*g/2 + em - g*(g.inv()*em).trace()/4
    tf = lambda B: B - s.eye(2)*B.trace()/2
    assert s.expand(R[0, 0] - a*a - u.dot(u)) == 0
    assert s.expand(R[1, 1] - b*b - v.dot(v)) == 0
    assert s.expand((g.inv()*R).trace() - 2*U + 2*a*b - w.dot(w)) == 0
    assert s.expand(R[0, 1] - a*b + U/2 - (m*m+n*n)/2) == 0
    assert s.expand(R[2:, 2:].trace() - U - m*m - n*n - w.dot(w)) == 0
    assert R[2:, 0] == a*w + m*u + n*J*u
    assert R[2:, 1] == b*w - m*v + n*J*v
    assert tf(R[2:, 2:] - w*w.T + u*v.T + v*u.T).applyfunc(s.expand).is_zero_matrix
    for p, q in [(w, w), (u, v)]:
        A = tf(p*q.T + q*p.T)
        assert s.expand(A.det() + p.dot(p)*q.dot(q)) == 0
    print("Null frame, mixed components and screen norms passed.")


def static_universe():
    t, c, th, az, phi = s.symbols("t chi theta az phi", real=True)
    x = (t, c, th, az)
    g = s.diag(-1, 1, s.sin(c)**2, s.sin(c)**2*s.sin(th)**2)
    inv = g.inv()
    vol = s.sin(c)**2*s.sin(th)
    F = s.zeros(4)
    F[2, 3], F[3, 2] = s.sin(th), -s.sin(th)
    p = s.Matrix([(2*c).diff(y) for y in x])
    Z = 4*s.sin(phi/2)**4
    z = Z.subs(phi, 2*c)
    em = F * inv * F.T
    ff = s.simplify((inv*em).trace())
    rhs = p*p.T/2 + g + z*(em - g*ff/4)/2
    assert (ricci(g, x) - rhs).applyfunc(s.simplify).is_zero_matrix
    wave = sum((vol*(inv*p)[i]).diff(y) for i, y in enumerate(x)) / vol
    assert s.simplify(wave - Z.diff(phi).subs(phi, 2*c)*ff/4) == 0
    density = (vol*z*inv*F*inv).applyfunc(s.simplify)
    for j in range(4):
        assert sum(density[i, j].diff(y) for i, y in enumerate(x)) == 0
    print("Einstein, scalar and Maxwell equations passed.")


def radial():
    v, x, th, az, d, H, alpha = s.symbols("v x theta az d H alpha", real=True)
    r, F = s.Function("r")(x), s.Function("F")(x)
    g = s.diag(s.Matrix([[-F, 1], [1, 0]]), r**2, r**2*s.sin(th)**2)
    R = ricci(g, (v, x, th, az))
    l = s.Matrix([-1, -F/2, 0, 0])
    assert s.simplify(R[1, 1] + 2*r.diff(x, 2)/r) == 0
    assert s.simplify(l.dot(R*l) - F**2*R[1, 1]/4) == 0
    target = {r: x, F: alpha**2-(d-H*x)**2}
    A = 1-alpha**2+d**2
    scalar = (g.inv()*R).trace().subs(target).doit()
    assert s.simplify(scalar - 2*A/x**2 + 12*d*H/x - 12*H**2) == 0
    gap = (R[2, 2]/r**2 + (R*l)[1]).subs(target).doit()
    assert s.simplify(gap - A/x**2 + 2*d*H/x) == 0
    print("Null focusing, boost factor and radial target passed.")


if __name__ == "__main__":
    frame()
    static_universe()
    radial()
