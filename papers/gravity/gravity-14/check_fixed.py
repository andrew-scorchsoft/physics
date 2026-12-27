"""Gravity 14, fixed theory. Run with python check_fixed.py (SymPy only).

Check algebra from the radial equations, plus the quoted decimal bounds.
Continuation, compactness and the analytic matching argument are in fixed.tex.
"""
import sympy as s


def equal(lhs, rhs=0):
    if isinstance(lhs, s.MatrixBase):
        for entry in lhs - rhs:
            equal(entry)
        return
    residual = s.cancel(lhs - rhs)
    if residual != 0:
        raise AssertionError(residual)


b, D, p, q, X, Xp = s.symbols("b D p q X X_phi")
Db = ((3 + b**2*p**2/4)*D + X/2)/b
pb = (Xp - b*(D + X/2)*p)/(b**2*D)
ell = b*p**2/4  # (log q)_b


def boundary():
    A, r, w, cubic = s.symbols("A r w cubic")
    V = s.Function("V")(b, A)
    P = A + b*r
    B = 1 + b**2*A**2/4 + b**3*w
    Y = -6 - b**2*A**2 + b**4*V
    uv = {p: P, D: B, X: Y, Xp: Y.diff(A)/b}
    # Solve the transformed equations for w_b and D r_b.
    wb = (Db.xreplace(uv) - B.diff(b) - r*B.diff(A))/B.diff(w)
    Drb = B*(pb.xreplace(uv) - 2*r)/b
    equal(wb, r**2/4 + P**2*A**2/16 + b*P**2*w/4 + V/2)
    equal(Drb, V.diff(A) + (A**2/4 - b*w - b**2*V/2)*P
          - (b*A**2/2 + 2*b**2*w)*r)
    # Negative control. A cubic in U restores a pole in D r_b.
    bad = Y + cubic*(b*A)**3
    uv.update({X: bad, Xp: bad.diff(A)/b})
    equal(s.cancel(B*(pb.xreplace(uv) - 2*r)).subs(b, 0), 3*cubic*A**2)
    print("Boundary system OK. Cubic control gives residue 3*cubic*A^2.")


def horizon():
    h, psi, xi, d, u, t, Xpp = s.symbols("h psi xi d u t X_phiphi")
    # u = phi - psi. Keep the field derivatives at fixed b = h.
    field = {X: X + Xp*u, Xp: Xp + Xpp*u}
    flow = s.Matrix([xi*p, Db - d, xi*pb]).subs({D: xi*d, b: h + xi})
    flow = flow.applyfunc(s.cancel).subs(xi, 0).xreplace(field)
    d0, p0 = X/(2*h), 2*Xp/(h*X)
    start = {u: 0, d: d0, p: p0}
    for term in flow.subs(start):
        equal(term)
    N = flow.jacobian([u, d, p]).subs(start).applyfunc(s.cancel)
    equal(N[0, :], s.zeros(1, 3))
    equal(N[1:, 1:], -s.eye(2))
    equal(N**2, -N)
    kernel = s.eye(3) + (1-t)*N
    equal(kernel.subs(t, 1), s.eye(3))
    equal(t*kernel.diff(t), -N*kernel)
    # Differentiate the endpoint jet at fixed slice before setting b = h.
    Xh = s.Function("X")(h, psi)
    jet = s.Matrix([(b-h)*d0, psi + (b-h)*p0]).xreplace({X: Xh, Xp: Xh.diff(psi)})
    J = jet.jacobian([h, psi]).subs(b, h)
    J = J.xreplace({Xh: X, Xh.diff(psi): Xp})
    equal(J, s.Matrix([[-d0, 0], [-p0, 1]]))
    equal(J.det(), -d0)
    print("Horizon residue, integral kernel and matching Jacobian OK.")


def variation():
    chi, dp, dD, L, extra = s.symbols("chi dp dD L extra")
    n, e = D/(q*b**3), b*p
    # L = delta log q. Allow explicit variation of X as a second control.
    def dot(F):
        return (F.diff(D)*dD + F.diff(q)*q*L + F.diff(p)*dp
                + F.diff(X)*(Xp*chi + extra))

    def radial(F):
        return (F.diff(b) + F.diff(D)*Db + F.diff(p)*pb + F.diff(q)*q*ell
                + F.diff(chi)*dp + F.diff(dD)*dot(Db) + F.diff(L)*dot(ell))

    equal(2*radial(n), X/(q*b**4))
    equal(radial(n*e), Xp/(q*b**4))
    equal(dot(ell), e*dp/2)
    invariant = dot(n) - n*(e*chi/2 - L)
    equal(radial(invariant), extra/(2*q*b**4))
    h, g = s.symbols("h g")
    equal(-s.cancel(radial(n)).subs({b: h, X: -2*q*g*h**3}), g/h)

    alpha, C0, da, dC = s.symbols("alpha C0 da dC")
    # Source-free jets through order b^3. Higher terms vanish in the limit.
    q0 = 1 + s.integrate(ell.subs(p, alpha), (b, 0, b))
    D0 = (q0**2*(1 - C0*b**3/3)).series(b, 0, 4).removeO()
    initial = {q: q0, D: D0, p: alpha, chi: b*da, L: da*q0.diff(alpha)/q0,
               dD: da*D0.diff(alpha) + dC*D0.diff(C0)}
    equal(n.xreplace(initial).series(b, 0, 1).removeO(),
          b**-3 + alpha**2/(8*b) - C0/3)
    equal((e*chi/2 - L).xreplace(initial).series(b, 0, 4).removeO(),
          alpha*da*b**2/4)
    equal(s.cancel(invariant.xreplace(initial)).subs(b, 0), -dC/3)
    print("Variation OK. Boundary constant -delta C0/3, horizon g*delta h/h.")


def bounds():
    a, x, m, f, S, Sb = s.symbols("a x m f S S_b", positive=True)
    # Test the two branches of max(0, -S_b), using f_b = -b^2 m.
    for slope, loss in [(Sb, 0), (-Sb, Sb)]:
        test = 1 - b**2*S/2 - f*loss/(2*m)
        equal(f*slope - b**2*m*S + 2*m, 2*m*test + f*(slope + loss))
    remainder = s.integrate(a**2 - x**2, (x, b, a))
    floor = s.integrate(x**2, (x, b, a))
    equal((1 + remainder/floor)/a**2, 3/(a**2 + a*b + b**2))
    log_c = s.integrate(3*x/(2*(1+x+x**2)), (x, 0, 1))
    equal(log_c, 3*s.log(3)/4 - s.pi/(4*s.sqrt(3)))
    # With x=b/a, integrate the tail and solve g(h/a)^3 = C0 q_h
    # at the upper envelope q_h = c sqrt(h/a).
    R, c, C0, g = s.symbols("R c C0 g", positive=True)
    equal(s.integrate(1/(2*x), (x, 1, R)), s.log(R)/2)
    equal(s.integrate(s.sqrt(2)/x, (x, 1, R)), s.sqrt(2)*s.log(R))
    root = (c*C0/g)**s.Rational(2, 5)
    equal(g*root**3, C0*c*s.sqrt(root))
    caps = ((3/C0)**s.Rational(1, 3)*root, c*s.sqrt(root),
            s.sqrt(6) + s.sqrt(2)*s.log(root))
    data = {c: s.exp(log_c), g: s.Rational(3, 25),
            C0: s.Rational(29099934053735072928737, 1945764026641845703125)}
    for name, cap, limit in zip(("h", "q_h", "|phi|"), caps, (4679, 4096, 5390)):
        cap = cap.subs(data)
        if not 0 < cap.evalf(40) < s.Rational(limit, 1000):
            raise AssertionError(name)
        print(f"{name} cap = {cap.evalf(12)}")


if __name__ == "__main__":
    boundary()
    horizon()
    variation()
    bounds()
