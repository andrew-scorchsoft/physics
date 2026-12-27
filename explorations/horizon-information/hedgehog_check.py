"""Symbolic identities for hedgehog.md. Requires Python and SymPy."""
import sympy as s


def zero(value):
    assert s.simplify(value) == 0, value


def geometry():
    chi, X, r, H, lam = s.symbols("chi X r H lam", positive=True)
    j = s.Symbol("j", integer=True)
    d = s.Rational(1, 2)
    W = s.exp(-chi)*(3-s.cos(2*chi)+s.sin(2*chi))
    for order, coeff in enumerate([2, 0, 2]):
        zero(W.diff(chi, order).subs(chi, j*s.pi)-coeff*s.exp(-j*s.pi))
    F = (1+d*d+lam**2)*X - 4*d*H*s.sqrt(X) + 3*H**2
    f = -lam**2 - (d-H*r)**2
    zero(1-(r*f).diff(r)-r**2*F.subs(X, 1/r**2))
    zero((X*F.diff(X, 2)/F.diff(X)).subs(X, 1/r**2)
         - d*H*r/(1+d*d+lam**2-2*d*H*r))
    # In coordinates z=exp(H T), x, pull back the ambient Minkowski metric.
    z, x = s.symbols("z x", positive=True)
    t = (z-1/z+z*H**2*x**2)/2
    Y = s.Matrix([t, H*x*z, z-t])
    eta = s.diag(-1, 1, 1)
    zero((Y.T*eta*Y)[0]-1)
    J = Y.jacobian([z, x])
    target = s.diag(-1/(H*z)**2, z**2)
    assert (J.T*eta*J/H**2-target).applyfunc(s.simplify) == s.zeros(2)
    # Verify the log-slope rule, with d/dw = -2 X d/dX.
    U = s.Function("F0")(X)
    y = U/(X*U.diff(X))
    zero((1-X*y.diff(X))/y-1-X*U.diff(X, 2)/U.diff(X))
    a, c = s.Rational(4, 3), s.Rational(9, 10)
    assert s.exp(2*(a-c))*(c/a)**2 > s.Rational(108, 100)


def principal_symbol():
    h, k, eps = s.symbols("h k eps", positive=True)
    # h=sqrt(X). Normalise F_X=1, F_XX=k/X. k is a formal indeterminate.
    p, q, m, n = s.symbols("p q m n")
    Z = s.Matrix([[p, q], [m, n]])
    D = h*s.eye(2)+eps*Z
    C = D*D.T
    X = s.trace(C)/2
    S = s.trace(C*C)/2-X**2
    density = X+k*(X-h**2)**2/(2*h**2)-(1+k)*S/(4*h**2)
    Hess = density.diff(eps, 2).subs(eps, 0)
    stf = (Z+Z.T-s.trace(Z)*s.eye(2))/2
    skew = (Z-Z.T)/2
    norm2 = lambda A: s.trace(A.T*A)
    zero(Hess-norm2(Z)-k*s.trace(Z)**2+(1+k)*norm2(stf))
    zero(Hess.subs({m: 0, n: 0})-((1+k)*p*p+(1-k)*q*q)/2)
    tau = -k-(1-k**2)/2
    zero(Hess+2*tau*Z.det()-(1-k**2)*norm2(stf)/2
         -(1-k)**2*norm2(skew)/2-(1+k)**2*s.trace(Z)**2/4)


def scalar_pulses():
    r, b, H, lam, z = s.symbols("r b H lam z", positive=True)
    cutoff = s.Function("C")
    a2 = H**2*(r-b)**2+lam**2*(b+s.Integral(cutoff(z), (z, b, r)))/r
    q0 = 1+(H*b)**2-4*H**2*b*r+3*H**2*r**2
    zero(1+(r*a2).diff(r)-q0-lam**2*cutoff(r))
    zero(a2.subs(r, b).doit()-lam**2)

    eta, t, a, mass = s.symbols("eta t a mass", positive=True)
    radius = s.Function("r")(eta)
    u = s.Function("u")(eta, t)
    # Four-dimensional wave operator on a spherical field, omitting sin(theta).
    weight = a**2*radius**2
    wave = (-(radius**2*u.diff(eta)).diff(eta)+radius**2*u.diff(t, 2))/weight
    for sign in [-1, 1]:
        R = u.diff(eta)+sign*u.diff(t)
        transport = R.diff(eta)-sign*R.diff(t)
        source = -s.log(radius**2).diff(eta)*u.diff(eta)-a**2*mass**2*u
        zero(transport-source+a**2*(wave-mass**2*u))
    plus, minus = u.diff(eta)+u.diff(t), u.diff(eta)-u.diff(t)
    zero(plus*minus/a**2-(u.diff(eta)**2-u.diff(t)**2)/a**2)


if __name__ == "__main__":
    geometry()
    principal_symbol()
    scalar_pulses()
    print("Stationary scalar, lapse, dS coordinates, continuation, map symbol and pulse identities passed.")
