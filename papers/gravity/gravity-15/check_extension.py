"""Gravity 15. Run with Python 3 and SymPy.

Exact local identities and sign checks for setup.tex and extension.tex.
The estimates, continuation and analytic matching require separate arguments.
"""
import sympy as s


def check(lhs, rhs=0):
    residual = s.cancel(lhs - rhs)
    if residual != 0:
        raise AssertionError(residual)


def positive(expr):
    if s.factor(expr).is_positive is not True:
        raise AssertionError(f"Unverified sign of {expr}")


def neutral():
    W, a, c = s.symbols("W W_phi W_phiphi", positive=True)
    U, e = 8*a**2 - 6*W**2, 4*a/W
    u = e**2/4

    def field(H):
        return H.diff(W)*a + H.diff(a)*c

    check(e*field(W), u*W)
    check(U, 2*W**2*(u-3))
    check(field(U), W**2*e*field(e) + U*e/2)
    print("Neutral flow OK.")


def inverse():
    b, q, f, e, C = s.symbols("b q f e C")
    e1, e2, C1, C2 = s.symbols("e1 e2 C1 C2")  # logarithmic derivatives
    R, u, D, v = b**3/q, e**2/4, q**2*f, q*f
    flow = {b: b, q: u*q, f: -R*C, e: e1, e1: e2, C: C1, C1: C2}

    def dot(H):
        return sum(H.diff(t)*dt for t, dt in flow.items())

    K = -q*C1/b
    U = -2*q**2*((3-u)*f + R*(C-C1/4))
    X = U + b**4*K/2
    # Subtract the explicit b dependence before differentiating by field.
    Xp = s.cancel((dot(X) - 2*b**4*K)/e)
    Xpp = (dot(Xp) - 2*b**4*dot(K)/e)/e
    check(X, 2*D*(u-3) - 2*q*b**3*C)
    check(dot(D), (3+u)*D + X/2)
    check(b*D*dot(e/b), Xp - (D+X/2)*e)
    check(dot(v).subs({f: 0, C: 1})/b, -b**2)
    n, P = v/b**3, 2*((1+u)*C-C1)
    bLe = -dot(n*e1) + (Xpp/(q*b**3) - dot(n*e**2/2))*e
    check(e*bLe, 2*(C2-C1) - dot(C*e**2/2))
    check(e*bLe, -dot(P))
    Ls = b*n*e**2
    check(Ls, v*(e/b)**2)
    check(b/Ls, R/(4*u*f))
    print("Inverse equations, horizon slope, scalar operator and weights OK.")


def cancellation():
    u, y, F, R, C, C1, rem = s.symbols("u y F R C C1 rem")
    H = (3-u)*(1-F) + R*(C-C1/4)
    V = 3*(y**2-1) + (3-u)*F - R*(C-C1/4)
    # W=q*y, W_phi=q*(dot y+u*y)/(2 sqrt(u)).
    check(3*y**2-H, u+V)
    check(8*u*(u+V)/(4*u) - 6*y**2, -2*H)
    root = s.sqrt(u*(u+V))
    check((root-u-V/2)*(root+u+V/2), -V**2/4)
    dy = u + V/2 + rem - u*y
    B = (y-1+F/2)/R - C/6
    dB = B.diff(y)*dy + B.diff(F)*R*C + B.diff(R)*(3-u)*R + B.diff(C)*C1
    check(dB, -C1/24 + (3*(y-1)**2/2 + rem)/R)
    print("Superpotential and B0 cancellation OK. Coefficient -1/24.")


def tail():
    t, r, R, z = s.symbols("t r R z", positive=True)  # sqrt(x), sqrt(k)
    E = s.Symbol("E0")
    k, d, C = r**2, 3-r**2, 2-t

    def dot(H):
        return t*H.diff(t)/2 + d*R*H.diff(R)

    F = R*(2/d - t/(d+s.S.Half)) + E
    J = 2/d - 1/(d+s.S.Half)
    check(dot(F), R*C)
    check(F.subs(t, 1), R*J + E)
    check(dot(R/(k*d)), R/k)
    entry = 1/(2*d+1) - s.Rational(1, 8)
    barrier = s.Rational(7, 8) - d/(d+s.S.Half)
    ratio = (2-C)/24 + C/6 - F/(2*R)
    check(ratio.subs(t, r), -k/(3*d) + r*entry - E/(2*R))
    check(d*F-R*(C-dot(C)/4), R*t*barrier + d*E)
    P = 2*((1+k)*C-dot(C))
    check(P, 4*(1+k)-(1+2*k)*t)
    positive(-dot(P))
    gap = 4-P.subs(t, r)
    check(gap, (1+2*k)*r-4*k)
    for term in (entry, barrier):
        check(term.subs(r, 0), s.Rational(1, 56))
    # r=1/(2+z) covers 0<k<1/4. The gap needs smaller k.
    for term in (J, entry, barrier, 1-3/(2*d)):
        positive(term.subs(r, 1/(2+z)))
    positive(gap.subs(r, 1/(4+z)))
    M, I, N, Y, a = s.symbols("M I N Y a", positive=True)
    lower = N**2 - 2*M*s.sqrt(I)*N*(Y+s.sqrt(I)*N) + gap*Y**2
    final = (s.S.Half-2*M*I)*N**2 + (gap-2*M**2*I)*Y**2
    check(lower-final, (N-2*M*s.sqrt(I)*Y)**2/2)
    # Prefix model I=a*k^2, after taking the large-alpha limit.
    check(final.subs(I, a*k**2).subs(r, 0), N**2/2)
    check(s.cancel((gap-2*M**2*a*k**2)/r).subs(r, 0), 1)
    print("Tail integral, both 1/56 limits, sign ranges and form bound OK.")


def thermodynamics():
    # Actual charge forcing from varying the Maxwell term at fixed h.
    b, Q, g, Kp, q, C, Cb, e, eb = s.symbols("b Q g Kp q C Cb e eb")
    u, ub = e**2/4, e*eb/2
    Cbb = -Q**2*Kp*e/(b*q) - Cb*u/b
    Pb = 2*(ub*C + u*Cb - b*Cbb)
    force = -(Cb*e + (C-g)*eb)*e/(2*Q) - Q*e*Kp/q
    check(force, -Pb/(2*Q) + g*ub/Q)
    k, H, mu, dmu = s.symbols("k H mu dmu")
    Ph = 2*(1+k+s.S.Half)
    check(1-(4-Ph+4*k)/4, s.Rational(3, 4)-k/2)
    # Euler relation for the two rows of the Hessian.
    cross = (mu/2-Q*dmu)/H
    first = (g/(2*H)-Q*cross)/H
    check(H**2*(first*dmu-cross**2), (g+Q*mu)*dmu/2-mu**2/4)
    f = 1-2*b**3/3+b**4/4
    check(f.diff(b), -b**2*(2-b))
    check(f.subs(b, 2), -s.Rational(1, 3))
    check((14*H-16*H/4)/15, 2*H/3)
    print("Charge forcing, Hessian determinant, scalar-free comparison and shear separation OK.")


if __name__ == "__main__":
    neutral()
    inverse()
    cancellation()
    tail()
    thermodynamics()
