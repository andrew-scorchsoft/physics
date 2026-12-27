"""Exact local identities for Gravity 20, including the earlier algebra checks.

These tests do not certify the estimates, existence argument or mode assumptions.
"""
from pathlib import Path
from runpy import run_path

import sympy as s


def check(lhs, rhs):
    residual = s.factor(lhs - rhs)
    if residual != 0:
        raise AssertionError(residual)


x, k, delta = s.symbols("x k delta", positive=True)
den = 5 + 5*x + 5*x**2 - 3*x**3
g = 1 + 4*x**3/den
w = g**2 + 2*g/3 + delta*x*g
f0 = 1 - (8*x**3 - 3*x**4)/5
R0 = 12*x**3/5
V0 = f0/R0


def dot(expr):
    return s.factor(x*expr.diff(x))


def profile():
    check(den, 5 + 5*x + 2*x**2 + 3*x**2*(1-x))
    check(f0, (1-x)*den/5)
    check(dot(f0), -R0*(2-x))
    check(f0*g, 1 - (4*x**3 + x**4)/5)
    check(dot(f0*g) - 3*f0*g, -3-x**4/5)
    check(dot(g), 20*x**3*(x**2 + 2*x + 3)/den**2)
    check(g.subs(x, 1), s.Rational(4, 3))
    check(dot(g).subs(x, 1), s.Rational(5, 6))
    check(s.limit((g**2-1)/R0, x, 0), s.Rational(2, 3))
    print("Limiting geometry, scalar profile and endpoint coefficients OK.")


def electric():
    # Any constant normalisation cancels from the logarithmic derivatives.
    t, normalisation, q_h, h = s.symbols("t N q_h h", positive=True)

    def tail(expr):
        return s.Integral(expr.subs(x, t)/t, (t, x, 1))

    J = normalisation*s.exp(k*tail(w))
    q = q_h*s.exp(-k*tail(g**2))
    K = q*J/h

    def field(expr):
        return dot(expr)/(2*s.sqrt(k)*g)

    check(dot(J)/J, -k*w)
    check(dot(q)/q, k*g**2)
    check(dot(x*J)/(x*J), 1-k*w)
    slope = s.factor(field(K)/K)
    check(slope, -s.sqrt(k)*(s.Rational(2, 3) + delta*x)/2)
    curvature = s.factor(field(slope))
    check(curvature, -delta*x/(4*g))
    third = field(curvature)
    fourth_at_h = field(third).subs(x, 1)
    check(third.subs(x, 1), -27*delta/(1024*s.sqrt(k)))
    check(fourth_at_h, 2367*delta/(65536*k))
    check(fourth_at_h.subs(delta, k**s.Rational(2, 3)), 2367/(65536*k**s.Rational(1, 3)))
    print("Electric law, charge slope and four field derivatives of log K OK.")


def reconstruction():
    # Use independent symbols for g and its log derivative in the exact flow.
    G, Gdot, A, C, R, F, y, D = s.symbols("G Gdot A C R F y D", positive=True)
    weight = G**2 + 2*G/3 + delta*x*G
    u = k*G**2
    d = 3-u
    T = d*F - R*(C+A/4)
    V = 3*(y**2-1) + T
    P = 2*((1+u)*C + A)
    flow = {G: Gdot, A: A*(1-k*weight), C: -A, R: d*R, F: R*C,
            y: k*(G*s.sqrt(D) - G**2*y)}

    def along(expr):
        return sum(expr.diff(z)*dz for z, dz in flow.items())

    check(along(T), -along(u)*F + k*R*A*(G**2+weight)/4)
    check(-along(P), 2*k*((G**2+weight)*A - 2*G*Gdot*C))
    check(along(A)+(u-1)*A, -k*A*G*(s.Rational(2, 3)+delta*x))
    check(along(G**2 + V/k),
          2*G*Gdot*(1-F) + 6*y*(G*s.sqrt(D) - G**2*y) + R*A*(G**2+weight)/4)
    B = (y-1+F/2)/R - C/6 - (2-C)/24
    check((y-1)/R, B - T/(2*d*R) + (3*(2-C-A)-u*(3*C+2))/(24*d))
    print("Exact T, scalar form, superpotential root flow and entry identity OK.")


def limiting_identities():
    D = s.Symbol("D", positive=True)
    drive = dot(g**2)*f0 + R0*x*(g**2+w)/4
    check(drive + 6*(g*s.sqrt(D)-g**2),
          6*g*(s.sqrt(D)-1) + 3*delta*x**5*g/5)
    check((drive - 6*g**2)/(2*g), -3 + 3*delta*x**5/10)
    a0 = s.factor(4*V0*g*dot(g))
    check(a0, 20*(1-x)*(x**2+2*x+3)*g/(3*den))
    check(a0.subs(x, 0), 4)
    check(a0.subs(x, 1), 0)
    # The numerator of -a0' has strictly positive coefficients.
    signs = s.Poly(s.cancel(-a0.diff(x)*den**3), x)
    if min(signs.all_coeffs()) <= 0:
        raise AssertionError(signs)
    minus_Pdot = 2*((g**2+w)*x - dot(g**2)*(2-x))
    check(minus_Pdot + dot(a0) - a0**2/(4*V0*g**2), 2*delta*x**2*g)
    print("Limiting root flow, force, wave coefficient and positive surplus OK.")


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    run_path(str(here.parent / "gravity-19/check_bounded.py"), run_name="__main__")
    profile()
    electric()
    reconstruction()
    limiting_identities()
