"""Exact local algebra for Gravity 19 and inherited checks from Gravity 17.

Run with Python and SymPy. The estimates, matching and passage to limits
require the separate arguments in the paper.
"""
from pathlib import Path
from runpy import run_path

import sympy as s


def check(lhs, rhs):
    residual = s.factor(lhs - rhs)
    if residual != 0:
        raise AssertionError(residual)


def barrier(y, F, R, C):
    return (y-1+F/2)/R - C/6 - (2-C)/24


def cancellation():
    y, F, R, C, A, u = s.symbols("y F R C A u")
    V = 3*(y**2-1) + (3-u)*F - R*(C+A/4)
    root = s.sqrt(u*(u+V))
    N = root-u-V/2
    B = barrier(y, F, R, C)
    flow = {y: root-u*y, F: R*C, R: (3-u)*R, C: -A}
    check(sum(B.diff(t)*dt for t, dt in flow.items()), (3*(y-1)**2/2+N)/R)
    check(N*(root+u+V/2), -V**2/4)
    print("Barrier derivative and root remainder OK.")


def profile():
    x, k, eps, R, q, h, E0, y = s.symbols("x k eps R q h E0 y")
    d = 3-k

    def dot(H):
        return x*H.diff(x) + d*R*H.diff(R) + k*q*H.diff(q)

    C = 2-(1+eps)*x+eps*x**2
    A = -dot(C)
    J = 2/d-(1+eps)*x/(d+1)+eps*x**2/(d+2)
    F = R*J+E0
    check(dot(F), R*C)
    check(J.subs({x: 1, k: 0}), s.Rational(5, 12)-eps/20)
    check(F.subs({x: 1, R: h**3/q}).subs(q, h**3*J.subs(x, 1)/(1-E0)), 1)
    check((y-1)/R-barrier(y, F, R, C),
          -k/(3*d)+k*(1+eps)*x/(8*(d+1))+(d-2)*eps*x**2/(8*(d+2))-E0/(2*R))
    T = d*F-R*(C+A/4)
    check(T, R*(k*(1+eps)*x/(4*(d+1))+(d-2)*eps*x**2/(2*(d+2)))+d*E0)
    E = A-dot(A)
    check(E, 2*eps*x**2)
    check(dot(T), R*(k*A+E)/4)
    U = -2*q**2*(d*(1-F)+R*(C+A/4))
    check(U, -2*q**2*(d-T))
    check(dot(U)/(2*s.sqrt(k)), -q**2*(2*k*(d-T)-dot(T))/s.sqrt(k))
    K = -q*C.diff(x)/h
    check(dot(dot(K)).subs(x, 1)/(4*k), q*((1+eps)*k**2-2*eps*(k+1)**2)/(4*k*h))
    P = 2*((1+k)*C+A)
    check(-dot(P), 2*(k*A+E))
    check(4-P, 2*k*(1+eps)*x+2*(1-k)*eps*x**2-4*k)
    check(1-(4-P.subs(x, 1)+4*k)/4, 1-(k+eps)/2)
    print("Primitive, entry, surplus, scalar force, horizon curvature and P OK.")


def waves():
    Y, Z, G, Ydot, u, r, A, C, D, V = s.symbols("Y Z G Ydot u r A C D V")
    a, adot, Pdot, Adot = s.symbols("a adot Pdot Adot")
    B = r*G-A*Z/(2*D)
    X = Ydot+B-r*u*Y
    H = Adot+(u-1)*A
    # Keep the other two kinetic squares unchanged on both sides.
    outer = (4*V*u*X**2 + 4*D*(B+u*C*Y/D)**2
             + (4*u*r*D-Pdot-4*u**2*C)*Y**2 + 2*H*Y*Z + A*Z**2)
    g16 = (4*V*u*X**2 + 4*D*B**2 + 8*C*u*Y*B
           + (4*u*r*D*(1-u*(1-r))-Pdot)*Y**2 + 2*H*Y*Z + A*Z**2)
    check((outer-g16).subs(C, D*(1-r)), 0)
    squares = (4*V*u*(X+a*Y/(4*V*u))**2 + 4*D*(B+(u*C-a/4)*Y/D)**2
               + A*(Z+2*H*Y/A)**2/2)
    coeff = (4*u*r*D-Pdot-4*u**2*C+adot+2*a*r*u
             + (2*a*u*C-a**2/4)/D-a**2/(4*V*u)-2*H**2/A)
    check(outer+adot*Y**2+2*a*Y*Ydot, squares+A*Z**2/2+coeff*Y**2)
    print("Intermediate energy square completion before estimates OK.")


def plateau():
    b, q, f, e, K, Up, Kp, L, h, kap = s.symbols("b q f e K Up Kp L h kap")
    ne = q*f*e/b**3
    Xp = Up+b**4*Kp/2
    Xb = Xp*e/b+2*b**3*K
    check(2*ne*Xp/(q*b**4), 2*f*(Xb-2*b**3*K)/b**6)
    C = 2-kap*b/L
    tuned = s.solve(C.subs(b, h)-1, kap)[0]
    check(tuned, L/h)
    mass = s.integrate(b**2*C/L, (b, 0, h)).subs(kap, tuned)
    check(mass, 5*h**3/(12*L))
    check(mass.subs(h**3, 12*L/5), 1)
    print("Squared scalar momentum and plateau tuning OK.")


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    run_path(str(here.parent / "gravity-17/check_floor.py"), run_name="__main__")
    cancellation()
    profile()
    waves()
    plateau()
