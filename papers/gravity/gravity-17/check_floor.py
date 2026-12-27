"""Exact algebra for Gravity 17. Run from the repository with SymPy.

This checks local identities, not the existence, limiting or mode-domain proofs.
The G15 and G16 checks include the inherited cancellations and field equations.
"""
from pathlib import Path
from runpy import run_path

import sympy as s


def check(lhs, rhs):
    difference = s.factor(lhs - rhs)
    if difference != 0:
        raise AssertionError(difference)


def horizon():
    k, x, q, h, L = s.symbols("k x q h L", positive=True)
    d = 3 - k
    J = 2/d - 1/(d + s.Rational(1, 2))
    check(J.subs(k, 0), s.Rational(8, 21))
    check(s.diff(J, k).subs(k, 0), s.Rational(2, 9) - s.Rational(4, 49))

    # q denotes q_h. The primitive is anchored at the horizon.
    R = h**3/q * x**d
    C = 2 - s.sqrt(x)
    F = R*(2/d - s.sqrt(x)/(d + s.Rational(1, 2))) + 1 - h**3/q*J
    check(F.subs(x, 1), 1)
    check(x*F.diff(x), R*C)
    Zinv = -q*x**k*C.diff(x)/h
    check(Zinv.subs(x, 1), q/(2*h))
    U = -2*q**2*x**(2*k)*(d*(1-F) + R*(C - x*C.diff(x)/4))
    check(U.subs(x, 1), -9*q*h**3/4)
    check(U.subs(x, 1).subs({h**3: 21*L/8, q: L}), -189*L**2/32)
    check(U.diff(x).subs(x, 1)/(2*s.sqrt(k)), q*h**3*(1-34*k)/(16*s.sqrt(k)))
    f0 = s.simplify((1-F).subs({k: 0, h**3: 21*L/8, q: L}))
    check(f0, 1 - 7*x**3/4 + 3*x**s.Rational(7, 2)/4)
    check(f0.diff(x).subs(x, 1), -s.Rational(21, 8))
    print("Horizon tuning, scalar slope, reciprocal coupling and optical limit OK.")


def neutral():
    phi, w4, theta, e, q = s.symbols("phi w4 theta e q", real=True)
    W = 1 + phi**2/8 + w4*phi**4
    V = s.expand(8*W.diff(phi)**2 - 6*W**2)
    check(V.series(phi, 0, 5).removeO(), -6 - phi**2 + (4*w4 - s.Rational(3, 32))*phi**4)
    check((theta*(1 - s.exp(-phi**4))).series(phi, 0, 5).removeO(), theta*phi**4)
    check(8*(q*e/4)**2, q**2*(e**2/2 - 6) + 6*q**2)
    print("Neutral comparison coefficients OK.")


def flux():
    x, w, a = s.symbols("x w a", real=True, positive=True)
    F, P = s.symbols("F P", complex=True)
    Fx = s.I*w*a*x**2*P
    Px = s.I*w*a*F/x**2
    derivative = s.conjugate(Fx)*P + s.conjugate(F)*Px
    check(derivative + s.conjugate(derivative), 0)
    check(s.simplify((Px*F - P*Fx)/F**2), s.I*w*a*(x**-2 - x**2*(P/F)**2))
    print("Flux conservation and Riccati equation OK.")


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    run_path(str(here.parent / "gravity-15/check_extension.py"), run_name="__main__")
    run_path(str(here.parent / "gravity-16/check_completion.py"), run_name="__main__")
    horizon()
    neutral()
    flux()
