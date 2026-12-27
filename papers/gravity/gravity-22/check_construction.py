"""Exact identities for Gravity 22. No certification of existence or stability."""
from pathlib import Path
from runpy import run_path

import sympy as s


def check(a, b=0):
    diff = s.factor(a - b)
    if diff != 0:
        raise AssertionError(diff)


def reference():
    G, k, C, A, R, n, S = s.symbols("G k C A R n S", positive=True)
    I, f, u, H = n*(G-1), R*n, k*G**2, G*(G+S)
    dn = -(3-u)*n-C
    rates = {n: dn, C: -A, A: A*(1-k*H), R: R*(3-u),
             G: (-(2+S)*A/8-dn*(G-1))/n}

    def dot(v):
        return sum(s.diff(v, z)*dz for z, dz in rates.items())

    check(dot(f), -R*C)
    check(dot(I), -(2+S)*A/8)
    D0 = (3-u)*f + R*(C+A/4)
    check(dot(D0), -dot(u)*f-R*k*A*(G**2+H)/4)
    check(dot(D0), 2*k*G*(1-G)*D0)
    check((u+dot(D0)/(2*D0))/(2*s.sqrt(k)*G), s.sqrt(k)/2)
    check(D0/(3-k), f+R*(C+A/4-2*k*I-k*I**2*R/f)/(3-k))
    check((2-2*k/3)/(2*(3-k)), s.Rational(1, 3))
    check((u-k*H)/(2*s.sqrt(k)*G), -s.sqrt(k)*S/2)
    L, eta = s.symbols("L eta", positive=True)
    check(-s.sqrt(k)*eta*s.diff(s.sin(L), L)*(-s.Rational(1, 2))/2,
          s.sqrt(k)*eta*s.cos(L)/4)
    print("Reference, centring and electric identities passed.")


def transport():
    # d=3y^2-D0, d*=k y*^2. Rationalise sqrt(d)-sqrt(d*).
    y, p, R, k, G = s.symbols("y p R k G", positive=True)
    d = k*p**2+3*(y**2-p**2)
    root = s.sqrt(d)
    u, z = k*G**2, (y-p)/R
    dy = s.sqrt(u)*root-u*y
    dp = k*G*(1-G)*p
    dz = (dy-dp)/R-(3-u)*z
    check(s.expand((root+s.sqrt(k)*p)*(dz+3*z)), 3*s.sqrt(u)*(y+p)*z)
    # Beyond the horizon, s=(phi-psi)/sqrt(k) and Y=W/W_*.
    Y = s.Symbol("Y", positive=True)
    rad = s.sqrt(1+3*(Y**2-1)/k)
    check(s.expand(k*(rad-Y)*(rad+Y)/2), (3-k)*(Y**2-1)/2)
    print("Weighted error evolution and collar passed.")


def thermodynamics():
    d = s.Symbol("d", positive=True)
    H = s.Symbol("H", positive=True)
    hessian = s.Matrix([[d/H**2, (1/s.Integer(2)-d)/H],
                        [(1/s.Integer(2)-d)/H, d]])
    check(H**2*hessian.det(), d-1/s.Integer(4))
    check(hessian.inv()[1, 1], 4*d/(4*d-1))
    check((4*d/(4*d-1)).subs(d, s.Rational(3, 4)), s.Rational(3, 2))
    check((1/d).subs(d, s.Rational(3, 4)), s.Rational(4, 3))
    print("Hessian and response conversions passed.")


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    run_path(str(here.parent/"gravity-20/check_curvature.py"), run_name="__main__")
    reference()
    transport()
    thermodynamics()
    run_path(str(here/"check_energy.py"), run_name="__main__")
    run_path(str(here/"check_sharp.py"), run_name="__main__")
