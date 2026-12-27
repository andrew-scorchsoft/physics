"""Use G12's actual input splines to test the estimators, not just analytic mock data.

Each reading is obtained twice, by the canonical wave and by radial admittance.
These are floating-point checks. They do not certify the analytic construction.
"""
from math import copysign, fsum
from pathlib import Path
from runpy import run_path

from sampling import grid, interval

ROOT = Path(__file__).resolve().parents[2]


def check_polynomials():
    """Rational arithmetic for the signed step coefficients in IMAGINARY.md."""
    from sympy import Poly, Rational, symbols
    x = symbols("x")
    prev, cur = Poly(1, x), Poly(2*x-1, x)
    for n in range(1, 81):
        numerator = 1-cur
        den = Poly(2*n*n*(1-x), x)
        poly = numerator.to_field().exquo(den.to_field())
        assert poly.eval(1) == 1
        assert poly.degree() == n-1
        assert sum(map(abs, poly.all_coeffs())) <= Rational(1+7**n, 2*n)
        # Check the cancellation identity before any floating-point evaluation.
        assert (poly*den).as_expr() == numerator.as_expr()
        prev, cur = cur, Poly(4*x-2, x)*cur-prev
    print("80 signed step polynomials checked exactly")


def check_models():
    data = run_path(str(ROOT/"explorations/stable-shear/verify.py"))
    probes = run_path(str(ROOT/"papers/gravity/gravity-12/probes.py"))
    sol, rows = data["profiles"]()
    C0, g = float(sol[data["c0"]]), float(data["g"])
    M, Kq = (C0/3)**(2/3), 1.002
    rho = g/(3*Kq*M)
    print(f"M = {M:.9f}, capped radius = {rho:.9f}")
    print("mode     delta  n  H            estimate     clean-data bracket       worst error bound")
    for mode, s in (("real", 2.), ("laplace", 3.5)):
        for n, delta in ((5, 1.e-6), (7, 1.e-8)):
            freq, w, b = grid(mode, n, rho, s)
            cost = b*M+delta*fsum(map(abs, w))
            for h, cells in zip(data["hs"], rows):
                model = probes["geometry"](h, data["a"], cells)
                area = float(h**-2)
                readings = []
                for f in freq:
                    kappa = -1j*f if mode == "real" else f
                    y = probes["admittance"](model, kappa)
                    y_wave = kappa*probes["wave"](model, 1j*kappa)
                    assert abs(y-y_wave) < 3.e-8
                    readings.append(f*y.real)
                value, lo, hi = interval(mode, readings, rho, s, delta, M)
                assert lo <= area <= hi and abs(value-area) <= b*area+1.e-11
                for sign in (-1, 1):
                    noisy = [v+sign*copysign(delta, wt) for v, wt in zip(readings, w)]
                    obs, low, high = interval(mode, noisy, rho, s, delta, M)
                    assert low <= area <= high and abs(obs-area) <= cost+1.e-11
                print(f"{mode:7s}  {delta:.0e}  {n}  {area:.9f}  {value:.9f}  "
                      f"[{lo:.9f}, {hi:.9f}]  {cost:.9g}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_polynomials()
    check_models()
