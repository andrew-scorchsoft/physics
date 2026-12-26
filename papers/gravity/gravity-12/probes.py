"""Two imaginary-frequency shear probes in Gravity 12.

interval() takes the real coefficients B, with errors bounded on 3B.
Run this file for numerical cross-checks, with SciPy, SymPy and assertions.
Only the input splines are exact. They precede smoothing and analytic
approximation. The floating-point ODE checks do not certify the bounds.
"""
from math import exp, isfinite, log1p
from pathlib import Path
from runpy import run_path


def interval(kappa, B1, B2, C0, g, Kq, delta=0.0, *, refine=True):
    """Area bracket from B(i*kappa), B(2i*kappa) and max error delta in each 3B."""
    if not all(map(isfinite, (kappa, B1, B2, C0, g, Kq, delta))):
        raise ValueError("Inputs must be finite real numbers")
    if not (kappa > 0 and C0 >= g > 0 and Kq >= 1 and delta >= 0):
        raise ValueError("Require kappa > 0, C0 >= g > 0, Kq >= 1 and delta >= 0")
    x = kappa * (3*Kq/g) * (C0/3)**(2/3)
    P = (1.5*B2 - 6*B1)/kappa
    noise = 2.5*delta/kappa
    upper = min(P+noise, (C0/3)**(2/3))
    if upper <= 0:
        raise ValueError("No positive area is compatible with these inputs")
    # D = 3 Kq A_h / g. The measured upper bound improves the geometric one.
    if refine:
        x = kappa * (3*Kq/g) * upper
    lower = max(P-noise, 0)/(1 + (4/3)*x*x + 4*x**3)
    if lower > upper:
        raise ValueError("Incompatible area bounds")
    return lower, upper


def geometry(h, a, cells):
    """Compile exact polynomials on each cell for u = -log(1-b/h)."""
    from sympy import Poly, lambdify

    pieces = []
    for left, right, C, F in reversed(cells):
        b, = F.gens
        # Cancel at both endpoints before converting to binary floating point.
        reduced = F.exquo(Poly(h-b, b)) if right == h else F
        diff = (F-1).exquo(Poly(b*b, b)) if left == 0 else None
        funcs = lambdify(b, (C.as_expr(), reduced.as_expr(),
                             diff.as_expr() if diff is not None else 0), "math")
        start = 42.0 if right == h else -log1p(-float(right/h))
        end = -log1p(-float(left/h))
        pieces.append((start, end, funcs, right == h, left == 0))
    return float(h), float(a), pieces


def integrate(model, initial, rhs):
    """Propagate a horizon condition to b=0, restarting at every spline knot."""
    from scipy.integrate import solve_ivp

    h, a, pieces = model
    for start, end, funcs, last, first in pieces:
        def ode(u, y):
            gap = h*exp(-u)
            b = h-gap
            C, F, diff = funcs(b)
            d = 1-a*b*b
            v = (gap*F if last else F)/d
            V = v*(2*a*v/d-b*C)  # b''/b
            reg = (diff+a)/d if first else (v-1)/(b*b)
            return rhs(y, b, V, reg)*(gap/v)  # dz/du

        sol = solve_ivp(ode, (start, end), initial, method="DOP853",
                        rtol=3e-13, atol=2e-15)
        if not sol.success:
            raise ArithmeticError(sol.message)
        initial = sol.y[:, -1]
    return initial


def admittance(model, k):
    """Integrate a_k - k/b. Its boundary value is Y_k."""
    h = model[0]

    def rhs(y, b, V, reg):
        return k*((b*y+k)**2 + reg)

    return integrate(model, [h**-2-k/h], rhs)[0]


def wave(model, omega):
    """Independently propagate J exp(-i omega z) and its optical derivative."""
    import numpy as np

    def rhs(y, b, V, reg):
        D, W = y
        return np.array([W, V*D-2j*omega*W])

    D, W = integrate(model, [1.+0j, 0j], rhs)
    return 1j*omega + W/D


def probes(model, k, C0, g, Kq):
    """Check both waves and the area interval. Return B1, B2, lower, upper."""
    B = []
    for freq in (k, 2*k):
        Y = admittance(model, freq)
        assert abs(Y - freq*wave(model, 1j*freq)) < 2e-8
        B.append(-freq*Y/3)
    low, high = interval(k, *B, C0, g, Kq)
    raw = interval(k, *B, C0, g, Kq, refine=False)
    assert raw[0] <= low + 1.e-14 and high == raw[1]
    assert low <= model[0]**-2 <= high
    # Worst opposite errors in the measured coefficients.
    delta = 1e-8
    for sign in (-1, 1):
        e = sign*delta/3
        lo, hi = interval(k, B[0]+e, B[1]-e, C0, g, Kq, delta)
        assert lo <= model[0]**-2 <= hi
    return B[0], B[1], low, high


def check_exact_wave():
    """Solvable wave example b = h tanh(z/h), outside the charged model class."""
    from sympy import I, exp as exponential, simplify, symbols, tanh

    z, h, w, k = symbols("z h omega kappa", positive=True)
    b = h*tanh(z/h)
    V = simplify(b.diff(z, 2)/b)
    J = exponential(I*w*z)*(b/h-I*w*h)/(1-I*w*h)
    assert simplify(J.diff(z, 2)+(w*w-V)*J) == 0
    W = J/J.subs(z, 0)
    H = b.diff(z)*W-b*W.diff(z)
    m = W.diff(z).subs(z, 0)
    B = H.diff(z, 3).subs(z, 0)/6
    assert simplify(m-I*w-I/(h*h*w)) == 0
    assert simplify(3*B-w*w*m) == 0
    Y = -3*B.subs(w, I*k)/k
    assert simplify(2*Y-Y.subs(k, 2*k)-h**-2-2*k**2) == 0
    print("Solvable wave: P = h^(-2) + 2 kappa^2")


def check_rn():
    """Planar Reissner–Nordström with unit horizon and Q^2 = 4."""
    from sympy import Poly, symbols

    b = symbols("b")
    model = geometry(1, 0, [(0, 1, Poly(6-4*b, b), Poly(1-2*b**3+b**4, b))])
    for k in (.0005, .001, .01, .03, .2, .6, 1., 3.):
        probes(model, k, 6, 2, 1)
    assert abs(.0005*wave(model, .0005).imag - 1) < 1e-6
    # V = -6z + 4z^2 + ... gives c1=0, c2=6 and c3=8.
    for omega in (100., 100j, 100.+1.e-8j):
        t = 2j*omega
        c3 = ((wave(model, omega)-1j*omega)*t**2 - 6)*t
        assert abs(c3-8) < .01
    print("RN wave, admittance, viscosity and high-frequency checks passed")


def check_splines():
    path = Path(__file__).resolve().parents[3]/"explorations/stable-shear/verify.py"
    data = run_path(str(path))
    sol, rows = data["profiles"]()
    C0, g = float(sol[data["c0"]]), float(data["g"])
    print("Input splines only, kappa=0.0005")
    print("h      B(i*kappa)        B(2i*kappa)       lower        upper        area")
    for h, cells in zip(data["hs"], rows):
        model = geometry(h, data["a"], cells)
        B1, B2, low, high = probes(model, .0005, C0, g, 1.002)
        print(f"{float(h):.3f}  {B1:.11e}  {B2:.11e}  "
              f"{low:.9f}  {high:.9f}  {float(h**-2):.9f}")
        print("  Geometric bound only", interval(.0005, B1, B2, C0, g, 1.002, refine=False))
        print("  With error 1e-6 on 3B", interval(.0005, B1, B2, C0, g, 1.002, 1e-6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for numerical checks")
    check_exact_wave()
    check_rn()
    check_splines()
