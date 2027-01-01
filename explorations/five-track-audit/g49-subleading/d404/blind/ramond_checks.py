#!/usr/bin/env python3
"""Reproduce the open Ramond C(OO) vertical-wall checks.

Run with Python 3, NumPy, SciPy, SymPy and mpmath
    python ramond_checks.py

Notation follows N. B. Agmon, D-instantons and String Field Theory (2023),
Chapter 2.  L = alpha * lambda, A = alpha * L, T = pi*t, v = exp(-2*T).
Theta arguments have periods 2*pi and 2*pi*i*t. The nome used by mpmath
is sqrt(v). The sewing parameter q is distinct from both nomes.

We use the graded ordering of (A.50) and (2.94). With H = P_2 K_2 the
wall integral is W = integral H dT. The opposite overall sign, obtained
by using the printed (2.98) as the scale, gives -W. The sign is an input
convention, checked against the horizontal transgression below. Numerical
integration by itself cannot select a sign.

The finite part quoted here applies to this wall in the ordered limit
alpha -> infinity at fixed lambda, followed by lambda -> infinity.
The finite-stub calculations use one explicit interpolation satisfying
(2.87). A single upper semicircle and the doubled circle are evaluated
separately, with each angular average normalised to one.
"""

from dataclasses import dataclass
import math

import mpmath as mp
import numpy as np
from scipy.special import roots_legendre
import sympy as sp


def require(condition, message):
    """Keep the checks active even when Python is invoked with -O."""
    if not condition:
        raise AssertionError(message)


def check_zero(expression, label):
    residual = sp.factor(sp.cancel(expression))
    require(residual == 0, f"{label} failed, residual {residual}")


def check_sewing():
    """Verify (2.86) and (2.90) for general q, then set q=1 on the wall."""
    A, b, q, k, z, r, omega = sp.symbols("A beta q k z r omega")
    h = 1 + b**2
    d = h - k*b
    w1 = lambda point: A*(point + b)/(d - k*point)
    w2 = lambda point: A*(point - b)/(d + k*point)
    C = b*A**2 + q*k*d
    B = A**2*b**2 - q*d**2
    D = A**2 - q*k**2
    matrix = sp.Matrix([[C, B], [D, C]])
    Mz = (C*z + B)/(D*z + C)
    check_zero(matrix.det() - q*A**2*h**2, "matrix determinant")
    check_zero(w1(z)*w2(Mz) + q, "plumbing product")
    check_zero((Mz - z)*(D*z + C) - (B - D*z**2), "fixed points")

    # With r^2=B/D, conjugation by Z sends the sewing to a dilation.
    C0, D0 = sp.symbols("C0 D0")
    image = (C0*z + D0*r**2)/(D0*z + C0)
    Z = lambda point: (point - r)/(point + r)
    multiplier = (C0 - D0*r)/(C0 + D0*r)
    check_zero(Z(image) - multiplier*Z(z), "dilation multiplier")
    check_zero(Z(sp.I) - (1 + sp.I*r)/(1 - sp.I*r), "closed puncture")
    z2 = (A*b + d*omega)/(A - k*omega)
    s = (A*(b-r) + (d+k*r)*omega)/(A*(b+r) + (d-k*r)*omega)
    check_zero(w2(z2) - omega, "inverse local coordinate")
    check_zero(Z(z2) - s, "image of the local PCO contour")

    # x=2 atan(beta), delta=1/(A sin x), g=cos x-L f sin x.
    delta = h/(2*A*b)
    g = (h - 2*k*b)/h
    check_zero(C.subs(q, 1)/(A*h) - (1+delta**2*(1-g**2))/(2*delta),
               "cosh(T) on the wall")
    ratio = (1-delta**2*(1+g)**2)/(1-delta**2*(1-g)**2)
    check_zero((B/D).subs(q, 1) - b**2*ratio, "exact r squared")
    print("Sewing passed.  det M = q A^2 (1+beta^2)^2,  w1(z) w2(Mz) = -q.")


def check_leading_chart():
    """Integrate the leading chart exactly, retaining its true endpoints."""
    b, A, L = sp.symbols("beta A L", positive=True)
    x = 2*sp.atan(b)
    sin_x = 2*b/(1+b**2)
    cot_x = (1-b**2)/(2*b)
    T0 = sp.log(A*sin_x)
    check_zero(sp.diff(T0, b) - cot_x*sp.diff(x, b), "dT0 = cot(x) dx")
    density = -8*cot_x*sp.diff(T0, b)
    check_zero(density + 4*(1-b**2)**2/(b**2*(1+b**2)), "wall density")
    primitive = 4/b - 4*b + 16*sp.atan(b)
    check_zero(sp.diff(primitive, b) - density, "wall primitive")
    result = primitive.subs(b, 2*L) - primitive.subs(b, 1/(2*L))
    # The branch is fixed by L>0.
    result = result.subs(sp.atan(2*L), sp.pi/2 - sp.atan(1/(2*L)))
    exact = -16*L + 8*sp.pi + 4/L - 32*sp.atan(1/(2*L))
    check_zero(result - exact, "cut-off endpoints")
    expansion = sp.series(exact, L, sp.oo, 5)
    check_zero(expansion.removeO() - (-16*L + 8*sp.pi - 12/L + 4/(3*L**3)),
               "large-L expansion")
    print("Leading chart passed.  W0 =", exact)
    print("Large-L expansion       ", expansion)


def check_transgression():
    """Use independent finite-p horizontal formulae before the collar limit."""
    u, p = sp.symbols("u p", real=True)
    a, b = (p-u)/2, (p+u)/2
    K = -(sp.cot(u) + sp.cot(a) + sp.tan(b))/2
    H_vertex = 8*sp.pi*sp.csc(u)**2
    H_prop = 8*sp.pi*sp.csc(a)**2 - 16*sp.pi*sp.diff(K, p)
    residual = H_vertex - H_prop - 16*sp.pi*sp.diff(K, u)
    residual = residual.expand().subs({sp.csc(z)**2: 1 + sp.cot(z)**2 for z in (u, a)})
    check_zero(residual, "finite-p horizontal transgression")
    print("Transgression passed.  H_V - H_p = 16 pi dK/du at finite p.")


def check_theta_functions():
    """Compare independent representations using 65-digit arithmetic."""
    cases = [
        ("0.63", "0.39", "1.12", "0.28"),
        ("0.91", "1.18", "1.20", "0.30"),
        ("1.70", "2.42", "2.15", "1.93"),
        ("3.15", "0.05", "0.95", "4.20"),
    ]
    print("\nTheta tests, absolute errors")
    print("      t   max |Kproduct-Klog|     (2.109) with E       with -E^2")
    with mp.workdps(65):
        for t0, u0, pr, pi in cases:
            t, u, p = mp.mpf(t0), mp.mpf(u0), mp.mpc(pr, pi)
            nome = mp.exp(-mp.pi*t)

            def theta(n, z, order=0):
                # mpmath uses the half-angle, including for derivatives.
                return mp.jtheta(n, z/2, nome, order)/2**order

            def E(z):
                return theta(1, z)/theta(1, 0, 1)

            def D(n, z):
                return theta(n, z, 1)/theta(n, z)

            errors = []
            for n in (2, 3, 4):
                product = -(theta(n, 2*u)*theta(n, p-u)*E(p+u) /
                            (theta(n, 0)*theta(n, p+u)*E(2*u)*E(p-u)))
                log_form = D(n, p+u) - D(1, p-u) - D(1, 2*u)
                errors.append(abs(product - log_form))

            # Independent finite-modulus test of the sign using derivatives
            # of the product kernel, not the log-derivative identity.
            def K2(x, y):
                return -(theta(2, 2*x)*theta(2, y-x)*E(y+x) /
                         (theta(2, 0)*theta(2, y+x)*E(2*x)*E(y-x)))

            dp = mp.diff(lambda y: K2(u, y), p)
            du = mp.diff(lambda x: K2(x, p), u)
            bulk_difference = (-2*mp.diff(lambda x: D(1, x), 2*u)
                               + 2*mp.diff(lambda x: D(1, x), p-u) + dp)
            require(abs(bulk_difference-du) < mp.mpf("1e-52"),
                    "finite-modulus horizontal transgression")
            require(abs(bulk_difference+du) > mp.mpf("1e-12"),
                    "sign test inconclusive")

            # The same right side is tested against both left sides.
            third = mp.diff(lambda z: mp.log(E(z)), p, 3)
            base = third*sum((-1)**n*theta(n, 0)**6/theta(n, p)**2
                             for n in (2, 3, 4))
            rhs = 2*sum((-1)**n*theta(n, 0)**4*D(n, p) for n in (2, 3, 4))
            printed = abs(E(p)*base - rhs)
            corrected = abs(-E(p)**2*base - rhs)
            print(f" {t0:>6} {mp.nstr(max(errors), 5):>21} "
                  f"{mp.nstr(printed, 8):>19} {mp.nstr(corrected, 5):>15}")
            require(max(errors) < mp.mpf("1e-53"), "theta kernel mismatch")
            require(corrected < mp.mpf("1e-53"), "corrected identity mismatch")
            require(printed > mp.mpf("1e-14"), "printed test point inconclusive")


@dataclass(frozen=True)
class Grid:
    radial: int = 300      # Gauss-Legendre nodes in log(beta)
    angular: int = 40      # nodes in the local PCO angle
    powers: int = 6        # retained factors in each Jacobi product


def leading_wall(L):
    """Exact integral of the leading chart only."""
    return -16*L + 8*math.pi + 4/L - 32*math.atan(1/(2*L))


def angular_rule(count, upper):
    if upper:
        nodes, weights = roots_legendre(count)
        angles = math.pi*(nodes+1)/2
        weights = weights/2
    else:
        angles = 2*math.pi*(np.arange(count)+0.5)/count
        weights = np.full(count, 1/count)
    return np.exp(1j*angles)[:, None], weights[:, None]


def log_derivative(s, v, powers, sign):
    """D_n(z) for s=exp(i z), with sign=+1 for n=1 or -1 for n=2."""
    result = 0.5j*(s+sign)/(s-sign)
    for n in range(1, powers+1):
        vn = v**n
        result += 1j*sign*(-vn*s/(1-sign*vn*s) + vn/(s-sign*vn))
    return result


def wall(alpha, lam, grid=Grid(), *, upper=False):
    """Direct quadrature of H dT with exact q=1 sewing, at finite stubs.

    Use the positive-beta branch f=c(1-beta^2)/(1+beta^2), with odd
    extension to negative beta. The integration uses neither the analytic
    primitive nor a fitted subtraction. Return the complex result so that
    any residual imaginary part remains visible to the caller.
    """
    L = float(alpha)*lam
    A = float(alpha)*L
    require(L > 0.5 and alpha > 1, "invalid cut-off parameters")
    y_nodes, weights = roots_legendre(grid.radial)
    bound = math.log(2*L)
    b = np.exp(bound*y_nodes)
    h = 1 + b*b
    c = (0.5 - 3/(8*L**2))*(4*L**2 + 1)/(4*L**2 - 1)
    f = c*(1-b*b)/h

    # Dots here denote derivatives with respect to y=log(beta).
    k = b + L*f
    k_dot = b - 4*L*c*b*b/h**2
    d = h - k*b
    C = b*A*A + k*d
    C_dot = b*(A*A-k*k) + k_dot*(h-2*k*b) + 2*k*b*b
    Bcosh = C/(A*h)
    Bcosh_dot = (C_dot - 2*b*b*C/h)/(A*h)
    require(np.all(Bcosh > 1), "non-hyperbolic sewing")
    T_dot = Bcosh_dot/np.sqrt(Bcosh**2 - 1)
    v = np.exp(-2*np.arccosh(Bcosh))
    r = np.sqrt((b*b*A*A - d*d)/(A*A - k*k))
    # Rationalise beta-r to avoid cancellation in the long strip.
    minus = h*(h-2*k*b)/((A*A-k*k)*(r+b))
    plus = b+r
    omega, angular_weights = angular_rule(grid.angular, upper)
    s = (A*minus + (h-k*minus)*omega)/(A*plus + (h-k*plus)*omega)
    U = (1+1j*r)/(1-1j*r)
    require(np.all((v < np.abs(s)) & (np.abs(s) < 1)),
            "contour outside the chosen annular chart")

    # P_2 = theta_2(0)^4 / eta^12. Evaluate D_1(2u) on the real
    # axis to avoid subtracting two nearly equal complex phases.
    sin_u = 2*r/(1+r*r)
    cos_u = (1-r*r)/(1+r*r)
    sin_2u = 2*sin_u*cos_u
    cos_2u = 1-2*sin_u**2
    D1_2u = 0.5*cos_u/sin_u
    P2 = np.full_like(v, 16.0)
    for j in range(1, grid.powers+1):
        vn = v**j
        P2 *= ((1+vn)/(1-vn))**8
        D1_2u += 2*vn*sin_2u/(1-2*vn*cos_2u+vn**2)

    moving = (log_derivative(s*U, v, grid.powers, -1)
              - log_derivative(s/U, v, grid.powers, +1))
    H = P2*((moving*angular_weights).sum(axis=0)-D1_2u)
    return complex(bound*np.sum(weights*T_dot*H))


def check_quadrature():
    """Check independent angular prescriptions and numerical convergence."""
    alpha, lam = 500, 5
    print(f"\nDirect integration at alpha={alpha}, lambda={lam}, L={alpha*lam}")
    print(" radial angular powers            W full          W upper   max |Im W|")
    previous = None
    for grid in (Grid(150, 16, 3), Grid(250, 32, 5), Grid(400, 64, 8)):
        pair = [wall(alpha, lam, grid, upper=flag) for flag in (False, True)]
        imag = max(abs(z.imag) for z in pair)
        print(f" {grid.radial:6d} {grid.angular:7d} {grid.powers:6d} "
              f"{pair[0].real:17.9f} {pair[1].real:17.9f} {imag:12.2e}")
        require(imag < 1e-8, "imaginary residue in quadrature")
        if previous is not None:
            delta = max(abs(now-old) for now, old in zip(pair, previous))
        previous = pair
    require(delta < 1e-6, "quadrature did not converge")
    print(f"Last refinement, largest change {delta:.3e}.")
    print(f"Opposite printed-(2.98) scale, full wall {-pair[0].real:.9f}.")

    lam = 2
    target = 8*math.pi
    print(f"\nOrdered limit with lambda={lam}.  Expected W+16L -> {target:.10f}.")
    print("  alpha         L      W0+16L    Wfull+16L   Wupper+16L   alpha*(upper-full)")
    for alpha in (25, 100, 400, 1600, 6400, 25600):
        L = alpha*lam
        full = wall(alpha, lam)
        upper = wall(alpha, lam, upper=True)
        require(max(abs(full.imag), abs(upper.imag)) < 1e-8, "imaginary residue")
        print(f"{alpha:7d} {L:9d} {leading_wall(L)+16*L:11.6f} "
              f"{full.real+16*L:12.6f} {upper.real+16*L:12.6f} "
              f"{alpha*(upper.real-full.real):20.6f}")
    require(max(abs(z.real+16*L-target) for z in (full, upper)) < 0.015,
            "large-alpha finite part did not approach 8*pi")
    # The first harmonic averages to zero on the circle and to 2/pi
    # for sin(phi) on its upper half. Its integrated difference is
    # -256/(pi*alpha) to leading order.
    require(abs(alpha*(upper.real-full.real) + 256/math.pi) < 0.03,
            "upper semicircle first harmonic mismatch")




def check_accounting():
    """Keep a distinction between arithmetic and Jacobian assumptions."""
    L, x, c, N, gs, V = sp.symbols("L x c N gs V")
    F = (1-x**2)**2/(x**2*(1+x**2))
    kappa = (8*x*(x**2-1)/(1+x**2))*((x**2-1)/(4*x**3))/4
    check_zero(kappa-F/2, "auxiliary NS loop")
    check_zero(-4*F+8*kappa, "ratio of two integrands")
    spectator = -(x-1/x)/2
    check_zero(spectator.subs(x, 2*L)-spectator.subs(x, 1/(2*L))
               +2*L-1/(2*L), "spectator integral")
    pairs = N*(N-1)/2
    check_zero(-(8*pairs-2*N)/256 + pairs/32-N/128, "disc pairs")
    annulus = 2*L-sp.pi
    printed = annulus + 2*L+2*sp.pi -10*L-sp.pi +16*sp.pi
    W = -16*L+8*sp.pi
    check_zero(printed+6*L-16*sp.pi, "printed one-insertion sum")
    for sign, finite, slope in [(0,17,-6),(1,25,-22),(-1,9,10)]:
        a = 1/sp.Integer(128) + (printed+sign*W)/(128*sp.pi)
        check_zero(128*a-finite-slope*L/sp.pi, "conditional change to a1")
    for m, n, trace in [(2,2*sp.sqrt(2),-10*(L+c*sp.pi)+sp.pi/2),
                        (1,1/(2*sp.sqrt(2)),-20*(L+c*sp.pi)+4*sp.pi)]:
        U = -4*sp.sqrt(2)*(L+c*sp.pi)/(2*sp.sqrt(2)*m)
        Upp = 4*sp.pi/(2*sp.sqrt(2)*n)
        check_zero(10*U+Upp-trace, "bosonic determinant")
    check_zero(sp.diff((1+gs*V)**(-16),gs).subs(gs,0)+16*V, "Berezinian")
    print("Annulus, spectator, disc pairs, two Jacobian conventions and chapter sums passed.")


def check_paths():
    """Test nonuniform large-stub corrections for the chosen regular f."""
    s = sp.symbols("s", positive=True)
    g = 1-s/2
    coefficient = -16*sp.integrate((16+4*g)/s**4, (s,1,sp.oo))
    check_zero(coefficient+sp.Rational(272,3), "mixed-limit coefficient")
    print("\nDoubled wall with 16L added for two paths.  Mixed coefficient", coefficient)
    print("alpha      lambda=sqrt(alpha)     lambda=alpha/8")
    for alpha in (100, 400, 1600, 6400):
        pair = []
        for lam in (math.sqrt(alpha),alpha/8):
            L = alpha*lam
            val = wall(alpha,lam,Grid(330,32,6)).real
            pair.append(val+16*L)
            require(abs(val-leading_wall(L)-float(coefficient)*lam/alpha)<0.01,
                    "mixed-limit check failed")
        print(f"{alpha:5d} {pair[0]:21.6f} {pair[1]:19.6f}")


if __name__ == "__main__":
    check_sewing()
    check_leading_chart()
    check_transgression()
    check_theta_functions()
    check_quadrature()
    check_accounting()
    check_paths()
    print("All checks passed.")
