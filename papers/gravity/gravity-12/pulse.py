"""Gravity 12. Estimate an area density from one cosine ramp or one real tone.

The two interval functions use only Python. Running the checks also needs
NumPy, SciPy and SymPy. Inputs use the conventions of the manuscript.
Inequalities are exact-arithmetic statements. Calculations here use floats.
"""
from math import isfinite, pi, sqrt


def _valid(scale, value, g, Kq, error):
    if not all(map(isfinite, (scale, value, g, Kq, error))):
        raise ValueError("All arguments must be finite")
    if scale <= 0 or g <= 0 or Kq < 1 or error < 0:
        raise ValueError("Require positive scale and g, Kq >= 1 and error >= 0")
    if value + error <= 0:
        raise ValueError("No positive area is compatible with this upper bound")


def normalise(d, work, A):
    """A = 16 pi G4. Use dissipated work per area per squared strain amplitude."""
    if not (isfinite(d) and isfinite(A) and isfinite(work) and d > 0 and A > 0):
        raise ValueError("Require finite inputs with positive d and A")
    return 16*d*A*work/pi**2


def ramp_interval(d, E, C0, g, Kq, error=0):
    """Half-duration d. E and its maximum absolute error are both normalised."""
    _valid(d, E, g, Kq, error)
    if not (isfinite(C0) and C0 >= g):
        raise ValueError("Require finite C0 >= g")
    upper = min(E+error, (C0/3)**(2/3))
    x = 3*Kq*upper/(g*d)
    lower = max(E-error, 0)/(1+4*(4*x**2/3+4*x**3))
    if lower > upper:
        raise ValueError("Incompatible area bounds")
    return lower, upper


def tone_interval(omega, R, g, Kq, error=0):
    """Positive real omega, R = 3 Im B / omega, error bounded in R."""
    _valid(omega, R, g, Kq, error)
    low = max(R-error, 0)
    return 2*low/(1+sqrt(1+24*(omega*Kq*low/g)**2)), R+error


def check_pair():
    # Use only the analytic area bounds. No statements about numerical wave errors.
    from fractions import Fraction as F

    x = 3*F(1002, 1000)/(F(12, 100)*600)
    upper = 1+4*(4*x**2/3+4*x**3)
    lower = F(40000, 38809)
    err = F(1, 100)
    threshold = F(102055, 100000)
    assert upper+err < threshold < lower-err
    print("Separation at d=600 with 0.010 normalised error")
    print("I at most %.9f, II at least %.9f" % (upper+err, lower-err))
    for area, limit in [(1., float(upper)), (float(lower), float(lower))]:
        for sign in (-1, 1):
            lo, hi = ramp_interval(600, limit+sign*.01, 14.955531, .12, 1.002, .01)
            assert lo-1e-14 <= area <= hi+1e-14
    assert abs(normalise(600, pi*pi/(16*600), 1)-1) < 1.e-14


def cosine_weight(u):
    """Probability density on positive scaled frequency u = d omega."""
    import numpy as np
    a = pi/2
    return pi*(np.sinc((u-a)/pi)/(u+a))**2


def check_weights():
    """Unit masses, pointwise majorant and exact-wave second moments.

    For b = h tanh(z/h) the response is h^-2 + omega^2. Its normalised
    excesses at d = 1 and kappa = 1 are therefore the two second moments.
    """
    import numpy as np
    from scipy.integrate import quad
    u = np.linspace(0, 100, 100001)
    kernel = lambda x: 12/(pi*(1+x*x)*(4+x*x))
    assert np.max(cosine_weight(u)/kernel(u)) < 4
    for power, exact in ((0, 1.), (2, 2.)):
        value = quad(lambda x: x**power*kernel(x), 0, np.inf)[0]
        assert abs(value-exact) < 1e-10
    # Use cos²(x) = (1+cos(2x))/2 in the tail, away from the removable pole.
    for power, exact in ((0, 1.), (2, pi*pi/4)):
        def tail(x):
            return pi*.5*x**power/(x*x-(pi/2)**2)**2
        total = (quad(lambda x: x**power*cosine_weight(x), 0, 4)[0]
                 + quad(tail, 4, np.inf)[0]
                 + quad(tail, 4, np.inf, weight="cos", wvar=2.)[0])
        assert abs(total-exact) < 1e-8
    print("Spectral weights and solvable-wave moments passed")


def check_rn():
    """Compare a real-frequency quadrature against the imaginary-axis flow.

    RN has h=1, g=2, C0=6 and V(0)=0. Integrate R-omega^2 numerically,
    adding the second moments exactly. Repeat at two frequency cutoffs.
    This is a floating-point consistency check, not interval arithmetic.
    """
    import numpy as np
    from scipy.special import roots_legendre
    from sympy import Poly, symbols
    from probes import admittance, geometry, integrate

    b = symbols("b")
    model = geometry(1, 0, [(0, 1, Poly(6-4*b, b), Poly(1-2*b**3+b**4, b))])
    previous = {}
    for cutoff in (16, 32):
        u, wt = roots_legendre(12*cutoff)
        omega, wt = (u+1)*cutoff/2, wt*cutoff/2

        def rhs(y, b, V, reg):
            a, w = np.split(y, 2)
            return np.concatenate((w, V*a-2j*omega*w))

        init = np.concatenate((np.ones_like(u), np.zeros_like(u))).astype(complex)
        a, w = np.split(integrate(model, init, rhs), 2)
        R = omega*(1j*omega+w/a).imag
        assert np.all(R >= 1-1e-8)
        for om, value in zip(omega, R):
            lo, hi = tone_interval(om, value, 2, 1)
            assert lo <= 1+1e-8 and hi >= 1-1e-8
        for d in (1., 4., 16.):
            k = 1/d
            K = 12*k**3/(pi*(omega**2+k*k)*(omega**2+4*k*k))
            diff = wt*(R-omega**2)
            P = 2*admittance(model, k)-admittance(model, 2*k)
            spectral = 2*k*k + diff @ K
            E = (pi/(2*d))**2 + diff @ (d*cosine_weight(d*omega))
            assert 0 < E-1 < 4*(P-1)
            assert abs(spectral-P) < (6e-6 if cutoff == 16 else 3e-7)
            lo, hi = ramp_interval(d, E, 6, 2, 1)
            assert lo <= 1 <= hi
            if d in previous:
                assert abs(E-previous[d]) < 1e-5
            previous[d] = E
            print(f"RN cutoff {cutoff}, d={d:2.0f}, E={E:.9f}, "
                  f"abs(P_real-P_imag)={abs(spectral-P):.2g}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for numerical checks")
    check_pair()
    check_weights()
    check_rn()
