"""Chebyshev designs for shear, as derived in PROOF.md. Uses the standard library.

Readings are 3 Im B(omega) or -3 B(i kappa) in descending scale order.
The theorem concerns exact nodes and arithmetic. This implementation is
floating point and does not enclose roundoff or frequency calibration errors.
"""
from math import acosh, exp, expm1, fsum, isfinite, log, pi, sin


def _log_sinh(x):
    """Log of sinh(x) without a large positive exponential."""
    return x + log(-expm1(-2*x)) - log(2)


def grid(mode, n, rho, s):
    """Return positive scales, raw-reading weights and relative bias bound b.

    rho = g/(3*Kq*M), with M an area ceiling, or a justified smaller radius.
    The largest scale is rho/s. The error bound is b*H + delta*sum(abs(w)).
    """
    if mode not in ("real", "laplace"):
        raise ValueError("Use 'real' or 'laplace'")
    if type(n) is not int or n < (1 if mode == "real" else 2):
        raise ValueError("Require at least one real tone or two Laplace probes")
    if not (isfinite(rho) and rho > 0 and isfinite(s) and s > 1):
        raise ValueError("Require finite rho > 0 and finite s > 1")
    omega = rho/s
    if omega == 0:
        raise ArithmeticError("Frequency scale underflow")
    if mode == "real":
        m = 2*n - 1
        t = acosh(s)
        x = [sin((m-2*j)*pi/(2*m)) for j in range(n)]
        denominators = [m*z*z for z in x]
        log_b = log(8) - _log_sinh(t) - _log_sinh(m*t)
    else:
        m = n
        t = acosh(2*s - 1)
        x = [sin((m-j)*pi/(2*m))**2 for j in range(n)]
        denominators = x
        log_b = log(8*m) + _log_sinh(t) - log(s-1) - _log_sinh(m*t)
    frequencies = [omega*z for z in x]
    weights = [(-1)**(n-1+j)*(2 if j else 1)/(omega*d)
               for j, d in enumerate(denominators)]
    bias = exp(log_b)
    if not bias > 0 or min(frequencies) <= 0 or not all(map(isfinite, weights)):
        raise ArithmeticError("Grid exceeds floating point range")
    return frequencies, weights, bias


def interval(mode, readings, rho, s, delta, M):
    """Return estimate and area bracket, allowing absolute error delta per reading."""
    if not (isfinite(delta) and delta >= 0 and isfinite(M) and M > 0):
        raise ValueError("Require finite delta >= 0 and finite M > 0")
    if not all(map(isfinite, readings)):
        raise ValueError("Readings must be finite real numbers")
    _, w, b = grid(mode, len(readings), rho, s)
    estimate = fsum(a*y for a, y in zip(w, readings))
    noise = delta*fsum(map(abs, w))
    lo = max(0., (estimate-noise)/(1+b), estimate-noise-b*M)
    hi = min(M, estimate+noise+b*M)
    if b < 1:
        hi = min(hi, (estimate+noise)/(1-b))
    if hi <= 0 or lo > hi:
        raise ValueError("Data and bounds are incompatible")
    return estimate, lo, hi


def stability_scale(C0, g):
    """Return (area ceiling, disc radius) under the scalar form in STABILITY.md."""
    if not (isfinite(C0) and isfinite(g) and C0 >= g > 0):
        raise ValueError("Require finite C0 >= g > 0")
    M = (C0/3)**(2/3)
    L = (4.5+C0/g)*2**(2/3)*M/g
    if not (isfinite(L) and L > 0 and .125/L > 0):
        raise ArithmeticError("Stability scale outside floating point range")
    return M, .125/L


def stable_interval(mode, readings, C0, g, s, delta):
    """Use when tangent trials are admissible and nonnegative, without a q cap.

    Generate the frequencies using grid(mode, n, stability_scale(C0, g)[1], s).
    Do not use the capped Laplace relative error formula in this case.
    """
    M, rho = stability_scale(C0, g)
    if not (isfinite(delta) and delta >= 0 and all(map(isfinite, readings))):
        raise ValueError("Require finite readings and finite delta >= 0")
    _, w, b = grid(mode, len(readings), rho, s)
    estimate = fsum(a*y for a, y in zip(w, readings))
    noise = delta*fsum(map(abs, w))
    radius = noise + b*M/(120 if mode == "real" else 8)
    lo, hi = max(0., estimate-radius), min(M, estimate+radius)
    if mode == "real":
        lo = max(lo, (estimate-noise)/(1+b/120))
        if b < 120:
            hi = min(hi, (estimate+noise)/(1-b/120))
    if hi <= 0 or lo > hi:
        raise ValueError("Data and stability bounds are incompatible")
    return estimate, lo, hi
