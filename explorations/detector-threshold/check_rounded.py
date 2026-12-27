"""Numerical cross-checks for ROUNDED.md using only the standard library.

These test geometry, tilted mass and Gaussian averaging. They neither simulate
the random inverse nor estimate its finite-density error.
"""

from math import cos, exp, fsum, log, pi, sin, sqrt


RATE = 1.259323972  # Midpoint of the enclosure quoted in Gravity 21.


def root(f, left, right):
    """Bisection for a continuous function changing from positive to negative."""
    if f(left) < 0 or f(right) > 0:
        raise ValueError("Missing sign change")
    for _ in range(70):
        mid = (left + right) / 2
        if f(mid) > 0:
            left = mid
        else:
            right = mid
    return (left + right) / 2


def integrate(f, left, right, n):
    """Composite Simpson quadrature."""
    if n <= 0 or n % 2:
        raise ValueError("Use a positive even number of panels")
    h = (right - left) / n
    return h / 3 * (f(left) + f(right) + fsum(
        (4 if j % 2 else 2) * f(left + j * h) for j in range(1, n)
    ))


def close(observed, predicted, tolerance):
    if not abs(observed / predicted - 1) <= tolerance:
        raise ArithmeticError(f"Mismatch {observed} against {predicted}")


def geometry(R):
    beta = root(lambda v: R * (1 - v) - 2 * v / sqrt(1 + v*v), 0, 1)
    H = sqrt((1 + beta*beta) / (1 - beta*beta))
    D = R * sqrt((1 - beta) / (1 + beta)) + H
    # Independent lab construction. The difference of two radius-1/2
    # balls is a unit ball. Optimise (R+cos theta)^2 - (R-sin theta)^2.
    theta = root(lambda t: R * (cos(t) - sin(t)) - sin(2*t), 0, pi / 4)
    direct = sqrt((R + cos(theta))**2 - (R - sin(theta))**2)
    close(direct, D, 2e-13)
    return D, H


def check_gaussian(D, H):
    # Integrate the displacement density against the difference of the
    # two independent Gaussian positions in each axis, in standard units.
    def factor(s):
        return integrate(
            lambda u: exp(-u*u/2 - RATE * (u*s)**2 / D), -12, 12, 320
        ) / sqrt(2*pi)

    sd = 1 / sqrt(2 * RATE * H)
    at_zero = RATE * (RATE / (pi * D))**1.5
    overlap = at_zero * factor(sd/H) * factor(sd)**2
    direct = RATE * (RATE / pi)**1.5 / ((D + 1/H) * sqrt(D + H**-3))
    close(overlap, direct, 3e-13)
    # Integrating away two coordinates must recover CENTRE (5).
    area = integrate(lambda u: 2*pi*u * exp(-u*u), 0, 9, 2048) * D/RATE
    close(at_zero * area, sqrt(RATE**3 / (pi * D)), 1e-10)
    return overlap


def slices(d, scale, n):
    # At normal depth d, integrate over the three-dimensional cross-section.
    # Divide out the one-dimensional pulse squared and (pi/scale)^(3/2).
    gap = d * (1 - d)
    base = log(gap)**2

    def radial(y):
        remaining = gap - y*y/scale
        if remaining <= 0:
            return 0
        return y*y * exp(-2 * (log(remaining)**2 - base))

    return 4/sqrt(pi) * integrate(radial, 0, min(10, sqrt(scale*gap)), n)


def spheres(d, scale, n):
    # Independent four-dimensional polar integral. Here d is the inward
    # radial distance. The angular measure is 4 pi sin(theta)^2 d(theta).
    # Scale theta by sqrt(k) and integrate the cap without subtracting
    # almost equal cosines. Use the same normalisation as for slices.
    r = .5 - d
    if r <= 0:
        return 0
    k = scale*r

    def angular(y):
        theta = y / sqrt(k)
        return k * sin(theta)**2 * exp(-2 * k * sin(theta/2)**2)

    return 4/sqrt(pi) * r**1.5 * integrate(angular, 0, min(16, pi*sqrt(k)), n)


def mass_ratio(a, X, method, n):
    # Use d = exp(-w-y) near the logarithmic saddle. The common Jacobian
    # factor cancels between numerator and denominator. Truncate both
    # numerical integrations well beyond the contributing region.
    w = root(lambda u: a*X/2 - u*exp(u), 0, 50)
    scale = 2*a*X

    def integrand(u, numerator):
        d = exp(-w - u / (2*sqrt(1+w)))
        if d >= 1:
            return 0
        weight = d * exp(-2*log(d*(1-d))**2 - scale*d + 2*w*w + 5*w)
        return weight * method(d, scale, n) if numerator else weight

    den = integrate(lambda u: integrand(u, False), -16, 16, n)
    return integrate(lambda u: integrand(u, True), -16, 16, n) / den


if __name__ == "__main__":
    for separation in (4, 8, 100):
        D, H = geometry(separation)
        B = check_gaussian(D, H)
        print(f"R={separation}  D={D:.12g}  1/gamma={1/(RATE*D):.12g}  B_D={B:.12g}")

    _, H = geometry(4)
    error = 1.0
    for X in (100, 10_000, 10_000_000):
        ratios = [mass_ratio(RATE*H, X, method, n)
                  for method in (slices, spheres) for n in (192, 384)]
        for ratio in ratios:
            close(ratio, ratios[-1], 1e-8)
        if not abs(ratios[-1] - 1) < error:
            raise ArithmeticError("The scaled mass did not approach the prediction")
        error = abs(ratios[-1] - 1)
        print(f"R=4  X={X}  mass / leading term={ratios[-1]:.12g}")
    close(ratios[-1], 1, 5e-6)
