"""Sanity checks for D44. Requires NumPy. No simulated detector data."""

from math import exp, pi, sqrt
import numpy as np
from numpy.polynomial.legendre import leggauss


def check_geometry():
    # The rest-frame diamond of height one is two cones.
    roots, weights = leggauss(8)
    volume = 2 * np.dot(weights / 4, 4 * pi / 3 * ((roots + 1) / 4) ** 3)
    assert abs(volume - pi / 24) < 1e-14
    # Integrate the product of two projected unit boxes on each half.
    overlap = np.dot(weights, (1 - (1 + roots) / 2) ** 2)
    assert abs(overlap - 2 / 3) < 1e-14
    shell = sqrt(pi / volume) / 4
    assert abs(overlap * shell / (2 * pi * sqrt(6)) - 1 / (6 * pi)) < 1e-14
    # In units of the spacing, recover the one-observer check near eq. (25)
    # of arXiv:2612.35925, 3-ball of radius 5.
    assert round(shell * 4 * pi * 5 ** 3 / 3) == 641
    # Check the null projection used to localise overlapping diamonds.
    for R in (10, 100, 1000):
        for longitudinal in (-1, 0, 1):
            for transverse_sq in (0, 1, 2):
                for s in (0, 0.5, 4):
                    x = R + longitudinal
                    t = sqrt(x * x + transverse_sq + s)
                    width = (transverse_sq + s) / (t + x)
                    assert abs(width - (t - x)) < 2e-13
                    assert 0 <= width <= (2 + s) / R


def mean_over_scale(R, rho, n, eliminate_time):
    """Compute E N / (rho**1.5/R) for two unit 4-cubes at (R,R,0,0).

    Independent coordinate differences have density (1-|x|)_+. Integrate
    transverse differences by symmetry. Eliminate either the time difference
    or the longitudinal difference using the squared proper time. Split
    each triangular factor at its kink when it is an integration variable.
    """
    roots, weights = leggauss(n)
    y = (1 + roots) / 2
    wy = weights * (1 - y)
    transverse_sq = y[:, None] ** 2 + y[None, :] ** 2
    x = np.concatenate((-y, y))[:, None, None]
    wx = np.concatenate((wy, wy))[:, None, None] / 2
    factors = wx * wy[None, :, None] * wy[None, None, :]
    # z = sqrt(rho) times squared proper time. Gaussian tail factor
    # below exp(-42) at z=18. Both roots are positive for test cases.
    total = 0.0
    for z, wz in zip(9 * (roots + 1), 9 * weights):
        shift = transverse_sq + z / sqrt(rho)
        root = np.sqrt((R + x) ** 2 + (shift if eliminate_time else -shift))
        triangular = np.maximum(1 - abs(root - R), 0)
        integral = np.sum(factors * triangular * R / (2 * root))
        total += wz * exp(-pi / 24 * z * z) * integral
    return total


if __name__ == "__main__":
    check_geometry()
    limit = sqrt(6) / 3
    print(f"Critical limiting mean {limit:.8f}, P(N>0) {1-exp(-limit):.8f}")
    print("R    integrate out time    integrate out longitudinal position")
    for R in (10, 100, 1000):
        rho = R ** (2 / 3)
        a = mean_over_scale(R, rho, 40, True)
        b = mean_over_scale(R, rho, 46, False)
        print(f"{R:4d} {a:16.8f} {b:20.8f}")
        assert abs(a - b) < 4e-5
        assert abs(a - limit) < 0.6 / R ** 2
    print("Geometry and mean checks passed. No distributional test.")
