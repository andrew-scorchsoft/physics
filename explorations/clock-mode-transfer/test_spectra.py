"""Independent P49 test. Run with Python 3 and NumPy. No external data."""
from fractions import Fraction as Q
import math
import numpy as np


def design(x, alpha):
    x = np.array(x, dtype=float)
    n = len(x)
    y = alpha * x
    d = 1.0 / alpha - 1.0
    trace = 2 * n * d - d**2 * sum(y) / min(x)
    t = (math.sqrt(trace**2 + 4 * d**2 * (sum(y) * sum(1 / y) - n**2)) - trace) / 2
    target = 1 / (1 + d + t)

    # Inverse of the positive square root of G, via the constant direction.
    flat = np.ones((n, n)) / n
    inv = (np.eye(n) - flat) / math.sqrt(t) + flat / math.sqrt(t + n*d)
    K = np.diag(t*y) + d * (y[None, :] + y[:, None])
    B = inv @ K @ inv
    g = inv @ (d*y)
    H = np.zeros((n + 1, n + 1))
    H[1:, 1:] = (B + B.T) / 2
    H[0, 1:] = H[1:, 0] = g
    line, band, misses, gaps = [], [], [], []
    for xi, yi in zip(x, y):
        H[0, 0] = xi
        freq, states = np.linalg.eigh(H)
        weights = states[0, :]**2
        distance = abs(freq - yi)
        if xi == min(x):
            floor = freq[0]
        assert freq[0] >= -1e-9
        assert abs(sum(weights) - 1) < 1e-12
        line.append(sum(weights[distance <= 1e-9]))
        band.append(sum(weights[distance <= 1e-4]))
        misses.append(min(distance))
        gaps.append(np.sort(distance)[1])
    assert max(misses) <= 1e-9
    assert abs(floor) <= 1e-9
    assert abs(min(line) - target) <= 1e-8
    print(f'n={n}, predicted={target:.12f}, least line={min(line):.12f}, '
          f'least band={min(band):.12f}, floor={floor:.2e}')
    print(f'  worst frequency error={max(misses):.2e}, '
          f'nearest other line={min(gaps):.6g}, cond(G)={(t+n*d)/t:.6g}')
    return min(line), min(band)


def exclusion():
    """Upper enclosure for a test quadratic form using rational arithmetic."""
    eps, p, a = Q(1, 10000), Q(18, 25), Q(4, 5)
    x = [Q(1), Q(2), Q(4)]
    X = min(x)
    y = [a*xi for xi in x]
    # Coordinates: probe e, then the three rescaled band projections.
    w = [-2, 3, 0, -2]
    centre = X * w[0]**2
    radius = Q(0)
    for i, wi in enumerate(w[1:]):
        centre += 2*w[0]*wi*(X + y[i] - x[i])
        radius += 2*abs(w[0]*wi)*eps
        centre += wi**2 * (X + y[i]/p - x[i])
        radius += wi**2 * eps/p
        for j, wj in enumerate(w[1:i+1]):
            centre += 2 * wi * wj * X
            radius += 2 * abs(wi*wj) * eps/p * (y[i]+y[j]) / abs(y[i]-y[j])
    print(f'band certificate: centre cap={centre}, uncertainty={radius}, '
          f'upper bound={centre + radius}')
    assert centre + radius < 0


if __name__ == '__main__':
    line, band = design([1, 2, 4], 4/5)
    assert 0.710 < line < 0.713
    assert band < 0.72
    design([1, 1.25, 2, 3, 5], 3/4)
    design(range(2, 10), 9/10)
    exclusion()
