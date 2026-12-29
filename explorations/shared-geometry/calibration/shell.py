"""D201, P27. Can replays separate a synthetic volume change from a gate?

Run with Python 3, NumPy and SciPy. See FREEZE.md for all seeds and tests.
"""
from math import cosh, exp, factorial, floor, fsum, pi, sinh

import numpy as np
from scipy.integrate import quad


RHO = 4_000_000
Q = 0.81
GAIN = 4 * (1 / 4) * (1 / 6)
SHELLS = (1.1, 2.1)
REPEATS = 6


def central(b):
    """S0 with the prescribed mass element."""
    def integrand(u):
        r = b + 0.2 * u
        return 2 * exp(-r) / r * 140 * u**3 * (1 - u)**3

    return quad(integrand, 0, 1)[0]


def series_volume(b, z):
    """Independent expansion in moments of the source and the flat diamond."""
    # Expand exp(-0.2u)/(1 + 0.2u/b) and average powers of u ~ Beta(4,4).
    moment = 1.0
    partial_exp = 0.0
    terms = []
    for n in range(37):
        partial_exp += b**n / factorial(n)
        terms.append((-0.2 / b)**n * partial_exp * moment)
        moment *= (n + 4) / (n + 8)
    s = (2 / b) * exp(-b) * fsum(terms)
    # Average powers of r/z ~ Beta(3,2) in sinh(r)/r - 1.
    shape = fsum(12 * z**(2*k) / ((2*k+3) * (2*k+4) * factorial(2*k+1))
                 for k in range(1, 13))
    return 1 - s * shape / 6


def factor(r, s):
    # The removable singularity has the limiting value 1.
    ratio = np.divide(np.sinh(r), r, out=np.ones_like(r, dtype=float), where=r != 0)
    return 1 - GAIN * s * (ratio - 1)


def controls(duration, sources):
    """Compare the closed contrast with direct radial volumes and both series."""
    z = duration / 2
    flat = pi * duration**4 / 24
    shape = 12 * (z * sinh(z) - 2 * cosh(z) + 2) / z**4 - 1
    delta = -GAIN * (sources[0] - sources[1]) * shape
    direct = []
    series = []
    variance = []
    for b, s in zip(SHELLS, sources):
        def average(fn):
            return quad(lambda r: 4*pi*r**2 * (duration - 2*r) * fn(r), 0, z)[0] / flat

        f = average(lambda r: factor(r, s))
        inverse = average(lambda r: 1 / factor(r, s))
        direct.append(f)
        series.append(series_volume(b, z))
        variance.append([f / Q, (2 - Q) * f / Q, 2 * inverse / Q - 1])
        print(f'b={b} S0={s:.15f} F={f:.15f} min(f)={factor(z, s):.12f}')

    radial_error = abs(direct[0] - direct[1] - delta)
    series_error = max(abs(np.subtract(direct, series)))
    print(f'delta={delta:+.15f} half-gap={abs(delta)/2:.15f} '
          f'radial error={radial_error:.3g} max series error={series_error:.3g}')
    # Uncapped compound Poisson prediction, diagnostic only.
    sd = np.sqrt(np.sum(variance, axis=0) / (RHO * flat * REPEATS))
    print('contrast SD (passive, C, G)', *(f'{v:.12f}' for v in sd))
    return delta, radial_error <= 1e-10


def simulate(seed, z, s, exposure):
    """Only the matched count and the two trial totals reach the estimator."""
    rng = np.random.default_rng(seed)
    n = rng.poisson(Q * exposure)
    radii = z * rng.beta(3, 2, size=n)
    weights = factor(radii, s)
    keep = rng.random(n) < weights
    matches = int(keep.sum())
    cost_c = rng.geometric(Q, size=matches).sum()
    cost_g = rng.geometric(Q * weights[keep]).sum()
    return matches, int(cost_c), int(cost_g)


def main():
    sources = [central(b) for b in SHELLS]
    passed = True
    for i, duration in enumerate((2.0, 1.5)):
        exposure = RHO * (pi * duration**4 / 24)
        cap = floor(2 * exposure)
        print(f'T={duration} exposure={exposure:.10f} cap={cap}')
        delta, integrated = controls(duration, sources)
        passed &= integrated
        estimates = []
        print('seed matches C-trials G-trials passive C G')
        for j, s in enumerate(sources):
            block = []
            for k in range(REPEATS):
                seed = 201000 + 100*i + 10*j + k
                n, c, g = simulate(seed, duration / 2, s, exposure)
                # A required cost above the cap invalidates the estimate.
                fits = max(c, g) <= cap
                passed &= fits
                block.append([n / (Q * exposure), c / exposure if c <= cap else np.nan,
                              g / exposure if g <= cap else np.nan])
                print(seed, n, c, g, *(f'{v:.12f}' for v in block[-1]),
                      '' if fits else 'OVERRUN')
            estimates.append(np.mean(block, axis=0))
            print('mean', *(f'{v:.12f}' for v in estimates[-1]))
        contrast = estimates[0] - estimates[1]
        for name, value, target in zip(('passive (both)', 'C', 'G'), contrast,
                                       (delta, delta, 0.0)):
            error = abs(value - target)
            ok = error < abs(delta) / 2
            passed &= bool(ok)
            print(f'{name} contrast={value:+.12f} error={error:.12f}',
                  'PASS' if ok else 'FAIL')
    print('P27', 'PASS' if passed else 'FAIL')
    return 0 if passed else 1


if __name__ == '__main__':
    raise SystemExit(main())
