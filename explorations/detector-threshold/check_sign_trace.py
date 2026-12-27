"""Check D87 gains and, optionally, labelled JSON-lines traces of the full reading.

    python check_sign_trace.py [trace1.jsonl ...]

Each line gives rho, L, points (lab t,x,y,z), fig (8 plus 8 values) and
broad (1 plus 1). The checks condition on the recorded sample. They test
the solver and the noiseless readouts, not the distribution of the points.
"""
import argparse
from fractions import Fraction
import json
from math import comb, pi
from pathlib import Path

from mpmath import mp
import numpy as np
from scipy.special import roots_legendre


CENTRES = [(y, z) for z in (310, 365) for y in (-105, -35, 35, 105)]  # thousandths


def disc_table(polar):
    """Return nu masses and peak heights for each Figure 4 gain before rescaling."""
    u, w = roots_legendre(128 if polar else 160)

    def phi4(x):
        return np.exp(-4 * np.log(0.25 - x*x)**2)

    normaliser = (w @ phi4(u/2) / 2)**2
    if polar:
        r = (1 + u[:, None])/2
        theta = pi*(u + 1)
        y, z = r*np.cos(theta), r*np.sin(theta)
        jac = r*pi/2
    else:
        # Cartesian slices across the unit disc. Substitute y=sin(t) to
        # remove the square root in the half-length of the vertical slice.
        t = pi*u[:, None]/2
        y, z = np.sin(t), u*np.cos(t)
        jac = pi*np.cos(t)**2/2
    weights = 2 * 0.02**2 * jac * np.outer(w, w) / normaliser  # both antipodes
    bump_squared = np.exp(2 - 2/(1-y*y-z*z))
    masses, peaks = [], []
    for a, b in CENTRES:
        measure = weights * phi4(a/1000 + 0.02*y) * phi4(b/1000 + 0.02*z)
        masses.append(measure.sum())
        peaks.append(1/np.sqrt((measure*bump_squared).sum()))
    return np.array([masses, peaks])


def check_gains():
    masses, peaks = disc_table(False)
    np.testing.assert_allclose([masses, peaks], disc_table(True), rtol=2e-12, atol=0)
    positive = CENTRES + [(-a, -b) for a, b in CENTRES]
    centres = positive + [(b, a) for a, b in positive]
    assert all(4*((abs(b)-20)**2-(abs(a)+20)**2) > 250000 for a, b in positive)
    assert all((a-c)**2+(b-d)**2 > 40**2 for i, (a, b) in enumerate(centres)
               for c, d in centres[:i])
    print(f"Figure 4 positive supports: area {len(positive)*pi*0.02**2:.12g}, "
          f"nu mass {masses.sum():.12g}")
    print("Unit-norm peak heights", *(f"{p:.12g}" for p in peaks))
    print("Peak factors after rescaling", *(f"{p:.15g}" for p in peaks/peaks.max()))
    return peaks/peaks.max()


def incoming_edges(points, L):
    # All coordinates are binary64. Integerise exactly with a common
    # denominator to test the strict cone even for nearly null pairs.
    rows = [[x.as_integer_ratio() for x in p] for p in points]
    scale = max((q for row in rows for _, q in row), default=1)
    events = [[n * (scale//q) for n, q in row] for row in rows]
    past = [set() for _ in events]
    future = [set() for _ in events]
    for j, (t, x, y, z) in enumerate(events):
        for i, (s, u, v, w) in enumerate(events[:j]):
            if (t-s)**2 > (x-u)**2 + (y-v)**2 + (z-w)**2:
                past[j].add(i)
                future[i].add(j)

    # Direct binomial expectation from the six terminating decimals in G21.
    # Compute every distinct weight as a rational before converting it.
    coeff = list(map(Fraction, ("1", "-11.162625", "34.121125",
                                "-54.2645", "47.01", "-16.704")))
    weights = {}

    def weight(n):
        if n not in weights:
            value = sum(b * comb(n, k) * (L*L - 1)**(n-k)
                        for k, b in enumerate(coeff[:n+1]))
            value *= Fraction(80000, 79403 * (L*L)**(n+1))
            weights[n] = mp.mpf(value.numerator)/value.denominator
        return weights[n]

    return [[(i, weight(len(past[j] & future[i]))) for i in sorted(past[j])]
            for j in range(len(events))]


def pulse(point, offset):
    log_weight = mp.zero
    for i, x in enumerate(point):
        d = x - (offset if i < 2 else 0) + mp.mpf("0.5")
        if not 0 < d < 1:
            return mp.zero
        log_weight -= mp.log(d * (1-d))**2
    return mp.exp(log_weight)


def receiver(point, peaks):
    W = pulse(point, 4)
    if not W:
        return []
    factors = []
    for side, (y, z) in enumerate((point[2:], point[2:][::-1])):
        for j, (a, b) in enumerate(CENTRES):
            for sign in (-1, 1):
                r2 = ((1000*y-sign*a)**2 + (1000*z-sign*b)**2)/400
                if r2 < 1:
                    gain = sign * mp.mpf(float(peaks[j])) * mp.exp(1-1/(1-r2))
                    factors.append((8*side+j, W*gain))
        Q = 4*(z*z-y*y)
        if Q > 0:
            factors.append((16+side, W*2*z*mp.exp((1-1/Q)/20)))
    return factors


def solve(record, peaks):
    rho = mp.mpf(record["rho"])
    L = int(record["L"])
    assert L == record["L"] and L >= 1 and rho > 0
    points = sorted(record["points"])
    edges = incoming_edges(points, L)
    points = [list(map(mp.mpf, row)) for row in points]
    receivers = [receiver(p, peaks) for p in points]
    amplitudes = [pulse(p, 0) for p in points]
    outputs = [mp.zero]*18
    # Group the original chain sum by number of vertices. Each iteration
    # extends all chains by one edge, including all possible skipped vertices.
    for _ in points:
        if not any(amplitudes):
            break
        for a, factors in zip(amplitudes, receivers):
            for j, factor in factors:
                outputs[j] += a*factor
        amplitudes = [mp.fsum(amplitudes[i]*w for i, w in terms) for terms in edges]
    assert not any(amplitudes)
    kappa = 170737*mp.sqrt(6)/(8*79403)
    T2 = mp.sqrt(rho)/L
    return [s*kappa/(T2*rho) for s in outputs]


def decision(values):
    half = len(values)//2
    return mp.sign(mp.fsum(x**2 for x in values[:half])
                   - mp.fsum(x**2 for x in values[half:]))


def check_symmetry(peaks):
    # A single intermediate point contributes both directly through the
    # interval count and as an extra visited vertex.
    with mp.workdps(60):
        source = [0, 0, 0, 0]
        receivers = [[4.25, 4, a/1000, b/1000] for a, b in CENTRES]
        midpoint = [x/2 for x in receivers[0]]
        for L in (1, 2):
            example = dict(rho=4, L=L, points=[source, midpoint, receivers[0]])
            u0 = mp.mpf(80000)/(79403*L**2)
            u1 = u0 * (1 - mp.mpf("12.162625")/L**2)
            kappa = 170737*mp.sqrt(6)/(8*79403)
            reference = (kappa*L/8 * pulse(list(map(mp.mpf, source)), 0)
                         * pulse(list(map(mp.mpf, receivers[0])), 4)
                         * float(peaks[0]) * (u1 + u0**2))
            assert mp.almosteq(solve(example, peaks)[0], reference, rel_eps=mp.mpf("1e-25"))
            sample = [source, midpoint] + receivers
            example["points"] = sample
            values = solve(example, peaks)
            assert all(values[:8]) and not any(values[8:16]) and values[16] and not values[17]
            for sign in (-1, 1):
                example["points"] = [[t, x, sign*z, sign*y] for t, x, y, z in sample]
                swapped = solve(example, peaks)
                target = values[8:16] + values[:8] + values[16:][::-1]
                assert all(mp.almosteq(a, sign*b, rel_eps=mp.mpf("1e-45"))
                           for a, b in zip(swapped, target))


def check_trace(path, peaks):
    largest = mp.zero
    draws = active_fig = active_broad = 0
    with path.open() as stream, mp.workdps(60):
        for draws, line in enumerate(stream, 1):
            record = json.loads(line)
            assert len(record["fig"]) == 16 and len(record["broad"]) == 2
            saved = list(map(mp.mpf, record["fig"] + record["broad"]))
            expected = solve(record, peaks)
            for i, (a, b) in enumerate(zip(saved, expected)):
                error = abs(a-b)/max(abs(b), mp.mpf("1e-290"))
                assert error <= mp.mpf("1e-9"), (path, draws, i, a, b, error)
                largest = max(largest, error)
            for group in (slice(0, 16), slice(16, 18)):
                assert decision(saved[group]) == decision(expected[group]), (path, draws, group)
            active_fig += any(expected[:16])
            active_broad += any(expected[16:])
    assert draws, f"Empty trace {path}"
    print(f"{path}: {draws} draws, {active_fig} nonzero Fig 4, {active_broad} nonzero broad, "
          f"largest relative error {float(largest):.4g} (denominator floor 1e-290)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("traces", nargs="*", type=Path)
    args = parser.parse_args()
    factors = check_gains()
    check_symmetry(factors)
    for trace in args.traces:
        check_trace(trace, factors)
