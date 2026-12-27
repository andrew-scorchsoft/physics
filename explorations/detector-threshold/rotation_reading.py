"""Small finite co-rotation solver for FLAT.md, MITIGATION.md and AVERAGE.md.

values, mean = readings(points, h, ell, N=8) uses eight aligned pairs.
Angles are in radians. Supply distinct (t,x,y,z) points in lab window units,
covering the union of all rotated windows and the causal diamonds joining
each pair. Extra points are harmless. No points are generated. A point on a
window boundary has zero pulse weight but can still affect interval counts.

For M points we build the causal order and interval counts once with bitsets
(exact order on binary64 inputs). The M² pair checks include intersections
of up to M bits. With E related pairs the N solves cost O(N(M+E)) arithmetic
operations and storage is O(M²+N). Pulse and chain arithmetic uses floats
and can lose accuracy through cancellation, underflow or overflow.
"""
from itertools import combinations
from math import cos, exp, fsum, isclose, isfinite, log, pi, prod, remainder, sin

from paired_reading import KAPPA, _count, _edges


def _pulse(point, shift, angle):
    t, x, y, z = point
    t, x = t-shift, x-shift
    if abs(t) >= 0.5 or abs(x) >= 0.5 or max(abs(y), abs(z)) > 1:
        return 0.0
    c, s = cos(angle), sin(angle)
    short, long = c*y+s*z, c*z-s*y
    depth = 0.25 - t*t - x*x - short**2 - 4*long**4
    return exp(-log(depth)**2) if depth > 0 else 0.0


def readings(points, h, ell, N=1, R=4, *, phase=0, relative=0):
    """Return (tuple of N readings, average) on one point set.

    Source angles are phase + j*pi/N, j=0,...,N-1. Add relative to each
    corresponding receiver angle. Keep relative=0 for the aligned theorem.
    """
    h, ell, R, phase, relative = map(float, (h, ell, R, phase, relative))
    if not (isinstance(N, int) and N >= 1):
        raise ValueError("N must be a positive integer")
    if not (all(map(isfinite, (h, ell, R, phase, relative))) and 0 < ell <= h and R >= 4):
        raise ValueError("Require finite parameters, 0 < ell <= h and R >= 4")
    points = sorted(tuple(map(float, p)) for p in points)
    if any(len(p) != 4 or not all(map(isfinite, p)) for p in points):
        raise ValueError("Each point needs four finite coordinates")
    if len(set(points)) != len(points):
        raise ValueError("Supply distinct points")
    eps, scale = (ell/h)**4, KAPPA*h**2*ell**4
    if not eps or not 0 < scale < float('inf'):
        raise ArithmeticError("Parameters exceed the usable floating-point range")
    weights = [_count(k, eps) for k in range(len(points))]
    rows = [[(i, weights[k]) for i, k, _ in row] for _, row, _ in _edges(points, h)]

    def solve(phi):
        field = []
        for p, row in zip(points, rows):
            field.append(fsum([_pulse(p, 0, phi)] + [w*field[i] for i, w in row]))
        return scale*fsum(f*_pulse(p, R, phi+relative) for f, p in zip(field, points))

    phase, relative = remainder(phase, pi), remainder(relative, pi)
    values = tuple(solve(phase + j*pi/N) for j in range(N))
    return values, fsum(values)/N


def _check():
    def before(p, q):
        return q[0] > p[0] and (q[0]-p[0])**2 > sum((q[k]-p[k])**2 for k in (1, 2, 3))

    # Dyadic fixture. Exhaust all chains, independently counting their marks.
    pts = [(-.25, .125, .25, 0), (0, 0, 0, .125), (1, 1, 0, 0),
           (2, 2, .25, 0), (2, 2, 0, .25), (3, 3, 0, 0),
           (4, 4, .125, 0), (4.25, 3.875, .25, 0)]
    for ell in (1, .75):
        for delta in (0, .37, pi/2):
            values, mean = readings(reversed(pts), 1, ell, 5, relative=delta)
            assert isclose(mean, sum(values)/5, rel_tol=1e-12)
            for j, value in enumerate(values):
                phi = j*pi/5
                terms = []
                for n in range(2, len(pts)+1):
                    for chain in combinations(pts, n):
                        edges = list(zip(chain, chain[1:]))
                        if all(before(p, q) for p, q in edges):
                            counts = [sum(before(p, r) and before(r, q) for r in pts)
                                      for p, q in edges]
                            terms.append(_pulse(chain[0], 0, phi)*_pulse(chain[-1], 4, phi+delta)
                                         * prod(_count(k, ell**4) for k in counts))
                assert isclose(value, KAPPA*ell**4*fsum(terms), rel_tol=1e-12)
            rotated = [(t, x, -z, y) for t, x, y, z in pts]
            turned, _ = readings(rotated, 1, ell, 5, phase=pi/2, relative=delta)
            assert all(isclose(a, b, rel_tol=1e-12) for a, b in zip(values, turned))

    # Two angle pairs on a single edge. Averaging pulses separately adds
    # cross terms and here gives a strictly smaller answer than pairing.
    edge = [pts[0], pts[-1]]
    short = exp(-log(.25-.25**2-.125**2-.25**2)**2)
    long = exp(-log(.25-.25**2-.125**2-4*.25**4)**2)
    direct = KAPPA * _count(0, 1)
    _, paired = readings(edge, 1, 1, 2)
    assert isclose(paired, direct*(short**2+long**2)/2, rel_tol=1e-12)
    assert paired > direct*((short+long)/2)**2
    assert readings([], 1, 1, 2) == ((0., 0.), 0.)
    print("30 exhaustive comparisons, joint rotations, paired average and empty case passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    _check()
