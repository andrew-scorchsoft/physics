"""D248 synthetic beam replay. OpenAI Codex, 29 December 2026.

--self-test uses an unrelated analytic example. Run --frozen only after
publication of the prediction and FREEZE.md. Neither path reads target data.
"""
import argparse
from dataclasses import dataclass, replace
from math import cos, isclose, pi, radians, sin, sqrt

import numpy as np
from scipy.integrate import quad


@dataclass(frozen=True)
class Cuts:
    centres: tuple
    width: float  # half-width
    height: float  # all lengths nominal, including height
    leak: float
    moment_error: float
    variance: tuple
    rms: float
    inclination: tuple  # degrees
    brightness: tuple  # ratio of radial brightness to p
    distance: tuple


@dataclass(frozen=True)
class Source:
    speed: float  # at the inner centre
    exponent: float  # v proportional to R**(-exponent)
    distance: float
    inclination: float
    tilt: float  # brightness ratio 1 + tilt*s
    stream: float  # coefficient of cos(theta) in projected velocity
    variance: float
    errors: tuple  # applied after mixing


def unmixed(outputs, leak, error):
    """Enclose both pre-beam integrated raw moments for a symmetric beam."""
    if not 0 <= leak < 0.5:
        raise ValueError("Need a distinguishable pair with own channel dominant")
    scale = 1 - 2 * leak
    x, y = outputs
    centres = [((1 - leak) * a - leak * b) / scale for a, b in ((x, y), (y, x))]
    return [(z - error / scale, z + error / scale) for z in centres]


def weight(r, h):
    return r * (1 + (h / r)**2)**1.5  # J/r


def window(centre, raw, cuts):
    # Remove variance before bounding the norm of the line centres.
    if raw[1] < cuts.variance[0]:
        raise ValueError("No physical moment remains under these cuts")
    lo = max(0, sqrt(max(0, raw[0] - cuts.variance[1])) - cuts.rms)
    hi = sqrt(raw[1] - cuts.variance[0]) + cuts.rms
    left, right = centre - cuts.width, centre + cuts.width
    h = cuts.height
    qmin = weight(min(right, max(left, sqrt(2) * h)), h)
    qmax = max(weight(left, h), weight(right, h))
    i_min, i_max = map(radians, cuts.inclination)
    return (qmin * 2 * (lo / sin(i_max))**2 / cuts.brightness[1],
            qmax * 2 * (hi / sin(i_min))**2 / cuts.brightness[0])


def reduce_pair(outputs, cuts):
    raw = unmixed(outputs, cuts.leak, cuts.moment_error)
    inner, outer = [window(r, m, cuts) for r, m in zip(cuts.centres, raw)]
    delta = outer[0] - inner[1], outer[1] - inner[0]
    corners = [d * z for d in cuts.distance for z in delta]
    return min(corners), max(corners)


def agree(x, y):
    if not isclose(x, y, rel_tol=1e-10, abs_tol=1e-8):
        raise ArithmeticError(f"Independent calculations disagree: {x!r} vs {y!r}")


def simulate(src, cuts):
    """Gauss–Legendre in s with exact angular average. Truth uses p alone."""
    s, w = np.polynomial.legendre.leggauss(32)
    w *= (15 / 16) * (1 - s**2)**2
    light = w * (1 + src.tilt * s)
    agree(sum(light), 1)
    raw, force = [], []
    for centre in cuts.centres:
        r = centre + cuts.width * s
        v = src.speed * (cuts.centres[0] / r)**src.exponent
        projected = sin(radians(src.inclination)) * v + src.stream
        raw.append(float(light @ (projected**2 / 2 + src.variance)))
        force.append(float(w @ (weight(r, cuts.height) * v**2)))
    q = cuts.leak
    outputs = tuple((1 - q) * raw[i] + q * raw[1 - i] + src.errors[i]
                    for i in range(2))
    truth = src.distance * (force[1] - force[0])
    check_integrals(src, cuts, outputs, truth)
    return outputs, truth


def check_integrals(src, cuts, outputs, truth):
    """Adaptive quadrature in physical radius and explicit azimuth."""
    h, half = src.distance * cuts.height, src.distance * cuts.width
    origin = src.distance * cuts.centres[0]

    def v(r):
        return src.speed * (r / origin)**(-src.exponent)

    def moment(r):
        def profile(theta):
            u = v(r) * sin(src.inclination * pi / 180) * cos(theta)
            return (u + src.stream * cos(theta))**2 + src.variance
        return quad(profile, 0, 2 * pi)[0] / (2 * pi)

    flux_moments, signed = [], 0
    for sign, centre in zip((-1, 1), cuts.centres):
        mid = centre * src.distance

        def integrate(f):
            def term(r):
                s = (r - mid) / half
                return 15 * (1 - s*s)**2 / (16 * half) * f(r, s)
            return quad(term, mid - half, mid + half)[0]

        flux_moments.append(integrate(lambda r, s: (1 + s * src.tilt) * moment(r)))
        signed += sign * integrate(lambda r, s:
                                   (r*r + h*h)**1.5 / r * (v(r)**2 / r))
    agree(truth, signed)
    a, b = flux_moments
    exchanged = cuts.leak * (a - b)
    agree(outputs[0], a - exchanged + src.errors[0])
    agree(outputs[1], b + exchanged + src.errors[1])


def self_test():
    # Invented example. The line centre is 6 cos(theta), so both noiseless
    # channels read 18 + 3. The symmetric radial weight has mean r = centre.
    cuts = Cuts((3, 9), 1, 0, 0.25, 0.5, (2, 4), 1,
                (30, 30), (7/8, 9/8), (2, 3))
    source = Source(10, 0, 2.5, 30, 1/8, 1, 3, (0.5, -0.5))
    outputs, truth = simulate(source, cuts)
    agree(truth, 1500)
    agree(outputs[0], 21.5)
    agree(outputs[1], 20.5)
    raw = unmixed((21.5, 20.5), cuts.leak, cuts.moment_error)
    if raw != [(21, 23), (19, 21)]:
        raise ArithmeticError("Bad inverse beam or error interval")
    lo, hi = reduce_pair(outputs, cuts)
    left = 8 * 8 * (sqrt(15) - 1)**2 / (9/8) - 4 * 8 * (sqrt(21) + 1)**2 / (7/8)
    right = 10 * 8 * (sqrt(19) + 1)**2 / (7/8) - 2 * 8 * (sqrt(17) - 1)**2 / (9/8)
    agree(lo, min(2 * left, 3 * left))
    agree(hi, max(2 * right, 3 * right))
    print("Constant speed, truth and interval", truth, (lo, hi))
    assert lo < 0 < truth < hi
    # An unequal pair tests mixing in both directions. With v = 2r and
    # E_p[s^2] = 1/7, the luminosity tilt affects the moments alone.
    ramp = replace(source, speed=6, exponent=-1, stream=0, errors=(0, 0))
    outputs, truth = simulate(ramp, cuts)
    a, b = [3 + (c*c + 1/7 + c/28) / 2 for c in (3, 9)]
    agree(outputs[0], (3*a + b) / 4)
    agree(outputs[1], (a + 3*b) / 4)
    agree(truth, 10 * (9**3 - 3**3 + 18/7))
    lo, hi = reduce_pair(outputs, cuts)
    print("Rising speed, truth and interval", truth, (lo, hi))
    assert 0 < lo < truth < hi
    agree(window(3, (1, 5), cuts)[0], 0)
    try:
        unmixed((1, 1), 0.5, 0)
    except ValueError:
        pass
    else:
        raise ArithmeticError("Accepted a singular beam")
    print("Analytic self-test passed. No frozen cases run.")


def frozen():
    # Keep every frozen input and threshold local to this opt-in path.
    cuts = Cuts((6, 12), 0.5, 0.5, 0.1, 20, (60, 68), 2,
                (59, 61), (0.99, 1.01), (0.99, 1.01))
    flat = Source(150, 0, 1, 60, 0, 0, 64, (0, 0))
    point = replace(flat, exponent=0.5)
    held = Source(150, 0.08, 1.006, 59.4, 0.008, 1.5, 66, (15, -15))
    cases = [("flat", flat, cuts, True), ("point", point, cuts, False),
             ("hold-out", held, cuts, True),
             ("wide", flat, replace(cuts, rms=35), False)]
    print("case       output_1  output_2  truth  lower  upper  excludes  passes")
    failures = []
    for name, src, limits, positive in cases:
        outputs, truth = simulate(src, limits)
        lo, hi = reduce_pair(outputs, limits)
        excludes = lo > 10000
        passed = lo <= truth <= hi and (lo > 30000 if positive else not excludes)
        print(f"{name:10}", *(f"{x:.9f}" for x in (*outputs, truth, lo, hi)),
              excludes, passed)
        if not passed:
            failures.append(name)
    if failures:
        raise SystemExit("Frozen prediction failed for " + ", ".join(failures))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--self-test", action="store_true", help="Invented analytic case only")
    mode.add_argument("--frozen", action="store_true", help="After publication only")
    args = parser.parse_args()
    if args.self_test:
        self_test()
    elif args.frozen:
        frozen()
