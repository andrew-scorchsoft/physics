"""P73 independent trajectory test. OpenAI Codex, 30 December 2026. See FREEZE.md."""

from math import exp, hypot, inf, sqrt
from resource import RUSAGE_SELF, getrusage
from time import perf_counter, process_time

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import k1


def trace_ratio(a, b):
    # Unit dyads p p and q q, with p=(1,0,0,a), q=(1,0,0,b), metric +---.
    def contraction(c):
        return (1 - a*b)**2 - c*(1 - a*a)*(1 - b*b)
    return contraction(1/3) / contraction(1/2)


REST, MIXED, OPPOSITE = trace_ratio(0, 0), trace_ratio(0, 1), trace_ratio(-1, 1)


def force(z):
    return (1 + z) * exp(-z)


def reference(z):
    return z * k1(z) if z else 1.


def fit(m, w, t, r):
    g = sqrt(3*w / (4*force(m*r)))
    return m, g, t / (g*reference(m))  # b=1


def acceleration(modes, r):
    return REST * sum(g*g*force(m*r) for m, g, _ in modes)


def run():
    start = perf_counter()
    failures, discrepancies, estimates, equalities = [], [], [], []

    def check(valid, label):
        if not valid:
            failures.append(label)

    def equal(value, target, label):
        error = abs(value - target)
        equalities.append(error)
        check(error <= 2e-8, f"{label} error {error:g}")

    def impulse(z, speed):
        # Time in units of impact parameter. Divide twice the positive-time
        # integral by the massless full integral 2/speed at this impact.
        def integrand(time):
            rho = hypot(1., speed*time)
            return speed * force(z*rho) / rho**3

        value, estimate = quad(integrand, 0., inf, epsabs=1e-14, epsrel=2e-13)
        err = abs(value - reference(z))
        discrepancies.append(err)
        estimates.append(estimate)
        check(err <= 2e-9, f"kernel {z=} {speed=} error {err:g}")
        return value

    def bending(modes):
        return MIXED * sum(g*h*impulse(m, 1) for m, g, h in modes)

    def rays(modes, d):
        return OPPOSITE * sum(h*h*impulse(m*d, 2) for m, _, h in modes)

    def calibration(modes, r, label):
        equal(acceleration(modes, r), 1, label + " N")
        equal(bending(modes), 1, label + " X")

    print("Trace ratios", REST, MIXED, OPPOSITE)
    check(max(abs(REST - 4/3), abs(MIXED - 1), abs(OPPOSITE - 1)) < 1e-14, "trace")
    for speed in (1, 2):
        equal(impulse(0, speed), 1, f"massless {speed=}")

    for t in ((1/2, 1/2), (5/4, -1/4)):
        values = {0.5: [], 1.: []}
        for j in range(9):
            label = f"{t=} {j=}"
            m1 = fit(1/8 + j/16, 1/3, t[0], 1)
            m2 = fit(1 + j/4, 2/3, t[1], 1)
            modes = (m1, m2)
            calibration(modes, 1, label)
            reversed_modes = (m1, (m2[0], m2[1], -m2[2]))
            reverse_x = bending(reversed_modes)
            equal(reverse_x, t[0] - t[1], label + " reversed X")
            equal(acceleration(reversed_modes, 1), 1, label + " reversed N")
            for d, series in values.items():
                y = rays(modes, d)
                series.append(y)
                check(y > 4/3, f"{label} {d=} {y=}")
                equal(rays(reversed_modes, d), y, f"{label} {d=} reversed Y")
            print(label, "reversed X", reverse_x, "Y", values[0.5][-1], values[1.][-1])
        for d, series in values.items():
            print(t, d, "range", min(series), max(series))

    near = [fit(4, 1, 1, 1)]
    far = [fit(4, 1, 1, 2)]
    calibration(near, 1, "near")
    calibration(far, 2, "far")
    y_near, y_far = rays(near, 1), rays(far, 1)
    n_far = acceleration(far, 1)
    print("At unit distance", y_near, y_far, n_far)
    check(y_near > 4/3, f"{y_near=}")
    check(y_far < 0.1, f"{y_far=}")
    check(n_far > 10, f"{n_far=}")

    def slack(z, d, r):
        return force(r*z)*impulse(d*z, 2) - impulse(z, 1)**2

    for d in (1/8, 1/2, 1, 5/4, sqrt(2)):
        row = []
        for z in (0.01, 0.03, 0.1, 0.3, 1, 2, 4, 8):
            delta = slack(z, d, 2-d)
            check(delta >= -2e-9, f"{z=} {d=} {delta=}")
            row.append(delta)
        print("Boundary", d, row)
    opposite = slack(0.01, 1.8, 0.2)
    print("Reversal", opposite)
    check(opposite < -1e-5, f"{opposite=}")

    # Only now find the crossing. Strict decrease follows from F'(z)=-z exp(-z).
    y_low = rays(far, 0.05)
    print("Y at d=0.05", y_low)
    if y_low > 1 > y_far:
        root = brentq(lambda d: rays(far, d) - 1, 0.05, 1., xtol=1e-14)
        result = rays(far, root)
        print("Crossing", root, "residual", abs(result - 1))
        check(0.05 < root < 1, f"{root=}")
        equal(result, 1, "crossing")
    else:
        failures.append("no crossing")

    print("Max errors, equalities / kernel / quadrature estimate",
          max(equalities), max(discrepancies), max(estimates))
    print("Quadratures", len(estimates), "elapsed s", perf_counter() - start,
          "CPU s including imports", process_time(),
          "peak RSS (KiB on Linux)", getrusage(RUSAGE_SELF).ru_maxrss)
    check(len(estimates) <= 10_000, "quadrature count")
    print("FAIL" if failures else "PASS", failures)
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(run())
