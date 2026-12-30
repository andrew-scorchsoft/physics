"""Run the frozen P74 synthetic tests on Linux with python -B test_p74.py."""

if __name__ == "__main__":
    import os
    import resource
    import signal
    import time

    start = time.monotonic()
    signal.alarm(120)
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_AS, (2**30, 2**30))
    resource.setrlimit(resource.RLIMIT_CPU, (120, 120))
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"

import warnings
from math import sqrt

import numpy as np
import scipy
from scipy.optimize import OptimizeWarning, linprog
from scipy.special import eval_legendre


INTERVALS = [(17/16, 5/4), (9/8, 2), (5/4, 5), (2, 10)]
TOL = 2e-7
ROW_SCALE = 2**14  # Keep small high-spin entries above the LP zero threshold.


def matrix(t, spins, scale):
    """Column j is (-1)^j P_j(sqrt(t)) / P_j(sqrt(b))."""
    return (-1)**spins * eval_legendre(spins, np.sqrt(t[:, None])) / scale


def fit(t, spins, scale, p):
    """Minimise r subject to |sum(c_j B_j) - (1-p) E| <= r E."""
    design = matrix(t, spins, scale)
    energy = 2*t - 1
    bounds = np.column_stack((np.vstack((design, -design)), -np.tile(energy, 2)))
    rhs = (1-p) * np.r_[energy, -energy]
    # SciPy passes 'threads' through to HiGHS and warns about the hand-off.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", r"Unrecognized options detected: .*'threads': 1.*",
                                OptimizeWarning)
        result = linprog(np.r_[np.zeros(len(spins)), 1.],
                         A_ub=ROW_SCALE*bounds, b_ub=ROW_SCALE*rhs,
                         bounds=(0, None), method="highs-ds",
                         options={"threads": 1, "dual_feasibility_tolerance": 1e-9,
                                  "primal_feasibility_tolerance": 1e-9})
    return result, np.min(abs(ROW_SCALE*bounds))


def errors(t, spins, scale, c, p):
    """Re-evaluate unscaled strengths by recurrence, checking the LP basis too."""
    x = np.sqrt(t.astype(np.longdouble))
    poly = [np.ones_like(x), x]
    for j in range(2, max(spins)+1):
        poly.append(((2*j-1)*x*poly[-1] - (j-1)*poly[-2])/j)
    weights = c.astype(np.longdouble) / scale
    impulse = sum((-1)**j * w * poly[j] for j, w in zip(spins, weights))
    residual = impulse / (2*x*x-1) + p - 1
    direct = matrix(t, spins, scale) @ c / (2*t-1) + p - 1
    return residual, max(abs(residual-direct))


def main():
    print(f"NumPy {np.__version__}, SciPy {scipy.__version__}, "
          f"long double mantissa {np.finfo(np.longdouble).nmant} bits plus leading bit")
    failures = []
    calls = 0
    smallest_entry = np.inf
    discrepancies = []
    minima = []

    def check(label, condition):
        if not condition:
            failures.append(label)
            print("FAIL", label)

    for i, (a, b) in enumerate(INTERVALS, 1):
        u = 0.5 + sqrt((a-0.5)*(b-0.5))
        w = a*b - (a+b)/3 + 1/5
        h = (sqrt(b-0.5) - sqrt(a-0.5))**2 / 2
        delta = h/(6*w-h)
        design = np.array([a, u, b])
        grid = a + (b-a)*(np.arange(257)+0.5)/257
        print(f"Interval {i}  u={u:.13g}  delta={delta:.13g}")

        # Only the two endpoints enter the calibration solve.
        spins = np.array([2, 4])
        scale = eval_legendre(spins, sqrt(b))
        endpoints = np.array([a, b], dtype=float)
        c = np.linalg.solve(matrix(endpoints, spins, scale), 2*endpoints-1)
        actual, diff = errors(design, spins, scale, c, 0)
        discrepancies.append(diff)
        minima.append(c.min())
        target = -h/(3*w)
        check(f"{i} calibration strengths", np.all(np.isfinite(c/scale) & (c/scale > 0)))
        check(f"{i} calibration errors", max(abs(actual-[0, target, 0])) <= TOL)
        print("  strengths", *(f"{x:.13g}" for x in c/scale),
              "endpoint max, signed u, u discrepancy",
              *(f"{x:.10g}" for x in (max(abs(actual[[0, 2]])), actual[1], actual[1]-target)))

        for J, p in [(J, p) for J in (4, 12, 24) for p in (0, 2/5)] + [(3, 0)]:
            label = f"{i} J={J} p={p}"
            spins = np.arange(0, J+1, 1 if J == 3 else 2)
            scale = eval_legendre(spins, sqrt(b))
            calls += 1
            result, entry = fit(design, spins, scale, p)
            smallest_entry = min(smallest_entry, entry)
            if not result.success:
                check(f"{label} solver {result.message}", False)
                continue
            c = result.x[:-1]
            minima.append(c.min())
            check(label+" strengths", np.all(np.isfinite(c) & (c >= -1e-9)))
            actual, diff = errors(design, spins, scale, c, p)
            discrepancies.append(diff)
            worst = max(abs(actual))
            if J == 3:
                even = spins % 2 == 0
                stripped, diff = errors(design, spins[even], scale[even], c[even], 0)
                discrepancies.append(diff)
                removed = max(abs(stripped))
                check(label+" odd fit", max(result.fun, worst) < TOL)
                check(label+" odd removed", removed >= delta-2e-6)
                print("  odd control, raw strengths", *(f"{x:.13g}" for x in c/scale),
                      f"max={worst:.8g} after={removed:.12g}")
                continue

            predicted = (1-p)*delta
            signed = max(abs(actual-predicted*np.array([1, -1, 1])))
            on_grid, diff = errors(grid, spins, scale, c, p)
            discrepancies.append(diff)
            peak = max(abs(on_grid))
            check(label+" objective", abs(result.fun-predicted) <= TOL)
            check(label+" design", abs(worst-predicted) <= TOL)
            check(label+" signs", signed <= 2e-6)
            check(label+" grid", peak <= predicted+2e-6)
            print(f"  {label} r={result.fun:.13g} measured={worst:.13g} "
                  f"dr={result.fun-predicted:.3g} signed_diff={signed:.3g} "
                  f"grid={peak:.13g} gap={predicted-peak:.4g} "
                  f"nonzero={spins[c != 0].tolist()}")

    print(f"LPs={calls} min_scaled={min(minima)} min_abs_LP_entry={smallest_entry:.6g} "
          f"max_evaluation_discrepancy={max(discrepancies):.6g}")
    check("optimisation budget", calls <= 40)
    print(f"{len(failures)} failed checks")
    return bool(failures)


if __name__ == "__main__":
    failed = main()
    usage = resource.getrusage(resource.RUSAGE_SELF)
    print(f"CPU affinity={os.sched_getaffinity(0)}, CPU={usage.ru_utime + usage.ru_stime:.4f}s, "
          f"wall={time.monotonic()-start:.4f}s, peak RSS={usage.ru_maxrss} KiB")
    raise SystemExit(int(failed))
