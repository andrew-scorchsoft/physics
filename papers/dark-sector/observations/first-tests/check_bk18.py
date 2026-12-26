"""Read the BK18 marginal r likelihood; print table checks and branch contrasts.

Data: https://lambda.gsfc.nasa.gov/data/suborbital/BICEPK_2021/BK18_r_likelihood_20210607.txt
Archive DOI: 10.71662/5etq-eh39. Paper: DOI 10.1103/PhysRevLett.127.151301.
Usage: python check_bk18.py [BK18_r_likelihood_20210607.txt]
The 95th percentile uses a uniform prior on r>=0 and integrates the
piecewise-linear curve over the finite tabulated range, ignoring its tiny tail.
Likelihood values below the first positive sample are labelled interpolations.
"""

from bisect import bisect_right
from hashlib import sha256
from math import exp, log
from pathlib import Path
import sys


EXPECTED_SHA256 = "b3320d2d5b739cbf04d23c2dc2f5275e706b861cc3a5eafa7e626121d0657889"
DEFAULT_PATH = Path(__file__).resolve().parent / "data/bk18/BK18_r_likelihood_20210607.txt"
BENCHMARKS = (("1e-20", 2.423539216405864e-5),
              ("3e-20", 1.3992310189835393e-5),
              ("1e-19", 7.663903922582238e-6))


def run(path):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != EXPECTED_SHA256:
        raise ValueError("The file differs from the archived BK18 product.")
    rows = [tuple(map(float, row.split())) for row in raw.decode().splitlines()
            if row.strip() and not row.lstrip().startswith("#")]
    rs, values = zip(*rows)
    if len(rs) != 100 or any(a >= b for a, b in zip(rs, rs[1:])) or min(values) < 0:
        raise ValueError("Unexpected numeric likelihood grid.")
    areas = [(r1-r0)*(v0+v1)/2 for (r0,v0),(r1,v1) in zip(rows, rows[1:])]
    target = 0.95 * sum(areas)
    for i, area in enumerate(areas):
        if target <= area:
            # Solve the cumulative integral within the interval by bisection.
            width = rs[i+1] - rs[i]
            v0, v1 = values[i:i+2]
            lo, hi = 0.0, 1.0
            for _ in range(55):
                x = (lo+hi)/2
                if width * (v0*x + (v1-v0)*x*x/2) < target:
                    lo = x
                else:
                    hi = x
            r95 = rs[i] + width*(lo+hi)/2
            break
        target -= area
    peak = max(values)
    print(f"knots={len(rs)}, first positive r={rs[1]:.9g}, max r={rs[-1]:.8g}")
    print(f"likelihood peak at grid r={rs[values.index(peak)]:.7f}")
    print(f"L(0)/L_gridmax={values[0]/peak:.7f}, r95={r95:.7f}")
    for mass, r in BENCHMARKS:
        j = bisect_right(rs,r) - 1
        frac = (r-rs[j])/(rs[j+1]-rs[j])
        linear = values[j] + frac*(values[j+1]-values[j])
        loglinear = exp(log(values[j]) + frac*log(values[j+1]/values[j]))
        print(f"m={mass} eV, r={r:.5g}, L(r)/L(0) linear={linear/values[0]:.7f},"
              f" log-linear={loglinear/values[0]:.7f}")


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_PATH)
