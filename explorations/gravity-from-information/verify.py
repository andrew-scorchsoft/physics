"""Reproduce D139 tests. Dependencies: NumPy, SciPy, SymPy. No network."""
import os
import subprocess
import sys
from pathlib import Path
from fractions import Fraction
from math import factorial

root = Path(__file__).resolve().parent
os.chdir(root)
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
for script in ("thermo/check.py", "quantum/check.py", "quantum/adaptive.py",
               "exchange/check.py", "horizons/check.py", "foundations/check.py",
               "reviews/ref_exchange.py"):
    print(script, flush=True)
    subprocess.run([sys.executable, script], check=True)

import csv
from io import StringIO
from math import isclose
from reviews.ref_exchange import walk

out = subprocess.check_output([sys.executable, "discrete/links.py"], text=True)
computed = list(csv.reader(StringIO(out)))
expected = list(csv.reader(Path("discrete/results.csv").read_text().splitlines()))
assert len(computed) == len(expected) == 121 and computed[0] == expected[0]
for x, y in zip(computed[1:], expected[1:], strict=True):
    assert x[:4] == y[:4]
    for a, b in zip(x[4:], y[4:], strict=True):
        assert isclose(float(a), float(b), abs_tol=1e-10, rel_tol=1e-9)

# For the raw optimal gap check the blind N=6 minimum via the independent
# referee's walk counts. The error in <psi|D|psi> for ||D||=1 is <=(2+e)e.
# At degree 26 paths cannot distinguish cycles of length >=53 from a line.
e = Fraction(3**27, factorial(27))
error = (2+e)*e
gap = walk(6)
assert gap-error > Fraction(11739, 100000)
assert gap+error < Fraction(11740, 100000)
assert min(walk(n) for n in range(5,54) if n != 6) > gap+2*error
print("PASS: 120 graph settings and the strict worst-volume comparison")

