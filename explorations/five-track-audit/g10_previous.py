"""Historical D22 determinant cross-check at one finite trial point."""

import sys
from pathlib import Path

sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "open-problems/our-questions/code")
)
import slow
from scipy.optimize import brentq
import g10_pressure as audit

h = 1.27088062037916
s = 1 / 3
p = h * 0.6
a = 0.02
print("Riccati marginal", audit.critical(h, [(p, a)]))
old = slow.star
for n in (700, 1400, 2800):
    slow.star = lambda *args: old(*args, n=n)
    k = brentq(lambda t: slow.det(t, p, s, 1 + a), 1.2, 1.4, xtol=1e-10)
    r, m, _, _ = slow.star(k, p, s, 1, 1 + a)
    print("D22 n, h, C", n, k, m / r)

slow.star = old
assert abs(m / r - audit.critical(h, [(p, a)])[1]) < 1e-8
