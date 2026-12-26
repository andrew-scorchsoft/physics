"""A simpler way to switch gravity off: a Yukawa force of strength -1. The thesis table and arXiv 2611.38148 put its limit near 27 um."""
import numpy as np, fit as F, data
from scipy.optimize import brentq
c0 = F.solve()[0]; f = lambda l: F.solve(F.yukawa(l) and (lambda s, e, y=F.yukawa(l): -y(s, e)))[0]
print("range um: chi2 minus Newton ", "  ".join(f"{l*1e3:.0f}:{f(l)-c0:+.2f}" for l in np.array([10, 15, 20, 25, 30, 40]) / 1e3))
for r in (3.84, 6.17): print(f"limit at rise {r}: {brentq(lambda l: f(l) - c0 - r, .01, .06, xtol=1e-5)*1e3:.1f} um")
t = data.yukawa_table(); k = (t[:, 0] > .02) & (t[:, 0] < .04)
print("thesis: range um and its negative 95% limit ", [(round(a * 1e3), b) for a, b in t[k][:, [0, 4]]])
