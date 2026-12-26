"""Kill test: planted ghosts first, then random positive densities."""
import numpy as np
from ds import ds, positive_G

S = 10.0 ** np.arange(-8, 8.1, 0.5)

print("Planted ghost G = 1/x - 1/(x+1), d=4:")
g = [ds(lambda x: x * (1 + x), s, 4)[0] for s in S]
print("  smallest s %.4f, largest s %.4f, min %.4f" % (g[0], g[-1], min(g)))
assert min(g) < 2.01 and abs(g[-1] - 4) < 1e-3
g = [ds(lambda x: 1 / (1 / x - 0.02 / (x + 1)), s, 4)[0] for s in S]
print("Planted weak ghost, 2%% negative weight: min %.5f" % min(g))
assert min(g) < 4 - 1e-3

rng = np.random.default_rng(1)
low, worst, n, skipped = 9.9, 0, 0, 0
for i in range(600):
    d = int(rng.integers(1, 12))
    F = positive_G(rng, massless=rng.random() < 0.7)
    for s in S[::2] * 10 ** rng.uniform(-.5, .5):
        try:
            v, e = ds(F, s, d, h=0.02)
        except ValueError:
            skipped += 1
            continue
        n += 1
        worst = max(worst, e)
        low = min(low, v - d)
print("random positive: %d values, min(d_s - d) = %.2e, worst quadrature error %.1e, skipped %d"
      % (n, low, worst, skipped))
assert low > -1e-6
