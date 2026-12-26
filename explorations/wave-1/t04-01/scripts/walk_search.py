"""Search for a symmetric Levy process on the line or in space with d_s < d.

psi(p) = a p^2 + sum_i l_i (1 - j(p r_i)), j = cos (d=1) or sin(u)/u (d=3, isotropic shells).
exp(-s psi) is a true probability at every s. psi need NOT be a Bernstein function
of p^2, so our theorem doesn't cover it. Fixing s = 1 loses nothing (rescale a, l).
"""
import numpy as np
from scipy.optimize import minimize


def walk_ds(d, a, lam, r, refine=1):
    # the step must resolve the narrowest feature; a coarse grid gives false violations
    D = a + sum(l * x * x for l, x in zip(lam, r)) / (2 * d)
    pm = np.sqrt(45 / a)
    n = int(pm * max(6 * np.sqrt(D), 4 * max(r)) * refine) + 200
    p = (np.arange(n) + .5) * pm / n
    j = np.cos if d == 1 else (lambda z: np.sinc(z / np.pi))
    psi = a * p * p + sum(l * (1 - j(p * x)) for l, x in zip(lam, r))
    w = p ** (d - 1) * np.exp(-psi)
    return 2 * (psi * w).sum() / w.sum()


if __name__ == "__main__":
    rng = np.random.default_rng(5)
    for d in (1, 3):
        low = 9
        for t in range(60):
            k = int(rng.integers(1, 5))
            lo = np.r_[-3, -3 * np.ones(k), -1 * np.ones(k)]
            hi = np.r_[1, 2.0 * np.ones(k), 1.0 * np.ones(k)]

            def f(v):
                v = np.clip(v, lo, hi)
                # keep the walk genuinely away from plain Brownian motion
                e = 10 ** v
                D = (e[1:k + 1] * e[k + 1:] ** 2).sum() / (2 * d)
                pen = max(0, np.log10(e[0] / D) + .5)
                return walk_ds(d, e[0], e[1:k + 1], e[k + 1:]) - d + pen
            r = minimize(f, rng.uniform(lo, hi), method="Nelder-Mead",
                         options=dict(maxiter=250))
            v = np.clip(r.x, lo, hi)
            e = 10 ** v
            fine = walk_ds(d, e[0], e[1:k + 1], e[k + 1:], 4) - d
            low = min(low, fine)
        print("d=%d: lowest d_s - d found over 60 optimised starts: %.4g" % (d, low))
