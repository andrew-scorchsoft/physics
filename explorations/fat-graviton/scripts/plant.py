"""Plant and recover: make fake data with a known size (or none), with random noise and offsets, and refit it."""
import sys
import numpy as np, fit as F, fat
rng = np.random.default_rng(int(sys.argv[2])); true = float(sys.argv[1]) / 1e3; n = int(sys.argv[3])
Ls = np.array([20, 35, 50, 60, 70, 75, 80, 85, 90, 95, 100, 106, 113, 121, 130, 142, 157, 175]) / 1e3
ch = [fat.change(L) for L in Ls]; plant = fat.change(true) if true else None; rows = []
for _ in range(n):
    p = np.array([0, 1, .0002]) + rng.normal(size=3) * [.0014, .0047, .0004]; p[2] = max(p[2], -.0002)
    f = lambda s: p[1] * (F.NEWTON(s + p[0], p[2]) * F.OFF_N + (plant(s + p[0], p[2]) if true else 0))
    N = f(F.S + rng.normal(size=len(F.S)) * F.dS) + rng.normal(size=F.D["N"].shape) * F.D["dN"]
    c0 = F.solve(N=N)[0]; c = np.array([F.solve(e, N=N)[0] for e in ch]); i = c.argmin()
    if c0 <= c[i]: best, i0 = 0, 0; cb = c0
    else: best, i0, cb = Ls[i], i, c[i]
    up = [np.interp(r, (c - cb)[i0:], Ls[i0:]) * 1e3 for r in (3.84, 6.17)]
    rows.append((best * 1e3, c0 - c[i], *up))
for r in rows: print("%.0f %.2f %.1f %.1f" % r)
