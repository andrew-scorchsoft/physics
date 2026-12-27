"""Referee: why the report's 50 for the narrowest ripple is wrong. Same process, plain simulation with resampling, started at rest in the dip
(the authors start at the floor speed), with more copies. Exit at x = 4 and x = -5 (units of sigma)."""
import numpy as np
from numba import njit
from rebuild import sds
from dip2d import sig, ph, j, q
@njit(cache=True)
def go(q, sig, pm, w, v0, M, dt, T, bl, seed):
    np.random.seed(seed); x = np.zeros(M); v = np.full(M, v0); per = int(round(bl/dt)); nT = int(T/bl); out = np.zeros(nT); r = dt**.5
    for t in range(nT):
        n = 0
        for i in range(M):
            a, b = x[i], v[i]; ok = True
            for _ in range(per):
                s = sds(pm + sig*a, q)[0]/sig - 11.6*np.exp(-a*a/2/w/w)
                a += b*dt + r*np.random.normal(); b -= 3*(b - s)*dt
                if a > 4 or a < -5: ok = False; break
            if ok: x[n] = a; v[n] = b; n += 1
        out[t] = -np.log(n/M)/bl
        if n == 0: return out
        for i in range(n, M): k = np.random.randint(n); x[i] = x[k]; v[i] = v[k]
    return out
for v0, M, T in ((0., 40000, 3.), (9.6, 1500, 3.), (9.6, 40000, 3.)):
    o = go(q, sig, ph[j], .1, v0, M, .0005, T, .02, 3); n = len(o); print(f"start speed {v0}, {M} copies: rate in thirds {o[:n//3].mean():.2f} {o[n//3:2*n//3].mean():.2f} {o[2*n//3:].mean():.2f}", flush=True)
