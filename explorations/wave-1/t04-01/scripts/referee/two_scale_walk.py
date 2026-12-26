"""Try to break the author's CONJECTURE (claim 5 at every single scale).

Limit of a one-dimensional symmetric Levy walk with two widely separated length
scales: a jump is (coarse length y, fine phase theta). The return integral becomes
  P(s) = sum_k int du exp(-s psi(u,k)),  psi = b u^2 + a k^2 + sum l(1-cos(u y + k theta)).
Its spectral dimension must be at least 1. The author's search used four jump lengths
within a factor 100 of each other, so it did not probe this corner.
"""
import numpy as np
from scipy.optimize import minimize

K = np.arange(0, 41)[:, None]
W = np.where(K == 0, 1., 2.)
def ds(v, n, refine=1):
    b, a = 10**v[0], 10**v[1]
    l, y, th = 10**v[2:2+n], 10**v[2+n:2+2*n], v[2+2*n:]
    U = np.sqrt(40/b); D = b + (l*y*y).sum()/2
    N = int(min(2*U*max(6*np.sqrt(D), 4*y.max()), 60000)*refine) + 200
    u = (np.arange(N)+.5)*2*U/N - U
    keep = K[:, 0]**2*a < 45
    k, w = K[keep], W[keep]
    psi = b*u**2 + a*k**2
    for li, yi, ti in zip(l, y, th): psi = psi + li*(1-np.cos(u*yi+k*ti))
    e = w*np.exp(-psi)
    return 2*(psi*e).sum()/e.sum()

if __name__ == "__main__":
    rng = np.random.default_rng(11); best = 9
    for t in range(60):
        n = int(rng.integers(1, 5))
        lo = np.r_[-2.5, -1.4, -2*np.ones(n), -1*np.ones(n), np.zeros(n)]
        hi = np.r_[0.5, 1, 1.5*np.ones(n), 1*np.ones(n), 2*np.pi*np.ones(n)]
        def f(v):
            c = np.clip(v, lo, hi); e = 10**c
            D = (e[2:2+n]*e[2+n:2+2*n]**2).sum()/2
            return ds(c, n) - 1 + max(0, np.log10(e[0]/D)+.5) + ((v-c)**2).sum()
        r = minimize(f, rng.uniform(lo, hi), method="Nelder-Mead", options=dict(maxiter=180))
        c = np.clip(r.x, lo, hi); v = ds(c, n, 2)-1
        if v < best: best = v; arg = (n, c.round(3))
    print("lowest d_s - 1 over 60 optimised starts: %.5f" % best, arg)
