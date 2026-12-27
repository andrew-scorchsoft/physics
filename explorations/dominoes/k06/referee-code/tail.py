"""Referee: the actual one-variable-plus-momentum tail of the number of e-folds in the example, by importance sampling.
d phi = pi dN + sig dW, d pi = -3(pi - s) dN. Kick the noise only after the step (entry with the background speed).
Tilt: the noise is given a constant mean -u sig per e-fold where the slope is below twice the floor; weight exp(int u dW + ...)."""
import numpy as np, sys
from numba import njit
from scipy.special import erfc
from rebuild import M, T, sds
@njit(cache=True)
def run(q, sig, p0, v0, pe, u, dt, n, seed, nmax=40.):
    np.random.seed(seed); t = np.empty(n); lw = np.empty(n); sd = dt**.5
    for i in range(n):
        p, v, N, w = p0, v0, 0., 0.
        while p < pe and N < nmax:
            x = np.random.normal()*sd; s = sds(p, q)[0]; U = u if s < 2*q[2] else 0.
            p += v*dt + sig*(x - U*dt); v -= 3*(v - s)*dt; w += U*x - U*U*dt/2; N += dt
        t[i] = N; lw[i] = w
    return t, lw
for c in sys.argv[1:] or ('zeta1.0', 'fpt1.0'):
    m = M(c); q = m.q; o = m.o; i = np.searchsorted(o[:, 0], q[0] + 5*q[1]); p0, v0 = o[i, 0], o[i, 1]
    pe = q[4] + 2e-3; sig = m.sig[i]
    t, w = run(q, sig, p0, v0, pe, 0., .005, 4000, 1); nb = t.mean(); vN = t.var()
    print(f"{c}: mean e-folds after the step {nb:.2f}, variance {vN:.4f}")
    for z in (.3, .6, 1.):
        best = None
        for u in np.linspace(.5, 5, 7):
            t, w = run(q, sig, p0, v0, pe, u, .005, 6000, 2); e = np.where(t > nb + z, np.exp(w), 0); a, er = e.mean(), e.std()/len(e)**.5
            if a > 0 and (best is None or er/a < best[1]/best[0]): best = (a, er, u)
        print(f"   P(dN > {z}) = {best[0]:.2e} +- {best[1]:.1e};  Gaussian with the same variance {.5*erfc(z/np.sqrt(2*vN)):.2e}", flush=True)
