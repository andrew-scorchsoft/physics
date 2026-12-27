"""Filters g(w,k) of frequency AND wavelength.  PROOF.md section 5, Proposition 4.  Unrefereed.

On the timelike ray k = v w n the filter is a causal function of w, so with |g| <= 1 there
   T = (2/pi) int (1-Re g) dw/w^2 >= (2/pi) int (1-sqrt(2 f(w,s)))_+ dw/w^2,   s = w^2/gam^2,   for EVERY gam = 1/sqrt(1-v^2).
Least T: average over gam with weights mu >= 0, sum 1, and hold f(w,s) with the sky at each photon energy (weights lam >= 0).
For ANY mu, lam:  T >= (2/pi)[ int c - int phi(c,m) - sum lam - tail ],  phi = max over f of c sqrt(2f) - m f  (f <= 1/2).
tail = (M-1) int mu/(kap gam): what is lost if |g| may reach M once the pair mass passes kap.
"""
import numpy as np
from scipy.optimize import minimize
import glow_limit as gl
hb = 6.582119569e-16; TP = 1e-28
z, wz = np.polynomial.legendre.leggauss(12); z = (z+1)/2; wz = wz/2
def setup(kap, W, y, E0, gmin, gbin):
    """W: frequency edges, y = ln(s/smax) edges below 0 with smax = min(kap^2, w^2/gmin^2)"""
    w = np.sqrt(W[1:]*W[:-1]); dw = np.diff(W); ym = (y[1:]+y[:-1])/2; dy = np.diff(y)
    s = np.minimum(kap**2, (w/gmin)**2)[:, None]*np.exp(ym); ds = s*dy
    base = gl.G/(4*np.pi**3)*s*ds*dw[:, None]*gl.c/(4*np.pi)/(gl.hbc*100)**3
    A = np.zeros((len(E0),)+s.shape)
    for i, e in enumerate(E0):
        for x, q in zip(z, wz):
            E = e*(1+x); A[i] += q*(1+x)**-3/gl.Hz(x)*(s < 4*E*(w-E)[:, None])*base/gl.budget(e)
    lg = np.log(w[:, None]/np.sqrt(s)); j = np.clip(np.searchsorted(gbin, lg)-1, 0, len(gbin)-2); inside = (lg >= gbin[0]) & (lg < gbin[-1])
    # mu piecewise constant in ln gam: mu_j/(bin width) dln(gam), dln(gam) = dy/2 at fixed w
    C = np.where(inside, (1/W[:-1]-1/W[1:])[:, None]*dy/2/np.diff(gbin)[j], 0)
    return A.reshape(len(E0), -1), C.ravel(), j.ravel()
def value(x, A, C, j, nE, tail):
    """concave; returns -D and -grad, D in 1/eV before (2/pi)"""
    lam = np.exp(x[:nE]); q = np.exp(x[nE:]-x[nE:].max()); mu = q/q.sum()
    c = C*mu[j]; m = np.maximum(lam@A, 1e-300); inn = c < m                                  # f = (c/m)^2/2 <= 1/2
    mm = np.where(m > 1e-200, m, 1.); phi = np.where(inn, c*c/(2*mm), c-m/2); D = (c-phi).sum()-lam.sum()-(tail*mu).sum()
    dc = np.where(inn, 1-c/mm, 0); dm = np.where(inn, (c/mm)**2/2, .5)
    gl_ = lam*(A@dm-1); gm = np.bincount(j, C*dc, len(mu))-tail; gm = mu*(gm-(mu*gm).sum())
    return D, np.concatenate([gl_, gm])
def least(L, K, M=1., allmass=False, fine=2):
    kap = gl.hbc/L if not allmass else 1e30; gmin = 1.
    E0 = np.geomspace(K*3e-3, K*30, 34)
    gb = np.linspace(0, 6, 25) if allmass else np.log(K/kap)+np.linspace(-3, 9, 41)
    gb = gb[gb >= 0] if not allmass else gb
    G = lambda nw, ny: (np.geomspace(K*1e-2, K*3e3, nw+1), np.linspace(-26, 0, ny+1))
    tail = (M-1)/kap*np.array([(np.exp(-a)-np.exp(-b))/(b-a) for a, b in zip(gb[:-1], gb[1:])])
    a = setup(kap, *G(220, 130), E0, gmin, gb); sc = K; best = None
    for l0 in (0, -4):
        f = lambda x: tuple(-sc*v for v in value(x, *a, len(E0), tail))
        r = minimize(f, np.concatenate([np.full(len(E0), np.log(1/K/len(E0))+l0), np.zeros(len(gb)-1)]), jac=True, method="L-BFGS-B", bounds=[(-120, 50)]*len(E0)+[(-60, 60)]*(len(gb)-1), options=dict(maxiter=6000, maxfun=12000, ftol=1e-13, gtol=1e-10))
        if best is None or r.fun < best.fun: best = r
    out = [-best.fun/sc]                                                                     # same weights, finer grid: a true bound up to quadrature
    for n in (1.7, 3.1): out.append(value(best.x, *setup(kap, *G(int(220*n), int(130*n)), E0, gmin, gb), len(E0), tail)[0])
    q = np.exp(best.x[len(E0):]-best.x[len(E0):].max()); q /= q.sum(); mid = (gb[1:]+gb[:-1])/2
    return [2/np.pi*o*hb for o in out], np.exp((q*mid).sum())
if __name__ == "__main__":
    print("LEAST T, |g(w,k)| <= 1 at timelike momenta, |g| <= M once the pair mass passes hbar c/L.  Three grids, same weights.")
    for L, K in ((40e-6, 6e5), (10e-6, 1.3e5), (1., 9.5e10)):
        for M in (1., 3., 10.):
            t, gm = least(L, K, M); print(f"   L = {L:.0e} m, M = {M:4.0f}: T >= "+", ".join(f"{x:.3e}" for x in t)+f" s   over 1e-28 s: {t[-1]/TP:.1e}   typical gamma {gm:.1e}", flush=True)
    for K in (2., 6.):
        t, gm = least(1, K, allmass=True); print(f"   |g| <= 1 at every timelike momentum, no length assumed (grid centred on {K} eV): T >= "+", ".join(f"{x:.2e}" for x in t)+f" s, over 1e-28 s: {t[-1]/TP:.0e}", flush=True)
