"""Blurred noise of the frozen rule after one switch, without sprinkling: the 'one inserted point' term of the Mecke expansion,
  (D^2/rho) int_{t<ts} d4z E[phi_a(z)^2] E[chi_b(z)^2],  phi_a = blurred source wave, chi_b = blurred receiver wave,
  E[phi^2] = mean^2 + (1/rho) int w(y)^2 E k(N)^2 dy   (correlations between counts dropped: an approximation, checked against webs).
Everything is spherically symmetric: grids in (t, r)."""
import numpy as np, sys
from modes import *
from mecke import m2
X8, W8 = np.polynomial.legendre.leggauss(16)
def field(mu, rho, Tm, h=.1, dr=.1, nq=300, qmax=6.):
    t = np.arange(round((Tm+1)/h)+1)*h-1; r = (np.arange(round((Tm+3)/dr))+.5)*dr
    x, wq = np.polynomial.legendre.leggauss(max(nq, int(5*Tm))); q = (x+1)/2*qmax; wq = wq/2*qmax
    tau = np.arange(2*(len(t)-1)+1)*h/2; KP, K0 = kprime(tau, mu, rho); lag = t+1
    R = np.sqrt(np.maximum(lag[:, None]**2-tau[None]**2, 0)); ins = (tau[None] <= lag[:, None]+1e-9)*(h/2)*KP[None]; w = wt(t)
    psi = np.empty((len(q), len(t)))
    for i, Q in enumerate(q):
        H = lambda r: 2*(np.sin(Q*r)-Q*r*np.cos(Q*r))/Q**2
        kh = 2*np.pi/Q*(H(lag)*K0+(H(R)*ins).sum(1)); nw = int(round(2/h))+1
        psi[i] = h*np.convolve(kh, w[:nw])[:len(t)]
    phi = (np.sinc(q[None]*r[:, None]/np.pi)*(wq*q*q/(2*np.pi**2)*blobs()(q))[None])@psi    # r x t
    # own noise of the blurred wave: (1/rho) int w^2 M
    sg = np.linspace(0, 1, 6000)**3*(Tm+3)**2; C = np.concatenate([[0], np.cumsum(.5*(m2(sg, mu, rho)[1:]+m2(sg, mu, rho)[:-1])*np.diff(sg))])
    cum = lambda s: np.interp(np.maximum(s, 0), sg, C); norm = 4*np.pi*8*8/105; v = np.zeros((len(r), len(t)))
    for a, wa in zip(X8, W8):
        for b, wb in zip(X8+1, W8):
            d = t[None]-a; d2 = np.where(d > 0, d*d, 0); w2 = (15/16*(1-a*a)**2)**2*((1-b*b/4)**2/norm)**2
            v += wa*wb*w2*2*np.pi*b*b/(2*r[:, None]*b)*(cum(d2-(r[:, None]-b)**2)-cum(d2-(r[:, None]+b)**2))
    return t, r, phi, v/rho
def noise(T, ts, rho, h=.1):
    t, r, pa, va = field(1., rho, ts, h); t2, r2, cb, vb = field(2., rho, T+0., h)
    n = len(t); j = np.round((T-t+1)/h).astype(int); ok = j < len(t2); w = np.ones(n)*h; w[-1] *= .5
    nr = len(r); J = 4*np.pi*r[:, None]**2*.1*w[None]*ok; jj = np.minimum(j, len(t2)-1); A, B = pa, cb[:nr][:, jj]; a, b = va, vb[:nr][:, jj]
    P = lambda x, y: (J*x*y).sum()/rho
    return P(A*A, B*B), P(A*A, b)+P(a, B*B), P(a, b)
def scatter(T, ts, rho):
    '''noise from which source and receiver points happen to be there: 2 (1/rho) int w^2 (mean wave)^2, the wave taken as flat across the blob'''
    t, F, _ = solve(Switch(ts), T, rho, h=.1, raw=True, nq=max(160, int(5*T))); i = np.argmin(abs(t-T)); w = wt(t[i-10:i+11]-T)
    return 2/rho*.0633*(w**2*F[i-10:i+11]**2).sum()*.1
if __name__ == '__main__':
    out = []
    from noise_sig import sig
    for mode in ('T/2', '6'):
        for rho in (1, 4, 16, 256):
            for T in (12, 16, 20, 28, 36, 50, 70, 100):
                ts = T/2 if mode == 'T/2' else 6.
                x = noise(T, ts, rho); s = sig(ts, T); y = scatter(T, ts, rho) if T <= 50 else 0.
                print(f"switch at {mode:4s} rho={rho:4d} T={T:4d} rms={np.sqrt(sum(x)):.3e} parts(smooth,mixed,graininess)={np.sqrt(x[0]):.2e},{np.sqrt(x[1]):.2e},{np.sqrt(x[2]):.2e} signal={s:.3e} insertion ratio={np.sqrt(sum(x))/s:.3f} with source/receiver scatter={np.sqrt(sum(x)+y)/s:.3f}", flush=True)
