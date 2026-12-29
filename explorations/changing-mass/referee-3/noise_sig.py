from modes import *
from functools import lru_cache
@lru_cache(None)
def sig(ts, T, h=.05):
    """blurred true-wave amplitude, sqrt2 rms over one period centred on T"""
    m = 2**.5; nq = max(160, int(5*T)); x, wq = np.polynomial.legendre.leggauss(nq); q = (x+1)/2*7; wq = wq/2*7; w1 = np.sqrt(q*q+1); w2 = np.sqrt(q*q+2)
    # source at t0 in the blob (before the switch): field at switch sin(w1(ts-t0))/w1, then free with w2; blur in time both ends = cosine transform
    tt = np.linspace(-1, 1, 2001); f = lambda w: (wt(tt)[None]*np.cos(w[:, None]*tt[None])).sum(1)*(tt[1]-tt[0])
    F = f(w1)*f(w2)*blobs()(q)**2*wq*q*q/(2*np.pi**2); n = int(round(np.pi/m/h)); t = T+np.arange(-n, n+1)*h
    a = np.sin(w1*ts)/w1; b = np.cos(w1*ts); g = (F[None]*(a*np.cos(w2*(t[:, None]-ts))+b*np.sin(w2*(t[:, None]-ts))/w2)).sum(1)
    return np.sqrt(2*np.mean(g**2))
if __name__ == '__main__': print(sig(6, 12), sig(4, 8), sig(10., 20))
