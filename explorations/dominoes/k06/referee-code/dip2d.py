"""Referee: rate with momentum for the authors' ripple (a real minimum and maximum in the floor), by a deterministic grid method.
Units sigma = 1. One step dt: exact kick-free transport (x, v) -> then Gaussian blur in x. Power iteration on the survival operator.
s(x) = max-floor form: floor a, ramp exp((x-x0)*sig/w2) as in the tuned model, minus a Gaussian dip of depth 11.6."""
import numpy as np
from scipy.ndimage import map_coordinates, gaussian_filter1d
from rebuild import M, sds
m = M('zeta1.0'); q = m.q; ph = np.linspace(.86, q[4], 400001); s0 = np.array([sds(p, q)[0] for p in ph]); j = s0.argmin()
sig = m.sig[np.argmin(abs(m.o[:, 0] - ph[j]))]
def rate2d(w, fr=3., X=(-6, 6), nx=601, nv=241, dt=.004, T=3.):
    x = np.linspace(*X, nx); dx = x[1] - x[0]; v = np.linspace(-5, 13, nv); dv = v[1] - v[0]
    f = lambda y: np.array([sds(ph[j] + sig*z, q)[0] for z in y.ravel()]).reshape(y.shape)/sig - 11.6*np.exp(-y**2/2/w/w)
    XX, VV = np.meshgrid(x, v, indexing='ij'); S = f(x)[:, None]
    # backward (survival) operator g(x,v) <- E g(x + v dt + noise, v - 3(v-s)dt), absorbing outside X
    v1 = S + (VV - S)*np.exp(-fr*dt); x1 = XX + S*dt + (VV - S)*(1 - np.exp(-fr*dt))/fr
    g = np.ones_like(XX); hist = []
    for i in range(int(T/dt)):
        g = gaussian_filter1d(g, dt**.5/dx, axis=0, mode='constant', truncate=6)
        g = map_coordinates(g, [(x1 - x[0])/dx, (v1 - v[0])/dv], order=3, mode='constant'); mx = g.max(); lam = -np.log(mx)/dt; g /= mx; hist.append(lam)
    n = len(hist); return np.mean(hist[n//2:3*n//4]), np.mean(hist[3*n//4:])
if __name__ == '__main__':
    import sys
    w, nx, nv, dt, T, fr = [float(a) for a in sys.argv[1:7]]
    print(w, int(nx), int(nv), dt, 'friction', fr, 'rate (third and last quarter of run): %.2f %.2f' % rate2d(w, fr=fr, X=(-5, 4), nx=int(nx), nv=int(nv), dt=dt, T=T), flush=True)
