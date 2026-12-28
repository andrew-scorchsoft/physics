"""Fourier decay of the near-cone measure nu_R: is it (1+|p|)^(-(D-2)/2), uniformly in R?
Prints sup over p0 of |nu_R^(p)| * |p|^((D-2)/2) / nu_R^(0), with P the length of the space part.
H = 1 on (1,2), which is not smooth: the bound doesn't need smoothness in s.
Second table: volume shared by two intervals of length ~R whose directions differ by an angle, times R^2."""
import numpy as np
from scipy.special import jv, gamma
t, wt = np.polynomial.legendre.leggauss(6000); t = 1.5 + t/2; wt = wt/2
u = 2*(t-1.5); chi = np.exp(-1/np.clip(1-u*u, 1e-12, None))
s, ws = np.polynomial.legendre.leggauss(12); s = 1.5 + s/2; ws = ws/2
def nu(D, R, P, p0s):
    n = D-1; out = np.zeros(len(p0s)); c = np.cos(np.outer(p0s, t))
    for si, wi in zip(s, ws):
        r = np.sqrt(t*t - si/R**2); x = P*r
        sig = (2*np.pi)**(n/2)*x**(1-n/2)*jv(n/2-1, x) if P > 0 else np.full_like(r, 2*np.pi**(n/2)/gamma(n/2))
        out += wi*(c @ (wt*chi*r**(D-3)*sig))
    return out
for D in (3, 4, 5, 7, 8, 10):
    for R in (3, 30, 3000):
        z = nu(D, R, 0, np.array([0.]))[0]
        row = [np.abs(nu(D, R, P, np.linspace(.6*P, 1.4*P, 1200))).max()*P**((D-2)/2)/z for P in (10, 30, 100, 300, 1000)]
        print(f"D={D:2d} R={R:5d}  P=10,30,100,300,1000:", " ".join(f"{v:9.3f}" for v in row))
print()
rng = np.random.default_rng(1)
def inside(z, w):   # z in the interval from 0 to w
    a = z[:, 0]**2 - (z[:, 1:]**2).sum(1); d = w - z; b = d[:, 0]**2 - (d[:, 1:]**2).sum(1)
    return (a > 0) & (b > 0) & (z[:, 0] > 0) & (d[:, 0] > 0)
for D in (3, 4):
    for ang in (1.0, .3, .1):
        res = []
        for R in (10, 40, 160):
            n = np.eye(D-1)[0]; m = np.zeros(D-1); m[0], m[1] = np.cos(ang), np.sin(ang)
            w1 = np.r_[R, np.sqrt(R*R-1)*n]; w2 = np.r_[R, np.sqrt(R*R-1)*m]   # both start at 0, s=1
            g = R; N = 4_000_000                                     # sample interval 1 in its rest frame
            y = rng.uniform(-.5, .5, (N, D)); y[:, 0] += .5
            be = np.sqrt(1-1/g**2); z = y.copy()
            z[:, 0] = g*(y[:, 0]+be*y[:, 1]); z[:, 1] = g*(y[:, 1]+be*y[:, 0])
            res.append((inside(z, w1) & inside(z, w2)).mean()*R*R)
        print(f"D={D} angle {ang}: overlap x R^2 at R=10,40,160:", " ".join(f"{v:.3f}" for v in res))
