"""Average the leak over frames spread evenly through a rapidity ball of radius R.
Case 1: the whole loop sees one frame u (classical regions, or a global
        superposition).  Split = b (1 + 4/3 <sinh^2>), exact.
Case 2: each internal leg is averaged separately, F(k) = <f_u(k)>.
All numbers in units of g^2/(6 pi^2); Gaussian cutoff."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline
from frames import *

def ball_factor(R):
    V = (np.sinh(2*R)-2*R)/4
    return 1+4/3*(np.sinh(4*R)/32-np.sinh(2*R)/4+3*R/8)/V
def table():
    """P, N from the exact one-variable form in closed.py (30-digit arithmetic)."""
    import closed, mpmath as mp
    r = np.concatenate([np.linspace(.01, 3, 100), np.linspace(3.05, 7.05, 41)])
    v = [(complex(closed.P(mp.cosh(2*q))), complex(closed.N(mp.cosh(2*q)))) for q in r]
    return r, np.array([x[0] for x in v]), np.array([x[1] for x in v])
def indep(R, tab, n=40):
    r, P, N = tab
    # smooth rescalings before interpolation
    c2, s2 = np.cosh(2*r), np.cosh(r)*np.sinh(r)
    fP = CubicSpline(r, P*c2); fN = CubicSpline(r, N*s2)
    g, wg = leggauss(n); e = (g+1)*R/2; we = wg*R/2*np.sinh(e)**2; we /= we.sum()
    gr, wr = leggauss(60); out = 0
    for i, a in enumerate(e):
        for j, b in enumerate(e):
            lo, hi = max(abs(a-b)/2, 1e-9), (a+b)/2
            q = (gr+1)/2*(hi-lo)+lo
            dc = wr*(hi-lo)/2*2*np.sinh(2*q)/(np.sinh(a)*np.sinh(b))/2   # dc/2
            p, m = fP(q)/np.cosh(2*q), fN(q)/(np.cosh(q)*np.sinh(q))
            C, D = np.cosh(a), np.cosh(b)
            x = 4/3*(p/2*(C+D)**2+m/2*(C-D)**2)-(p/2*(1+np.cosh(2*q))*2+m/2*2*(1-np.cosh(2*q)))/3
            out += we[i]*we[j]*(dc*x).sum()
    return out
def mc(R, n=6000, seed=1):
    rng = np.random.default_rng(seed); xs = []
    grid = np.linspace(0, R, 4000); cdf = np.sinh(2*grid)-2*grid; cdf /= cdf[-1]
    def fr():
        e = np.interp(rng.random(), cdf, grid); d = rng.normal(size=3); d /= np.linalg.norm(d)
        return np.concatenate([[np.cosh(e)], np.sinh(e)*d])
    for _ in range(n): xs.append(split(T_schwinger(fr(), fr(), m=12, phi=.3)))
    xs = np.array(xs); return xs.mean(), xs.real.std()/np.sqrt(n), xs.imag.std()/np.sqrt(n)
if __name__ == '__main__':
    tab = table(); r, P, N = tab
    print(' R   one frame per loop   average each leg separately')
    for R in (.01, .25, .5, 1, 1.5, 2, 3, 4, 5, 6, 7):
        print(f'{R:5.2f} {2*ball_factor(R):12.4g}   ', np.round(indep(R, tab), 5))
    print('Monte Carlo over random pairs, R=1:', mc(1.))
