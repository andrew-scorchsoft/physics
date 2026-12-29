"""Check the first 256 events of every P52 realisation by matrix products.
Use OPENBLAS_NUM_THREADS=1 python -I prefix.py /path/to/hold .
"""
from fractions import Fraction
from math import comb, factorial, pi
from pathlib import Path
import sys
import numpy as np

LISTS = ["1 -11.162625 34.121125 -54.2645 47.01 -16.704",
         "1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331"]
EPS = .03


def points(seed):
    rng = np.random.Generator(np.random.PCG64(seed))
    n = rng.poisson(140000)
    U = rng.random(n)
    R = rng.random(n)
    Z = rng.uniform(-1,1,n)
    theta = rng.uniform(0,2*pi,n)
    T = (4200 * 24 / pi)**.25
    back = U >= .5
    s = T * .5 * (2 * np.where(back, 1-U, U))**.25
    r = s * np.cbrt(R)
    t = np.where(back, T-s, s)
    u = np.sqrt(1-Z*Z)
    data = np.column_stack((t,r*u*np.cos(theta),r*u*np.sin(theta),r*Z))
    return data[t.argsort()]


def recheck(X):
    p = np.vstack([np.zeros(4),X])
    dt = p[:,None,0]-p[None,:,0]
    sq = dt**2 - np.sum((p[:,None,1:]-p[None,:,1:])**2,axis=-1)
    link = (dt>0) & (sq>0)
    lag = link.astype(np.int32)
    # Every two-edge walk chooses one open-interval point.
    inside = lag @ lag
    V = sq**2*pi/24
    tab = (np.floor(V*100)+.5)/100
    ans = np.zeros((len(p),3,2,3))
    ans[0,:,:,2] = 1
    for k, raw in enumerate(LISTS):
        a = [Fraction(c) for c in raw.split()]
        F0 = 3*sum(x*sum(Fraction(1,j) for j in range(1,i+1)) for i,x in enumerate(a))
        b = [float(x/F0) for x in a]
        count = np.array([EPS * sum(y*comb(n,j)*EPS**j*(1-EPS)**(n-j)
                                    for j,y in enumerate(b) if n>=j)
                          for n in range(len(p))])
        vol = lambda v: EPS*np.exp(-v)*sum(y*v**j/factorial(j) for j,y in enumerate(b))
        for m,weight in enumerate((count[inside],np.where(V<60,vol(tab),0.),vol(V))):
            W = weight*link
            Q = np.eye(len(p))-W
            for h,threshold in enumerate((1,.7,0.)):
                source = np.zeros(len(p))
                if threshold == 0:
                    source[0] = 1
                else:
                    source[1:][p[1:,0]<threshold] = 1
                rhs = (Q @ source) * (p[:,0] < threshold) if threshold else source
                ans[:,m,k,h] = np.linalg.solve(Q, rhs)
    return ans[1:]


if __name__ == '__main__':
    for seed in range(1329000,1329018):
        path = Path(sys.argv[1]) / f'{seed}.npz'
        if path.exists():
            with np.load(path) as d:
                p = points(seed)
                np.testing.assert_allclose(p[:,0], d['t'], rtol=1e-13,atol=1e-13)
                np.testing.assert_allclose(np.linalg.norm(p[:,1:],axis=1),d['r'], rtol=1e-13,atol=1e-13)
                direct = recheck(p[:256])
                f = d['field'][:256]
                np.testing.assert_allclose(direct, f, rtol=2e-8,atol=2e-8)
                print(seed, len(p), 'prefix_max_abs', np.max(np.abs(direct-f)))
