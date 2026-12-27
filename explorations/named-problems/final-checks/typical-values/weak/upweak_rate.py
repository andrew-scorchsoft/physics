"""Independent spectral quadrature for c*. Run with Python 3, NumPy and mpmath.
This is a numerical check. The integrator and cut truncation are not certified.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import upweak as exact
from mpmath import mp
import numpy as np
from numpy.polynomial import legendre as leg


def midpoint(x):
    return mp.mpf(x.l+x.h)/(2*exact.D)


def density(label):
    b,k = exact.coeffs(label)
    A,B,_ = exact.series(b,k)
    A,B = [[midpoint(x) for x in p[::-1]] for p in (A,B)]
    def w(u):
        u = mp.mpf(float(u))
        y = u/exact.R
        a = mp.polyval(A, y)
        d = mp.polyval(B, y)+a*mp.log(u)
        return float(a/(d*d+(mp.pi*a)**2))
    return w,1/float(midpoint(k))

def quadrature(w,c,Q,cutoff):
    # Interpolate w on each panel in a Legendre basis; integrate the interpolant
    # exactly on that panel, then quadrature of the cumulative square.
    nodes,weights = leg.leggauss(Q)
    V = leg.legvander(nodes,Q-1)
    to_leg = (np.arange(Q)+.5)[:,None]*V.T*weights[None,:]
    primitive = leg.legvander(nodes,Q)@leg.legint(to_leg,lbnd=-1,axis=0)
    edges = [0.]+[2.**j for j in range(-20,4)] + list(range(10,40,2)) + [40,44,48,54,60,70,80,95,110,130,160,200,256,320,400,500,625]
    total = 0.
    for l,h in zip(edges,edges[1:]):
        width = (h-l)/2
        values = width*np.array([w(x) for x in l+width*(nodes+1)])
        local = c+primitive@values
        total += width*np.dot(weights,local**2)
        c += np.dot(weights,values)
        if h>=cutoff:
            break
    return (total/(32*np.pi))**.5, c


if __name__=='__main__':
    mp.dps = 95
    for label in exact.RULES:
        w,c = density(label)
        for q,limit in ((24,500),(48,625)):
            value,tail = quadrature(w,c,q,limit)
            print("degree",q-1,"cutoff",limit,"coefficient %.12f"%value,
                  "sum rule residual %.3g"%tail,flush=True)
