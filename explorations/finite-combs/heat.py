"""Independent P78 calculation. Integrate the heat kernel on free space.

Each entry uses 1/k² = integral exp(-t k²) dt. With r=2 sqrt(t), a
one-dimensional overlap is a double integral of exp(-(x/r)²)/(r sqrt(pi)).
The multiplier k_i² replaces that overlap by the endpoint sum of the
Gaussian. Group boxes by tooth or rail, summing y overlaps in one go.
"""
from math import exp, pi, sqrt, acos, degrees
import numpy as np
from scipy.special import erfc
from scipy.integrate import quad_vec

def pieces(sign):
    # Use integer hundredths so shared endpoints are really identical.
    return [([-200,200], np.arange(64)[:,None]*100 + [9,41] + sign*50,
             [-50,8000] if not sign else [0,8050]),
            ([-200,200], [0,6400], [-82,-50] if not sign else [8050,8082])]

def endpoints(a, b):
    a, b = (np.array(x).reshape(-1,2).ravel() for x in (a,b))
    d = np.abs(a[:,None] - b)
    signs = (-1)**(np.arange(len(a))[:,None] + np.arange(len(b)))
    weights = np.bincount(d.ravel(), weights=signs.ravel())
    used = np.flatnonzero(weights)
    return used/100, weights[used], -np.dot(used/200, weights[used])

def overlap(args, r):
    d, w, length = args
    g = np.exp(-(d/r)**2)/sqrt(pi)
    return length - 0.5*w@(r*g - d*erfc(d/r)), (w@g)/r

def integrate(side, bound):
    blocks = [[endpoints(a,b) for a,b in zip(A,B)]
              for A in pieces(0) for B in pieces(side)]
    def integrand(logr):
        r = exp(logr)
        total = np.zeros(3)
        for block in blocks:
            (x,dx),(y,dy),(z,dz) = (overlap(pair,r) for pair in block)
            total += [dx*y*z,x*dy*z,x*y*dz]
        return total * (r*r/2)/(4*(64*.32*80.5+64*.32))
    result, _ = quad_vec(integrand, -bound, bound, epsabs=1e-11, epsrel=1e-11)
    return result

def run():
    for side, trace in [(0,1), (1,0)]:
        a, b = (integrate(side, cutoff) for cutoff in (24,31))
        print('self' if side==0 else 'cross', b, 'cutoff delta', max(abs(a-b)))
        assert max(abs(a-b)) < 1e-8 and abs(sum(b)-trace) < 1e-8
        if side == 0:
            u = b
    weight = (-b[0]-b[1])/(b[0]-b[1])
    angle = degrees(acos(sqrt(weight)))
    margins = sqrt(2)*b[0]-np.array([u[0],weight*u[0]+(1-weight)*u[1]])
    print('angle', angle, 'margins', margins)
    assert .20 < b[0] < .32 and b[1] < -b[0] and 65 < angle < 90
    assert margins[0] > .03 and margins[1] < -.10

if __name__ == '__main__':
    np.set_printoptions(precision=12)
    run()
