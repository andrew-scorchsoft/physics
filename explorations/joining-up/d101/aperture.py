"""Aperture kill test. Radiative current differences for axes inside/outside two caps."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import entr

def distances(t, order):
    # cos(cap half-angle)=0.6. For the pole use the full difference minus
    # the smooth unobserved belt. For equatorial axes integrate on the caps.
    s,c=np.sin(t),np.cos(t)
    z,w=leggauss(order)
    phi=2*np.pi*np.arange(2*order)/(2*order)
    out=[]
    for lo,hi,pole in [(0,.6,True),(.6,1.,False)]:
        Z=(lo+(1+z)*(hi-lo)/2)[:,None]
        X=np.sqrt(1-Z*Z)*np.cos(phi)
        Y=np.sqrt(1-Z*Z)*np.sin(phi)
        if pole:
            diff=2*(s*Y)**2/((1-Z*Z)*(1-(s*X+c*Z)**2))
        else:
            diff=2*(s*Z)**2/((1-X*X)*(1-(c*X+s*Y)**2))
        out.append((hi-lo)*w@diff.mean(axis=1)/2)
    v=np.sin(t/2)**2
    return np.array([2*(entr(v)-(1-v)*np.log1p(-v))-out[0],out[1]])/t**2

if __name__=='__main__':
    for t in [.1,.01,1e-4,1e-8,1e-12]:
        a=distances(t,48)
        np.testing.assert_allclose(a,distances(t,100),rtol=1e-10)
        print(t,*a)
