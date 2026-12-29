"""Zero-noise limit of signed medians. python limit.py CACHE"""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.special import roots_legendre
from analyse import ranges, beta, emit
from simulate import height
from reduce import windows
from radial import spectral, propagate


def median(field,wt):
    order = np.argsort(field.ravel())
    cdf = np.cumsum(wt.ravel()[order])
    return field.ravel()[order[np.searchsorted(cdf,cdf[-1]/2)]]


def control(n,nk,m):
    T = height(nk)
    edges,mid,start = windows(nk)
    x,w = roots_legendre(2*n)
    med = np.zeros((len(mid),2))
    for i,t0 in enumerate(mid):
        if t0<start.min() or t0>=start[-1]+1.25:
            continue
        t = t0+.1*x[:,None]
        radius = np.minimum(.3+.4*np.minimum(t,T-t),T-t)
        r = radius*(1+x)/2
        wt = w[:,None]*w*radius*r**2
        field = map_coordinates(m,[(t-r)*n,(t+r)*n],order=1)/r
        med[i] = median(field,wt),median(abs(field),wt)
    z = np.array([np.sqrt(np.mean(med[(mid>=a)&(mid<a+1.25)]**2,axis=0)) for a in start])
    return start+.625,z


if __name__=='__main__':
    s,res=spectral(Path(sys.argv[1]))
    values,slopes=[],[]
    for n in [20,40,60]:
        for k in range(2):
            m=next(propagate(s,res,k,n,0.,6000,mean_only=True))
            for nk in (500,1000,1500,3000,4200,6000):
                t,y=control(n,nk,m)
                for i,x in enumerate(t):
                    values.append([n,6+2*k,nk,i+1,x,*y[i]])
                for i,j in ranges(len(y)):
                    slopes.append([n,6+2*k,nk,i,j,*beta(t[i-1:j],y[i-1:j])])
    emit('limit',['grid','layers','nk','window','centre','K','A'],values)
    emit('limit_slopes',['grid','layers','nk','first','last','K','A'],slopes)
