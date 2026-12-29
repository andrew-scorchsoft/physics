"""Finite-time smooth volume theory, no fit. OPENBLAS_NUM_THREADS=1 python radial.py CACHE"""
from pathlib import Path
import sys
import math
import numpy as np
from scipy.special import j1,y1,roots_legendre
from scipy.integrate import cumulative_trapezoid
from scipy.fft import rfft2,irfft2,next_fast_len
from simulate import A,F,height

c = np.pi/24


def spectral(dir):
    # G13 cut transform. Compute on both rules from the printed coefficients.
    # The small-mass subtraction removes the zero-moment term.
    root = dir/'cut.npy'
    s = np.arange(0,16.001,.002)
    if root.exists():
        return s,np.load(root)
    k = np.arange(8)
    coeff = A/(F*np.array([math.factorial(i) for i in k])[:,None])
    p,w = roots_legendre(256)
    x = (p+1)*2.8
    mean = np.exp(-c*x**4)[:,None]*np.polynomial.polynomial.polyval(c*x**4,coeff).T
    mass = np.arange(1,32001)*.001
    z = mass[:,None]*x
    weight = (w*2.8*x*x)[:,None]*mean
    D = 1 - (2*np.pi**2/mass[:,None])*(
        (y1(z)+2/(np.pi*z))@weight + 1j*j1(z)@weight)
    # Imaginary cut of 1/D. Truncating the spectral variable at 16
    # was too short in a pilot so use 32 here.
    density = -(mass[:,None]**2)*D.imag/(2*np.pi**2*abs(D)**2)
    r = np.empty((len(s),2))
    r[0] = 1/F
    for i in range(1,len(s),64):
        t = s[i:i+64,None]
        r[i:i+64] = .001*(j1(mass*t)@density)/t
    print('check c',np.sqrt(np.pi*np.trapezoid(s[:,None]*r*r,s,axis=0)))
    print('origin',r[1],1/F)
    assert np.allclose(r[1],1/F,atol=3e-5)
    np.save(root,r)
    return s,r


def propagate(s,res,k,n,eps,nk,mean_only=False):
    # Coordinates u=t-r and v=t+r. Extend r times every radial field oddly.
    ngrid = 16*n+1
    x = np.arange(ngrid)/n
    rad = (x[None,:]-x[:,None])/2
    lag2 = np.outer(x,x)
    lt = np.add.outer(np.arange(ngrid),np.arange(ngrid))
    start = (lt<=2*n)
    wt = np.ones(ngrid)
    wt[0] = .5
    quad = np.outer(wt,wt)
    cap = start.astype(float)
    cap[lt==2*n] = .5
    above = 1-cap
    shape = (next_fast_len(2*ngrid),)*2

    def conv(vals):
        primitive = cumulative_trapezoid(2*s*vals,s,initial=0)
        kern = np.interp(lag2,s*s,primitive)
        freq = rfft2(kern,s=shape)*np.pi/(2*n*n)
        def apply(a):
            val = irfft2(freq*rfft2(quad*a,s=shape),s=shape)[:ngrid,:ngrid]
            return (val-val.T)/2
        return apply

    v = c*s**4
    f = np.exp(-v)*sum(ak*v**j/math.factorial(j) for j,ak in enumerate(A[:,k]))/F[k]
    j = (rad-conv(f)(cap*rad))*cap
    m = conv(res[:,k])(j)
    if mean_only:
        yield m
        return
    # Only values at and above the right limit t=1 are needed.
    m2 = m*m/np.where(rad==0,1,rad)
    K = conv(eps*res[:,k]**2)
    term = m2+K(rad*cap)
    total = term.copy()
    for it in range(64):
        term = K(term*above)
        total += term
        if abs(term).max()<1e-11:
            break
    else:
        raise RuntimeError('series did not converge')
    # Integrate r^2 E phi^2 in each tube with Gaussian quadrature.
    from scipy.ndimage import map_coordinates
    nodes,w = roots_legendre(64)
    T=height(nk)
    for a in np.arange(2.5,T-1.7,1.25):
        accum = np.zeros(3)
        breaks = sorted(set([a,a+1.25,max(a,min(a+1.25,T/2))]))
        for l,h in zip(breaks,breaks[1:]):
            t = (l+h)/2+(h-l)/2*nodes[:,None]
            radius = np.minimum(.4*np.minimum(t,T-t)+.3,T-t)
            y = radius*(nodes+1)/2
            pts = [(t-y)*n,(t+y)*n]
            weights = w[:,None]*w[None,:]*radius*(h-l)/4*y
            accum += np.array([np.sum(weights*map_coordinates(u,pts,order=1))
                               for u in (rad,m2,total)])
        yield a+.625,*np.sqrt(accum[1:]/accum[0])


if __name__=='__main__':
    cache=Path(sys.argv[1])
    s,res=spectral(cache)
    with open('theory.csv','w') as out:
        print('grid,layers,eps,nk,centre,mean_field_rms,approx_element_rms',file=out)
        for n in [20,40,60]:
            for k in [0,1]:
                for eps,nk in [(.03,4200),(.05,6000)]:
                    rows=np.array(list(propagate(s,res,k,n,eps,nk)))
                    for t,m,r in rows:
                        print(n,6+2*k,eps,nk,t,f'{m:.9g}',f'{r:.9g}',sep=',',file=out)
                    print(n,k,eps,rows[:,2],flush=True)
