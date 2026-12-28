"""D152. Numerical stress tests for G35 shell recovery. Run with python attack.py."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
from scipy.special import spherical_jn, roots_legendre
from scipy.linalg import qr, solve_triangular, svdvals
from scipy.stats import qmc
from scipy.interpolate import CubicSpline

def gauss(n, lo, hi):
    x, w = roots_legendre(n)
    return lo+(hi-lo)*(1+x)/2, (hi-lo)*w/2

# Radial Fourier transform of the normalised smooth unit bump, tabulated once.
def bump_table():
    x, w = gauss(144, 0, 1)
    a = w*x**2*np.exp(-1/(1-x*x))
    q = np.linspace(0, 80, 16001)
    return CubicSpline(q, np.sinc(np.outer(q/np.pi, x)) @ (a/a.sum()))

bump = bump_table()
FREQ = 24.

def base(q, alt):
    assert np.max(q) <= 80
    z = 2*q
    if alt:
        # independent expression and quadrature for the profile
        p, wp = gauss(100, 0, 1)
        a = wp*p*p*np.exp(-1/(1-p*p))
        b = sum(c*np.sinc(q*(x/np.pi)) for c,x in zip(a/a.sum(),p))
        f = (3*(np.sin(z)-z*np.cos(z))/np.maximum(z,1e-5)**3)
        f = np.where(z < 1.e-2, 1-z*z/10+z**4/280, f)
    else:
        b = bump(q)
        f = np.where(z == 0, 1, 3*spherical_jn(1,z)/np.maximum(z,1e-20))
    return b*f**3

def profile(perp,z,kind,alt=False):
    q = np.hypot(perp,z)
    if kind=='gauss':
        return np.exp(-q*q/2)
    if kind=='zero':
        # Argument reduction matters close to a zero at high cutoff.
        half_periods = np.rint((z-2)/4)
        return (-1.)**(half_periods+1)*np.sin(np.pi*(z-(2+4*half_periods))/4)*base(q,alt)
    if kind in ('grating','narrow'):
        power = 1024 if kind=='narrow' else 1
        side = sum(base(np.hypot(perp,z+d),alt)**power for d in [-FREQ,FREQ])
        return (base(q,alt)**power + .5*side)/(1+base(FREQ,alt)**power)
    raise ValueError(kind)

def points(region,s,r,b,n,alt):
    lo,hi = (0,b) if region=='low' else (s/8,s)
    if alt and region=='both':
        # Independent two-distance chart, splitting at the triangle constraint.
        blocks = []
        for start, stop in [(lo,r-lo),(r-lo,hi)]:
            d, wd = gauss(n,start,stop)
            l, wl = gauss(n,np.maximum(lo,r-d)[:,None],hi)
            z = (d[:,None]**2-l*l+r*r)/(2*r)
            h = np.sqrt(d[:,None]**2-z*z)
            weight = (d*wd)[:,None]*l*wl/r*(2*np.pi/5)
            for phi in np.arange(5)*2*np.pi/5:
                blocks.append([h*np.cos(phi),h*np.sin(phi),z,np.sqrt(weight)])
        return tuple(np.array(col).ravel() for col in zip(*blocks))
    if alt:
        # sample radii uniformly to resolve the lower end
        u, t, az = qmc.Sobol(3,seed=382).random_base2(n).T
        d = lo+(hi-lo)*u
        mu = 2*t-1
        wgt = 4*np.pi*d*d*(hi-lo)/len(d)
        phi = az*(2*np.pi)
    else:
        # integrate radial and polar variables over the exact intersection
        if region=='both':
            d,wd = map(np.concatenate,zip(gauss(n,lo,r-lo),gauss(n//2,r-lo,hi)))
        else:
            d, wd = gauss(n,lo,hi)
        a, c = -np.ones_like(d), np.ones_like(d)
        if region=='both':
            a = np.maximum(a,(d*d+r*r-hi*hi)/(2*d*r))
            c = np.minimum(c,(d*d+r*r-lo*lo)/(2*d*r))
        mu, wm = gauss(n,a[:,None],c[:,None])
        wgt = (2*np.pi*wd*d*d)[:,None]*wm
        d = np.broadcast_to(d[:,None],mu.shape)
        phi = 0.
    z = (d*mu).ravel()
    h = (d*np.sqrt(1-mu*mu)).ravel()
    return h*np.cos(phi),h*np.sin(phi),z,np.sqrt(wgt.ravel())

def matrices(region,s,r,L,b,kind,n,alt):
    x,y,z,wgt = points(region,s,r,b,n,alt)
    h = np.hypot(x,y)
    w = np.sqrt(1+h*h+z*z)
    v = np.sqrt(4+h*h+(z-r)**2)
    f = wgt*profile(h/L,z/L,kind,alt)*profile(h/L,(z-r)/L,kind,alt)/np.sqrt(w*v)
    low = region=='low'
    if not low:
        f /= np.sqrt(w+v)
    one = np.ones_like(x)
    X,Y,Z = x/s,y/s,z/s
    # Angular harmonics decouple for an axial transfer. The second method
    # samples all azimuths and uses the original Cartesian monomials instead.
    if alt:
        groups = [([one,X,Y,Z],[one,X,Y,Z,X*X,Y*Y,Z*Z,X*Y,X*Z,Y*Z],True)]
    else:
        groups = [([one,Z],[one,Z,Z*Z,X*X],True),([X],[X,X*Z],False),([],[X*X],False)]
    out=[]
    for lin,quadric,scalar in groups:
        def pair(left,right):
            a,bz = np.array(left).T*f[:,None], np.array(right).T*f[:,None]
            if low:
                return np.block([[a,0*bz],[0*a,bz]])
            return np.column_stack([a,bz])
        if lin:
            out.append(pair([w/s*g for g in lin],[v/r*g for g in lin]))
        if scalar:
            out.append(pair([w*v/(s*r)],quadric))
        else:
            out.append(np.array(quadric).T*f[:,None])
    return out

def attack(kind,t,region,L=2.**16,n=80,alt=False):
    b = np.sqrt(np.log(L))
    r = t*L
    s = r if region=='both' else L**.875
    assert r >= 2*s or region=='both'
    high = matrices(region,s,r,L,b,kind,96 if alt and region=='both' else n,alt)
    low = matrices('low',s,r,L,b,kind,n if alt else 20,alt)
    gain = []
    for H,M in zip(high,low):
        R = qr(H,mode='r',check_finite=False)[0][:H.shape[1]]
        # Maximise the ratio for arbitrary polynomial coefficients.
        A = solve_triangular(R.T,M.T,lower=True,check_finite=False).T
        gain.append(svdvals(A)[0]*s/(np.sqrt(r)*b))
    return max(gain)

if __name__=='__main__':
    print('kind, r/L, scaled gains (both, near), cross-checks (both, near)')
    for kind,t in [('gauss',1),('gauss',4),('gauss',12),('gauss',24),
                   ('zero',2),('zero',6),('grating',24)]:
        gains = [attack(kind,t,reg,n=order,alt=alt) for alt,order in
                 [(False,180),(True,15)] for reg in ['both','near']]
        print(kind,t,*(f'{g:.6g}' for g in gains),flush=True)
        np.testing.assert_allclose(gains[:2],gains[2:],rtol=.002,atol=0)
    print('near-side scaled gains at fixed r/L with larger L')
    for k,t in [('gauss',24),('zero',2),('grating',24),('narrow',24)]:
        print(k,t,*(f'{attack(k,t,"near",L=2.**j):.6g}' for j in [16,24,32,40,48]))
    np.testing.assert_allclose(attack('narrow',24,'near'),
                               attack('narrow',24,'near',n=15,alt=True),rtol=.002)
