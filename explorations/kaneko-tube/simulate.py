"""Generate frozen Poisson runs. python simulate.py /tmp/tube.so /tmp/hold"""
import ctypes as ct
import math
import resource
import sys
import time
from pathlib import Path
import numpy as np

DESIGN = [(.03,4200,1329000,18),(.025,1500,1329100,6),(.04,3000,1329200,6),
          (.05,6000,1329300,6),(.1,3000,1329400,6),(.01,500,1329500,3)]
A = np.array([[1,-11.162625,34.121125,-54.2645,47.01,-16.704,0,0],
              [1,-9.4855703125,23.463140625,-27.0155703125,
               13.553,-7.028,15.844,-10.331]]).T.copy()
F = np.array([79403/80000,2148991/1792000])
def height(nk):
    return (24*nk/np.pi)**.25

def points(nk,eps,seed):
    rng = np.random.default_rng(seed)
    n = rng.poisson(nk/eps)
    u,r,z,ang = rng.random((4,n))
    t = height(nk)/2 * (2*np.minimum(u,1-u))**.25
    r = t*np.cbrt(r)
    t = np.where(u<.5,t,height(nk)-t)
    z = 2*z-1
    a = 2*np.pi*ang
    d = r*np.sqrt(1-z*z)
    p = np.column_stack([t,d*np.cos(a),d*np.sin(a),r*z])
    return p[np.argsort(t)]

def tables(n,eps):
    coef = eps*A/F
    poly = coef/np.array([math.factorial(k) for k in range(8)])[:,None]
    v = (np.arange(6001)+.5)*.01
    grid = np.exp(-v[:,None])*np.polynomial.polynomial.polyval(v,poly).T
    grid[-1] = 0
    count = np.arange(n+1)
    prob = np.exp(np.log1p(-eps)*count)
    cw = np.zeros((n+1,2))
    for k in range(8):
        cw += prob[:,None]*coef[k]
        prob *= (count-k)*eps/((k+1)*(1-eps))
    return [np.ascontiguousarray(x) for x in (cw,grid,poly)]

def solve(so,p,eps,threads=8):
    fun = ct.CDLL(str(Path(so).resolve())).solve
    fun.argtypes = [ct.c_int]+[np.ctypeslib.ndpointer(dtype=np.float64,flags='C')]*5+[ct.c_int]
    fun.restype = None
    field = np.zeros((len(p),3,2,3))
    fun(len(p),p,*tables(len(p),eps),field,threads)
    assert np.isfinite(field).all()
    return field

if __name__=='__main__':
    so,folder,*seeds = sys.argv[1:]
    for eps,nk,seed,num in DESIGN:
        for s in range(seed,seed+num):
            dest = Path(folder)/f'{s}.npz'
            if (seeds and str(s) not in seeds) or dest.exists():
                continue
            t0 = time.monotonic()
            p = points(nk,eps,s)
            field = solve(so,p,eps)
            np.savez(dest.with_suffix('.tmp.npz'),nk=nk,eps=eps,t=p[:,0],
                     r=np.linalg.norm(p[:,1:],axis=1),field=field)
            dest.with_suffix('.tmp.npz').replace(dest)
            print(s,eps,nk,len(p),round(time.monotonic()-t0,2),
                  resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
