"""Numerical check of the 'smallest set of searches' claim: drop one channel at a time and minimise the rest (sum of squared amplitudes, m/W factors kept)."""
import sys,numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
import both_floor as bf
from su5_floor import *
KEYS=['pe','pm','ke','km','kpnu','nk','pinu']
L={k:1e33 for k in KEYS}
def one(a):
    t,use,seed=a; rng=np.random.default_rng(seed); p=rng.normal(size=60)
    if seed%2: x0=V[:,2].conj()+.02*rng.normal(size=3); p[:3],p[3:6]=x0.real,x0.imag
    def f(p):
        r,k=bf.rat(p,t,L); return np.log(sum(v for v,n in zip(r,k) if n in use)+1e-22)
    p=minimize(f,p,method='L-BFGS-B',options=dict(maxiter=600,maxfun=60000)).x; return f(p)
if __name__=='__main__':
    ref=np.log(sum(bf.rat(np.random.default_rng(1).normal(size=60),1,L)[0]))
    with Pool(4) as P:
        for t,sets in ((0,[('pe','pm','ke','km','kpnu')]),(1,[('pe','pm','ke','km','kpnu','nk')])):
            for full in sets:
                for drop in (None,)+full:
                    use=[k for k in full if k!=drop]+(['pinu'] if drop else [])
                    if t==0 and drop=='kpnu': use+=[]          # nk also unsearched
                    v=min(P.map(one,[(t,use,s) for s in range(12)]))
                    print('k2^2/k1^2=%g dropped=%-5s least remaining rate / typical = %.1e'%(t,drop,np.exp(v-ref)),flush=True)
