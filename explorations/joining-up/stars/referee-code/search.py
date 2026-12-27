"""Unrestricted search: maximise compactness over eps(p) with 0<=dp/deps<=1 and p<=eps/3 (jumps, slides along
eps=3p, soft crusts), keeping only stars whose zero-frequency mode says stable. Nothing is assumed about where
on the sequence the best star sits: central pressure is part of the shape. Plain CMA-ES, several random starts."""
import numpy as np, sys
from scipy.optimize import brentq
from star import star, linear
from search_core import cma
rng=np.random.default_rng(int(sys.argv[1])); iters=int(sys.argv[2]); cap=float(sys.argv[3]) if len(sys.argv)>3 else 3.
s=brentq(lambda s:linear(s,cap)['dM'],.3,2); print('two-piece candidate: eps0/pc %.6f C %.7f'%(s,linear(s,cap)['C']),flush=True)
for run in range(3):
    n=int(rng.choice([8,14,20])); p=np.r_[0,np.sort(np.r_[10**rng.uniform(-4,0,n//2-1),rng.random(n-n//2)]),1]; n=len(p)-1
    dec=lambda x:(x[:n]**2,x[n:]**2)                                          # J, S
    def f(x):
        a=star(p,*dec(x),cap,3)
        if a is None: return 2.
        return -a['C']+10*max(0,-a['dN'])+10*max(0,a['xi'])+10*max(0,a['nodes'])
    x0=np.r_[rng.uniform(0,.8,n),rng.uniform(0,1,n)]; x0[0]=1
    start=f(x0); b,x=cma(f,x0,.3,iters,rng); J,S=dec(x); a=star(p,J,S,cap,20)
    print('n=%d start %.5f -> C=%.7f dN=%.2e xi=%.3f p/eps=%.4f'%(n,-start,a['C'],a['dN'],a['xi'],a['pe']))
    print('   jumps',[(round(q,3),round(j,4)) for q,j in zip(p,J) if j>1e-3],' slope excess',[(round(q,3),round(j,3)) for q,j in zip(p,S) if j>1e-2],flush=True)
