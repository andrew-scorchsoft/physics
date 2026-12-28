"""Referee 5. Past links of a point in a big-bang universe (scale factor eta^n, now at eta=1), on webs."""
import numpy as np,ctypes
from math import pi,sqrt
from webs import lib
lib.past.restype=ctypes.c_long; rng=np.random.default_rng(3)
for n,name,mine,theirs in ((1,"radiation",2.7850,2*pi*sqrt(6)/5),(2,"matter",2.2242,9*pi*sqrt(6)/28)):
    for q,reps in ((1e4,60),(1e5,30),(1e6,6)):              # q = rho t^4
        rho=q*(n+1)**4; vol=4*pi/3*np.exp(sum(np.log(k) for k in range(1,4))+sum(np.log(k) for k in range(1,4*n+1))-sum(np.log(k) for k in range(1,4*n+5)))
        c=[]
        for _ in range(reps):
            N=rng.poisson(rho*vol); u=rng.beta(4,4*n+1,N); d=rng.normal(size=(N,3)); d*=(u*rng.random(N)**(1/3)/np.linalg.norm(d,axis=1))[:,None]
            p=np.column_stack([u,d]); p=np.ascontiguousarray(p[np.argsort(u)]); c.append(lib.past(N,p.ctypes.data_as(ctypes.POINTER(ctypes.c_double))))
        c=np.array(c)/sqrt(q); print(name,"rho t^4=%.0e N=%d: links/(sqrt(rho) t^2) = %.3f +- %.3f   my limit %.3f, report's %.3f"%(q,N,c.mean(),c.std(ddof=1)/sqrt(reps),mine,theirs),flush=True)
