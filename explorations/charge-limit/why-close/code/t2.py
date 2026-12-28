import os;os.environ['OPENBLAS_NUM_THREADS']='1'
from em import *;import time
gr=Grid(20,14);t=time.time();u=start(gr);n=3
for a in [1.,2.]:
    u,ok=solve(gr,lambda r:a*(1+r*r)**(-n/2),u,verb=1);print(a,ok,time.time()-t,Pfield(gr,u).max())
