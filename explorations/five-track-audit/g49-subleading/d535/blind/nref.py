"""N_ref at z1=0.3i, x1=0.1 with two resolutions, ring = centre for X_0, and its level-zero limit."""
import integrate as I
from multiprocessing import Pool
I.REFS=[('ref',.3j,.1)]+[('eps%g'%e,.3j*e,.1*e) for e in (.1,.01)]+[('swap',.1+0j,.3j),('real',.2+0j,-.2)]
d={n:(z,x) for n,z,x in I.REFS}
with Pool(4) as p:
    for w in (1,2):
        r=[]
        for cfg in ((16,1,1,1,1,24,'centre'),(28,1,1,1,1,40,'centre'),(16,1,1,1,1,24,'ring')):
            o,pl=I.run(w,cfg,p,ref=True); r.append(({k:sum(v[k] for v in o.values()) for k in d},pl['left']))
        for k,(z,x) in d.items():
            print(w,k,'N_ref',r[1][0][k],' (z-x)N_ref',(z-x)*r[1][0][k],' (z-x)*pole',(z-x)*r[1][1][k])
            assert abs(r[0][0][k]-r[1][0][k])+abs(r[2][0][k]-r[1][0][k])<1e-7*abs(r[1][0][k])
