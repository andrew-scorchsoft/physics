import sys,importlib,time,resource,numpy as np
import dt
from dt import *
P,u,a,q2,z=load(sys.argv[1]); t=time.time(); J,r,Ra,Rq=P.system(u,a,q2); f=P.factor(J); b=np.random.RandomState(0).randn(r.size,2); x=P.solve(f,b); print(time.time()-t,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
for k in (0,1): print('backward err',np.abs(P.Jv(J,x[:,k])-b[:,k]).max(), 'x',np.abs(x[:,k]).max())
# compare with the old assembly
if len(sys.argv)>2:
    import importlib.util as iu; sp=iu.spec_from_file_location('do','disc_old.py'); m=iu.module_from_spec(sp); sp.loader.exec_module(m); Q=m.Disc(**P.par()); Q.c7=P.c7; Q.setref(z['refu'],direct=True); rows,_,_,_=Q.system(u,a,q2); y=Q.solve(Q.factor(rows),b); print('rel diff',np.abs(y-x).max()/np.abs(x).max(), Q.detsign,P.detsign)
